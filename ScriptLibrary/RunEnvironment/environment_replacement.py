"""Stage updates without deleting the previous generated environment."""

import json
import shutil
import uuid
from datetime import datetime, timezone
from pathlib import Path


def existing_case(output, model):
    lock = json.loads((output / "environment.lock.json").read_text(encoding="utf-8"))
    if lock.get("model") != model:
        raise ValueError("update requires the same model; use --replace to change the calculation")
    case_id = str(lock.get("case_id", ""))
    if not case_id or Path(case_id).name != case_id or case_id in {".", ".."}:
        raise ValueError("invalid existing case_id")
    directory = output / "cases" / case_id
    if directory.resolve() != directory.absolute():
        raise ValueError("update requires a real case directory, not a symbolic link or junction")
    if str(lock.get("case_directory", "")).replace("\\", "/") != f"cases/{case_id}":
        raise ValueError("existing case_directory must be cases/<case_id>")
    if not (directory / "case.yaml").is_file():
        raise ValueError("existing case.yaml not found")
    return case_id, lock


def preserve_case_data(output, staging):
    """Carry over all cases and user-owned top-level data, excluding build tools."""
    managed = {
        "SolverLibrary", "ScriptLibrary", "tools", "templates", "build",
        "environment.lock.json", "environment.source.yaml", "environment.resolved.yaml",
        "provenance.json", ".generated_run_environment.json", "README.md", "submit.slurm",
    }
    for source in output.iterdir():
        if source.name in managed:
            continue
        destination = staging / source.name
        if source.is_dir() and not source.is_symlink():
            # Preserve custom config files, but use the newly selected machine.yaml.
            if source.name == "config":
                for child in source.iterdir():
                    if child.name == "machine.yaml":
                        continue
                    target = destination / child.name
                    if child.is_dir():
                        shutil.copytree(child, target, symlinks=True, dirs_exist_ok=True)
                    else:
                        target.parent.mkdir(parents=True, exist_ok=True)
                        shutil.copy2(child, target, follow_symlinks=False)
            else:
                shutil.copytree(source, destination, symlinks=True, dirs_exist_ok=True)
        else:
            shutil.copy2(source, destination, follow_symlinks=False)


def install_environment(staging, output):
    """Rename only after generation succeeds; restore the old tree on swap failure."""
    staging, output = Path(staging).absolute(), Path(output).absolute()
    if staging.parent != output.parent or not staging.name.startswith(f".{output.name}.tmp-"):
        raise ValueError("staging must be a generated sibling of the destination")
    backup = None
    if output.exists():
        if not (output / ".generated_run_environment.json").is_file():
            raise ValueError("refusing to replace an unmarked environment")
        backups = output.parent / ".environment-backups"
        backups.mkdir(exist_ok=True)
        stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
        backup = backups / f"{output.name}-{stamp}-{uuid.uuid4().hex[:8]}"
        output.replace(backup)
    try:
        staging.replace(output)
    except Exception:
        if backup is not None and not output.exists():
            backup.replace(output)
        raise
    return backup
