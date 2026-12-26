"""Bundle case-editing documentation next to case.yaml, with portable links."""

from __future__ import annotations

import argparse
import os
from pathlib import Path
import re
import shutil
from urllib.parse import unquote


LINK = re.compile(r"\[([^\]\n]+)\]\(([^\s)]+)\)")


def write_case_documentation(
    case_directory: Path,
    framework_root: Path,
    solver_root: Path,
    template: Path | None = None,
) -> Path:
    """Create a new docs bundle without editing the case or existing notes.

    Markdown dependencies are copied once and all bundled links are rewritten.
    Refuse an existing docs folder so a refresh cannot overwrite user edits.
    """
    framework_root = framework_root.resolve()
    solver_root = solver_root.resolve()
    destination = case_directory.resolve() / "docs"
    if destination.exists():
        raise FileExistsError(f"case documentation already exists: {destination}")
    common = framework_root / "ScriptLibrary/RunEnvironment"
    sources: dict[Path, Path] = {}

    def add(source: Path, relative: Path | None = None) -> None:
        source = source.resolve()
        if source in sources or not source.is_file():
            return
        source_relative = source.relative_to(framework_root)
        sources[source] = relative or Path("reference") / source_relative

    for name in ("CASE_CONFIGURATION.md", "CASE_CONFIGURATION_EXAMPLES.md", "CASE_INDEX.md", "ENVIRONMENT_V2.md"):
        add(common / "docs" / name, Path(name))
    template_root = common / "case_templates"
    for source in sorted(template_root.rglob("*.yaml")):
        add(source, Path("case_templates") / source.relative_to(template_root))
    solver_docs = solver_root / "docs"
    # Topic documents include editing examples and the constraints they rely on.
    # The repository-wide index and development history are not entry points here.
    for source in sorted(solver_docs.rglob("*.md")):
        relative = source.relative_to(solver_docs)
        if relative == Path("README.md") or "history" in relative.parts:
            continue
        add(source, Path("solver") / relative)
    if solver_root.name == "gp3d":
        add(framework_root / "docs/guides/GPE_GP3Dコード全体仕様書.md", Path("solver/GPE_GP3D仕様書.md"))
    add(framework_root / "docs/WINDOWS_LINUX_COMMANDS.md", Path("WINDOWS_LINUX_COMMANDS.md"))

    def local_target(source: Path, target: str) -> tuple[Path, str] | None:
        if re.match(r"^(?:[a-zA-Z][a-zA-Z0-9+.-]*:|/|#)", target):
            return None
        name, marker, anchor = target.partition("#")
        resolved = (source.parent / unquote(name)).resolve()
        if not resolved.is_relative_to(framework_root):
            return None
        return resolved, marker + anchor

    pending = list(sources)
    inspected: set[Path] = set()
    while pending:
        source = pending.pop()
        if source in inspected or source.suffix.lower() != ".md":
            continue
        inspected.add(source)
        for _, target in LINK.findall(source.read_text(encoding="utf-8")):
            resolved = local_target(source, target)
            if resolved and resolved[0].is_file() and resolved[0] not in sources:
                add(resolved[0])
                pending.append(resolved[0])

    destination.mkdir(parents=True)
    # Directory references in the common specification point to these examples.
    (destination / "case_templates").mkdir(exist_ok=True)
    directories = {template_root.resolve(): Path("case_templates")}
    for source, relative in sources.items():
        output = destination / relative
        output.parent.mkdir(parents=True, exist_ok=True)
        if source.suffix.lower() != ".md":
            shutil.copy2(source, output)
            continue

        def replace_link(match: re.Match[str]) -> str:
            resolved = local_target(source, match[2])
            if resolved is None:
                return match[0]
            target, anchor = resolved
            target_relative = sources.get(target, directories.get(target))
            if target_relative is None:
                # Existing missing repository references must not become broken
                # clickable links in a standalone case bundle.
                return f"{match[1]}（原本参照: `{match[2]}`）"
            link = Path(os.path.relpath(destination / target_relative, output.parent)).as_posix()
            return f"[{match[1]}]({link}{anchor})"

        output.write_text(LINK.sub(replace_link, source.read_text(encoding="utf-8")), encoding="utf-8")

    template_link = ""
    if template and template.is_file():
        shutil.copy2(template, destination / "case_template.yaml")
        template_link = "- [この環境の詳細テンプレート](case_template.yaml)：必要な設定ブロックをコピーする。\n"
    topics = []
    for source, relative in sources.items():
        if relative.parts[0] != "solver" or source.suffix.lower() != ".md":
            continue
        title = next((line.lstrip("# ") for line in source.read_text(encoding="utf-8").splitlines()
                      if line.startswith("# ")), source.stem)
        topics.append(f"- [{title}]({relative.as_posix()})")
    quick_links = []
    for label, name in (
        ("衝撃波管と保存乱流：flow・boundary・numericsの設定一式", "NSE_SHOCK_TUBE_TURBULENCE_INTERACTION.md"),
        ("時間発展型圧縮性平面噴流と熱ゆらぎの比較", "NSE_TEMPORAL_PLANAR_JET.md"),
        ("保存乱流の読み込み・配置", "NSE_IMPORTED_TURBULENCE.md"),
        ("境界条件", "NSE_BOUNDARY_CONDITIONS.md"),
        ("ハイブリッド数値解法", "NSE_HYBRID_FLUX.md"),
    ):
        for source, relative in sources.items():
            if source.name == name:
                quick_links.append(f"- [{label}]({relative.as_posix()})")
                break
    readme = """# case.yaml 編集ガイド

このフォルダの一つ上にある `case.yaml` と、明示参照した `config/*.yaml` を編集します。
この資料は生成時点の参照用コピーです。docs内のYAMLは計算には読み込まれません。
バージョン2で生成したケースは、`__REQUIRED__`を数値や入力ファイル名に置き換えてください。
未設定が残る間は入力生成・実行を停止します。既定値として入っている項目も確認します。

```text
caseXXXX/
├── case.yaml                 ← 計算条件を編集
├── config/                   ← 使用する拡張がある場合
└── docs/
    ├── README.md             ← この案内
    ├── case_template.yaml    ← この環境の詳細テンプレート（新規生成時）
    ├── CASE_CONFIGURATION.md
    ├── case_templates/       ← 機能別の記述例
    └── solver/               ← モデル別の説明・制約
```

## 編集の順序

1. 流れ場・機能の説明を開き、必要な設定ブロックを確認する。
2. `case.yaml`の該当ブロックを置き換える。同じ`flow:`などを二重に追加しない。
3. `flow.type`だけを変えても設定欄は自動追加されない。流れ場固有のパラメータ、
   境界条件、数値解法を説明の例に従って一緒に設定する。例の値は目的に合わせて変更する。
4. 実行環境のルート（`environment.lock.json`のある場所）で入力を再生成・検証する。

```powershell
python ./tools/run_case.py --prepare
python ./tools/run_case.py --validate-only
```

Linuxでは`python3`を使用する。docsやケースのディレクトリ内から上のコマンドを実行しない。
個別資料のコマンド例も作業ディレクトリを確認する。
`input.dat`、`input.nml`、`resolved_case.yaml`は直接編集しない。

## 共通の書き方

- [ケース設定・拡張YAML](CASE_CONFIGURATION.md)
- [多成分・輸送・反応・境界の設定例](CASE_CONFIGURATION_EXAMPLES.md)
- [概要台帳と条件比較](CASE_INDEX.md)
- [計算種類の選択と同じ番号での再生成](ENVIRONMENT_V2.md)
""" + template_link
    if quick_links:
        readme += "\n## よく使う設定例\n\n" + "\n".join(quick_links) + "\n"
    readme += "\n## モデル別資料\n\n" + "\n".join(topics) + "\n"
    (destination / "README.md").write_text(readme, encoding="utf-8")
    return destination


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-directory", type=Path, required=True)
    parser.add_argument("--framework-root", type=Path, default=Path(__file__).resolve().parents[2])
    parser.add_argument("--solver-root", type=Path, required=True)
    parser.add_argument("--template", type=Path)
    args = parser.parse_args()
    if not (args.case_directory / "case.yaml").is_file():
        parser.error("case-directory must contain case.yaml")
    try:
        print(write_case_documentation(args.case_directory, args.framework_root, args.solver_root, args.template))
    except (OSError, ValueError) as exc:
        parser.exit(1, f"[ERROR] {exc}\n")


if __name__ == "__main__":
    main()
