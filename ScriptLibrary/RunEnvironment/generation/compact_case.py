"""Trim inactive branches in newly generated NSE cases, never existing cases."""

from __future__ import annotations

import re
from typing import Any


def compact_case_text(text: str, case: dict[str, Any]) -> str:
    """Keep values/comments on active keys; full documentation stays in templates.

    Only known selector branches are removed. Unknown selectors and extensions
    are preserved so adding a model cannot silently discard its configuration.
    """
    # Block scalars/anchors may carry arbitrary text or cross-branch references.
    # Leave such custom templates intact rather than risk changing their meaning.
    if re.search(r":\s*[|>][+-]?\d*\s*(?:#.*)?$|(?:^|\s)[&*][A-Za-z_]", text, re.MULTILINE):
        return text
    flow = case.get("flow", {})
    selected = str(flow.get("type", "")).strip().lower().replace("-", "_")
    branches = {"tgv", "taylor_green", "hit", "imported_turbulence", "planar_shock", "shock_tube", "temporal_planar_jet"}
    active = {
        "tgv": {"tgv", "taylor_green"},
        "taylor_green": {"tgv", "taylor_green"},
        "hit": {"hit"},
        "homogeneous_isotropic_turbulence": {"hit"},
        "uniform_flow": set(),
        "temporal_planar_jet": {"temporal_planar_jet"},
    }
    for name in ("imported_turbulence", "turbulence_import", "turbulence_embed", "turbulence_tile"):
        active[name] = {"imported_turbulence"}
    for name in ("shock_turbulence_interaction", "planar_shock_turbulence", "shock_turbulence"):
        active[name] = {"imported_turbulence", "planar_shock"}
    for name in ("shock_tube_turbulence_interaction", "shock_tube_turbulence", "finite_driver_shock_turbulence"):
        active[name] = {"imported_turbulence", "shock_tube"}
    removed = {f"flow.{name}" for name in branches - active[selected]} if selected in active else set()
    forcing = case.get("forcing", {})
    kind = forcing.get("type")
    if kind in {"none", "petersen_livescu", "watanabe2021"}:
        removed.update(f"forcing.{name}" for name in ("petersen_livescu", "watanabe2021") if name != kind)
    scheme = case.get("numerics", {}).get("convective_scheme")
    if scheme in {"keep2", "keep6", "weno5z_roe"}:
        removed.add("numerics.hybrid")

    lines = []
    stack: list[tuple[int, str]] = []
    skip_indent = None
    for line in text.splitlines():
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        indent = len(line) - len(line.lstrip())
        if skip_indent is not None:
            if indent > skip_indent:
                continue
            skip_indent = None
        match = re.match(r"^ *([A-Za-z_][A-Za-z_0-9]*):(?:\s|$)", line)
        if match:
            while stack and stack[-1][0] >= indent:
                stack.pop()
            path = ".".join([item[1] for item in stack] + [match[1]])
            if path in removed:
                skip_indent = indent
                continue
            stack.append((indent, match[1]))
        if indent == 0 and lines:
            lines.append("")
        lines.append(line)
    return "\n".join(lines) + "\n"
