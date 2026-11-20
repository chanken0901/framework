"""Explicit unset values in scenario-generated editable case designs."""

REQUIRED = "__REQUIRED__"


def required_paths(value, prefix=""):
    if isinstance(value, dict):
        return [path for key, child in value.items()
                for path in required_paths(child, f"{prefix}.{key}" if prefix else str(key))]
    if isinstance(value, list):
        return [path for index, child in enumerate(value)
                for path in required_paths(child, f"{prefix}[{index}]" )]
    return [prefix] if value == REQUIRED else []
