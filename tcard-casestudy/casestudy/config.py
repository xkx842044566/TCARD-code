"""
Load config/experiment.yaml.

Every constant reported in the paper lives in that file and is read from here.
No script may hardcode n, p, k, M, seeds, or model settings.

PyYAML is used when available; otherwise a small parser handles the flat
two-level structure of experiment.yaml so the package has no hard dependency.
"""

from __future__ import annotations

import ast
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent.parent
CONFIG_PATH = REPO_ROOT / "config" / "experiment.yaml"

DATA_DIR = REPO_ROOT / "data"
OUTPUT_DIR = REPO_ROOT / "output"


def _minimal_yaml_load(text: str) -> dict:
    """Parse the two-level `section: / key: value` structure of experiment.yaml."""
    root: dict[str, Any] = {}
    section: dict[str, Any] | None = None

    for raw in text.splitlines():
        line = raw.split("#", 1)[0].rstrip()
        if not line.strip():
            continue

        indented = line[:1].isspace()
        key, _, value = line.strip().partition(":")
        key, value = key.strip(), value.strip()

        if not indented:
            section = {}
            root[key] = section
            if value:  # top-level scalar, not used today but harmless
                root[key] = _coerce(value)
                section = None
            continue

        if section is None:
            raise ValueError(f"Indented key outside any section: {raw!r}")
        section[key] = _coerce(value)

    return root


def _coerce(value: str) -> Any:
    if value in ("", "~", "null"):
        return None
    if value in ("true", "True"):
        return True
    if value in ("false", "False"):
        return False
    try:
        return ast.literal_eval(value)
    except (ValueError, SyntaxError):
        return value.strip('"').strip("'")


def load_config(path: Path | str = CONFIG_PATH) -> dict:
    text = Path(path).read_text()
    try:
        import yaml  # type: ignore
        return yaml.safe_load(text)
    except ImportError:
        return _minimal_yaml_load(text)


CONFIG = load_config()


def section(name: str) -> dict:
    """Fetch one config section, failing loudly if it is absent."""
    if name not in CONFIG:
        raise KeyError(f"No '{name}' section in {CONFIG_PATH}")
    return CONFIG[name]


def out_dir(*parts: str) -> Path:
    """Resolve (and create) a subdirectory of output/."""
    d = OUTPUT_DIR.joinpath(*parts)
    d.mkdir(parents=True, exist_ok=True)
    return d
