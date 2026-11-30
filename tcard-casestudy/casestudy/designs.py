"""
Reading design matrices from CSV.

The design CSVs written by the original R pipeline came from `write.csv` with
row names left on, so the first column is an unnamed row index:

    "","StepByStep","ExpertRole",...
    "1",1,0,...
    "2",0,1,...

The original `phase4_analysis.py` selected columns by component-label name and
so never saw that column. Any positional reader does see it, and then reports
p = 16 with row sums of 6, 7, ..., 26 (that is, k + row index).

This loader handles all three conventions:

  1. headers are the component labels           -> select by name (preferred)
  2. headers are C1..C15                        -> select by position
  3. no usable headers                          -> positional, dropping a
                                                   leading index column if the
                                                   width is p + 1

and then verifies the result against config/experiment.yaml, so a file that
cannot be interpreted fails loudly instead of silently yielding wrong
diagnostics.
"""

from __future__ import annotations

import csv
from pathlib import Path

import numpy as np

from .components import LABELS
from .config import section

# Files matching design_*.csv that are not design matrices.
NON_DESIGN_STEMS = {"diagnostics", "design_diagnostics"}


def is_design_file(path: Path) -> bool:
    """True for design_<name>.csv files that hold an actual design matrix."""
    if not path.name.startswith("design_") or path.suffix != ".csv":
        return False
    return path.stem.removeprefix("design_") not in NON_DESIGN_STEMS


def design_name(path: Path) -> str:
    return path.stem.removeprefix("design_")


def _looks_like_index(column: list[str]) -> bool:
    """True if the column is 1, 2, 3, ... i.e. an R row-name column."""
    try:
        values = [int(float(v.strip().strip('"'))) for v in column]
    except (ValueError, AttributeError):
        return False
    return values == list(range(1, len(values) + 1))


def load_design_matrix(path: Path, strict: bool = True) -> np.ndarray:
    """
    Read one design CSV as an integer 0/1 array of shape (n, p).

    strict=True cross-checks the result against config/experiment.yaml and
    raises on any disagreement.
    """
    with open(path, newline="") as f:
        rows = [r for r in csv.reader(f) if r]
    if len(rows) < 2:
        raise ValueError(f"{path.name}: fewer than two lines")

    header = [h.strip().strip('"') for h in rows[0]]
    body = rows[1:]

    # 1. Headers carry the component labels.
    if set(LABELS).issubset(set(header)):
        idx = [header.index(l) for l in LABELS]
        X = np.array([[int(float(r[j])) for j in idx] for r in body], dtype=int)

    else:
        # 2/3. Positional. Drop a leading index column when the width allows.
        p = section("design")["p"]
        width = len(body[0])
        first_col = [r[0] for r in body]

        if width == p + 1 and _looks_like_index(first_col):
            body = [r[1:] for r in body]
        elif width == p + 1 and header and header[0] in ("", "X", "run", "Run"):
            body = [r[1:] for r in body]
        elif width != p:
            raise ValueError(
                f"{path.name}: {width} columns, expected {p} (or {p + 1} with a "
                f"leading index). Header: {header[:4]}..."
            )

        try:
            X = np.array([[int(float(v)) for v in r] for r in body], dtype=int)
        except ValueError as e:
            raise ValueError(f"{path.name}: non-numeric entry ({e})") from e

    if strict:
        cfg = section("design")
        n, p = X.shape
        if (n, p) != (cfg["n"], cfg["p"]):
            raise ValueError(f"{path.name}: shape {(n, p)}, expected {(cfg['n'], cfg['p'])}")
        ks = sorted(set(X.sum(axis=1).tolist()))
        if ks != [cfg["k"]]:
            raise ValueError(f"{path.name}: row sums {ks}, expected all {cfg['k']}")
        if not set(np.unique(X).tolist()).issubset({0, 1}):
            raise ValueError(f"{path.name}: entries are not all 0/1")

    return X


def inspect_design(path: Path) -> dict:
    """
    Non-raising variant for reporting. Returns shape, row sums, and how the
    file was interpreted.
    """
    try:
        X = load_design_matrix(path, strict=False)
        n, p = X.shape
        return {
            "ok": True,
            "n": n, "p": p,
            "k": sorted(set(X.sum(axis=1).tolist())),
            "error": None,
        }
    except Exception as e:
        return {"ok": False, "n": None, "p": None, "k": None, "error": str(e)}
