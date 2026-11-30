"""
GSM8K problem loading and answer grading.

SPLIT DISCIPLINE
----------------
The original scripts each tried a different source first and silently fell
back to the other split:

  phase0_pilot.py     HuggingFace "test"  -> local gsm8k_train.jsonl
  phase3_experiment.py HuggingFace "test" -> local gsm8k_train.jsonl
  phase5_validation.py local gsm8k_test.jsonl -> HuggingFace "train"

Which split a phase actually used therefore depended on whether the `datasets`
package happened to be importable, and the phase 3 and phase 5 fallbacks
pointed at opposite splits from their own docstrings.

Here the split is a required argument, the local JSONL is authoritative, and
HuggingFace is used only for the SAME split. A mismatch raises rather than
falling back, so screening and validation sets cannot silently overlap.

Per the paper: screening (Phases 0 and 3) uses the training split; validation
(Phase 5) uses the test split.
"""

from __future__ import annotations

import json
import random
import re
from pathlib import Path

from .config import DATA_DIR

_LOCAL = {
    "train": "gsm8k_train.jsonl",
    "test": "gsm8k_test.jsonl",
}


def extract_gsm8k_answer(answer_text: str) -> float:
    """Pull the ground-truth number that follows #### in a GSM8K solution."""
    match = re.search(r"####\s*([\d,.\-]+)", answer_text)
    if match:
        return float(match.group(1).replace(",", ""))
    numbers = re.findall(r"[\d,]+\.?\d*", answer_text)
    if numbers:
        return float(numbers[-1].replace(",", ""))
    return float("nan")


def load_problems(n_problems: int, seed: int, split: str) -> list[dict]:
    """
    Sample `n_problems` from the named GSM8K split using `random.Random(seed)`.

    Returns dicts with keys "question" and "answer_number".
    """
    if split not in _LOCAL:
        raise ValueError(f"split must be 'train' or 'test', got {split!r}")

    local_path = DATA_DIR / _LOCAL[split]
    if local_path.exists():
        items = [json.loads(line) for line in local_path.read_text().splitlines() if line.strip()]
        source = f"local {local_path.name}"
    else:
        try:
            from datasets import load_dataset  # type: ignore
        except ImportError as e:
            raise FileNotFoundError(
                f"{local_path} not found and the 'datasets' package is unavailable. "
                f"Place {_LOCAL[split]} in {DATA_DIR}/ or pip install datasets."
            ) from e
        ds = load_dataset("openai/gsm8k", "main", split=split)
        items = [{"question": row["question"], "answer": row["answer"]} for row in ds]
        source = f"HuggingFace openai/gsm8k split={split}"

    rng = random.Random(seed)
    sampled = rng.sample(items, min(n_problems, len(items)))
    print(f"Loaded {len(sampled)} problems from {source} (seed={seed})")

    return [
        {
            "question": item["question"],
            "answer_number": extract_gsm8k_answer(item["answer"]),
        }
        for item in sampled
    ]


def parse_llm_answer(response_text: str) -> float:
    """
    Extract the trailing number from the last non-empty line of the response.
    Identical across all three original phase scripts.
    """
    lines = [l.strip() for l in response_text.strip().split("\n") if l.strip()]
    if not lines:
        return float("nan")
    match = re.search(r"(\d[\d,]*\.?\d*)\s*$", lines[-1])
    if match:
        return float(match.group(1).replace(",", ""))
    return float("nan")


def check_answer(parsed: float, truth: float, tol: float = 0.01) -> bool:
    """Numeric match with absolute tolerance and a relative guard. NaN is wrong."""
    if parsed != parsed or truth != truth:  # NaN check
        return False
    return abs(parsed - truth) < tol + 1e-9 * abs(truth)
