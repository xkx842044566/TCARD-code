"""
Evaluate one prompt configuration on a fixed problem set.

Phases 0, 3, and 5 all did this with near-identical inlined loops. The resume
logic, crash guard, and progress reporting live here once.
"""

from __future__ import annotations

import json
import time
from pathlib import Path

from .config import section
from .gsm8k import check_answer, parse_llm_answer
from .llm import CrashGuard, call_llm
from .prompts import assemble_prompt

_DELAY = section("runtime")["delay_between_problems_s"]


def run_configuration(
    config_name: str,
    active: list[str],
    problems: list[dict],
    variant: str,
    guard: CrashGuard | None = None,
    verbose: bool = True,
) -> dict:
    """
    Evaluate `active` on every problem and return accuracy in percent.

    Accuracy is (number correct) / (number of problems) * 100, matching the
    response scale y_t in [0, 100] used throughout the paper.
    """
    if guard is None:
        guard = CrashGuard()

    per_problem = []
    for i, prob in enumerate(problems):
        prompt = assemble_prompt(active, prob["question"], variant=variant)
        response = call_llm(prompt["system"], prompt["user"])
        guard.record(ok=bool(response))

        parsed = parse_llm_answer(response)
        correct = check_answer(parsed, prob["answer_number"])

        per_problem.append({
            "problem_idx": i,
            "truth": prob["answer_number"],
            "parsed": parsed,
            "correct": bool(correct),
            "response_length": len(response),
        })

        if verbose and (i + 1) % 25 == 0:
            running = sum(r["correct"] for r in per_problem) / len(per_problem) * 100
            print(f"  [{config_name}] {i+1}/{len(problems)}  running acc {running:.1f}%")

        time.sleep(_DELAY)

    accuracy = sum(r["correct"] for r in per_problem) / len(per_problem) * 100
    if verbose:
        print(f"  [{config_name}] accuracy {accuracy:.2f}%\n")

    return {
        "config_name": config_name,
        "active_components": active,
        "per_problem": per_problem,
        "accuracy": accuracy,
    }


class ResumeLog:
    """
    Crash-safe append-only record of completed configurations.

    Written after every configuration so an interrupted sweep can skip work it
    already finished, reproducing the resume behaviour of phase3_experiment.py.
    """

    def __init__(self, path: Path):
        self.path = path
        self.done: dict[str, dict] = {}
        if path.exists():
            self.done = json.loads(path.read_text())
            print(f"Resuming: {len(self.done)} configurations already complete")

    def __contains__(self, key: str) -> bool:
        return key in self.done

    def record(self, key: str, result: dict) -> None:
        self.done[key] = result
        self.path.write_text(json.dumps(self.done, indent=2))

    def accuracy(self, key: str) -> float:
        return self.done[key]["accuracy"]
