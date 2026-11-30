"""
Phase 3: Run LLM Experiment Using TCARD Designs
=================================================
Reads design CSVs from casestudy_output/, runs each configuration
on a fixed set of GSM8K problems, saves raw results.

Features:
  - Automatic resume: skips already-completed (design, run) pairs
  - Server crash detection: pauses and retries on consecutive failures
  - Saves after every run for crash safety

Usage:
  1. Ensure ollama is running: ollama serve &
  2. Ensure design CSVs exist in casestudy_output/
  3. Run: python phase3_experiment.py
"""

import os
import re
import json
import time
import random
import csv
import glob
from pathlib import Path

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------

MODEL = "llama3.1:8b"
TEMPERATURE = 0.0
MAX_TOKENS = 1024

M = 300                   # number of GSM8K problems per run
RANDOM_SEED = 20260408       # MUST match Phase 0 seed for same problem set

DESIGN_DIR = Path("casestudy_output")
OUT_DIR = Path("experiment_output")
OUT_DIR.mkdir(exist_ok=True)

# Which designs to run (set to None to run all found CSVs)
# Example: DESIGN_FILTER = ["CE_phi_default", "CE_phi_tuned", "random"]
DESIGN_FILTER = None

# Server crash recovery
MAX_CONSECUTIVE_FAILURES = 3
CRASH_WAIT_SECONDS = 60
DELAY_BETWEEN_PROBLEMS = 0.1

# ---------------------------------------------------------------------------
# Components (must match Phase 0 exactly)
# ---------------------------------------------------------------------------

COMPONENTS = {
    "StepByStep":   "Think through this step by step.",
    "ExpertRole":   "You are an expert mathematician.",
    "OneExample":   None,  # handled specially
    "ReadCarefully": "Read the question carefully and make sure you use exactly the numbers given in the problem.",
    "Verify":       "After you finish, verify your answer is correct.",
    "Restate":      "Begin by restating the problem in your own words.",
    "Units":        "Pay attention to units and convert them if necessary.",
    "Estimate":     "Before solving, estimate what a reasonable answer would be.",
    "DrawTable":    "Organize the given information in a table or list before solving.",
    "ShowArith":    "Write out each arithmetic calculation explicitly; do not skip steps.",
    "Algebra":      "Define variables and set up equations before computing.",
    "SubProblems":  "If the problem has multiple parts, solve each part separately.",
    "Concise":      "Keep your reasoning concise and avoid unnecessary text.",
    "DoubleCheck":  "Double-check each intermediate calculation before proceeding.",
    "Summary":      "End with a one-sentence summary stating your final answer.",
}

WORKED_EXAMPLE = """Here is a worked example:

Question: A farmer has 3 fields. Each field has 12 rows of corn, and each row has 
8 stalks. How many stalks of corn does the farmer have in total?
Solution: Each field has 12 × 8 = 96 stalks. The farmer has 3 fields, so the total 
is 3 × 96 = 288 stalks. The final answer is 288
"""

# Fixed ordering for prompt assembly
COMPONENT_ORDER = [
    "ExpertRole", "Restate", "Estimate", "DrawTable",
    "OneExample", "StepByStep", "Algebra", "SubProblems",
    "ShowArith", "Units", "Verify", "DoubleCheck",
    "Concise", "ReadCarefully", "Summary"
]

# ---------------------------------------------------------------------------
# Load GSM8K (reuse from Phase 0)
# ---------------------------------------------------------------------------

def extract_gsm8k_answer(answer_text: str) -> float:
    match = re.search(r"####\s*([\d,.\-]+)", answer_text)
    if match:
        return float(match.group(1).replace(",", ""))
    numbers = re.findall(r"[\d,]+\.?\d*", answer_text)
    if numbers:
        return float(numbers[-1].replace(",", ""))
    return float("nan")


def load_gsm8k_problems(n_problems: int, seed: int) -> list[dict]:
    problems = []
    try:
        from datasets import load_dataset
        ds = load_dataset("openai/gsm8k", "main", split="test")
        rng = random.Random(seed)
        indices = rng.sample(range(len(ds)), min(n_problems, len(ds)))
        for idx in indices:
            item = ds[idx]
            num = extract_gsm8k_answer(item["answer"])
            problems.append({
                "question": item["question"],
                "answer_number": num,
            })
        print(f"Loaded {len(problems)} problems from HuggingFace.")
        return problems
    except Exception:
        pass

    local_path = Path("gsm8k_train.jsonl")
    if local_path.exists():
        all_items = []
        with open(local_path) as f:
            for line in f:
                all_items.append(json.loads(line))
        rng = random.Random(seed)
        sampled = rng.sample(all_items, min(n_problems, len(all_items)))
        for item in sampled:
            num = extract_gsm8k_answer(item["answer"])
            problems.append({
                "question": item["question"],
                "answer_number": num,
            })
        print(f"Loaded {len(problems)} problems from local file.")
        return problems

    raise FileNotFoundError("Cannot load GSM8K. Install 'datasets' or provide gsm8k_train.jsonl")


# ---------------------------------------------------------------------------
# Prompt assembly
# ---------------------------------------------------------------------------

def assemble_prompt(active_labels: list[str], question: str) -> dict:
    system_parts = []
    pre_question_parts = []

    for label in COMPONENT_ORDER:
        if label not in active_labels:
            continue

        if label == "ExpertRole":
            system_parts.append(COMPONENTS[label])
        elif label == "OneExample":
            pre_question_parts.append(WORKED_EXAMPLE)
        else:
            pre_question_parts.append(COMPONENTS[label])

    system_msg = " ".join(system_parts) if system_parts else "Slove this problem:"

    user_parts = []
    if pre_question_parts:
        user_parts.append("\n".join(pre_question_parts))
        user_parts.append("")

    user_parts.append(f"Question: {question}")
    user_parts.append("")
    user_parts.append(
        "IMPORTANT: End your response with exactly this sentence:\n"
        "The final answer is <number>"
    )

    return {"system": system_msg, "user": "\n".join(user_parts)}


# ---------------------------------------------------------------------------
# LLM calling
# ---------------------------------------------------------------------------

def call_llm(system_msg: str, user_msg: str, max_retries: int = 3) -> str:
    import requests
    for attempt in range(1, max_retries + 1):
        try:
            response = requests.post("http://localhost:11434/api/chat", json={
                "model": MODEL,
                "messages": [
                    {"role": "system", "content": system_msg},
                    {"role": "user", "content": user_msg},
                ],
                "stream": False,
                "options": {"temperature": 0.0, "num_predict": MAX_TOKENS},
            }, timeout=120)
            return response.json()["message"]["content"]
        except Exception as e:
            if attempt < max_retries:
                time.sleep(5)
    return ""


def parse_llm_answer(response_text: str) -> float:
    lines = [l.strip() for l in response_text.strip().split("\n") if l.strip()]
    if not lines:
        return float("nan")
    match = re.search(r"(\d[\d,]*\.?\d*)\s*$", lines[-1])
    if match:
        return float(match.group(1).replace(",", ""))
    return float("nan")


def check_answer(parsed: float, truth: float) -> bool:
    if parsed != parsed or truth != truth:
        return False
    return abs(parsed - truth) < 0.01 + 1e-9 * abs(truth)


# ---------------------------------------------------------------------------
# Load designs
# ---------------------------------------------------------------------------

def load_designs() -> dict:
    """Load all design CSVs from DESIGN_DIR. Returns {name: list of active labels per run}."""
    designs = {}
    pattern = str(DESIGN_DIR / "design_*.csv")
    files = sorted(glob.glob(pattern))

    if not files:
        raise FileNotFoundError(f"No design CSVs found in {DESIGN_DIR}/")

    for fpath in files:
        name = Path(fpath).stem.replace("design_", "")

        if DESIGN_FILTER is not None and name not in DESIGN_FILTER:
            continue

        with open(fpath) as f:
            reader = csv.DictReader(f)
            comp_labels = [c for c in reader.fieldnames if c != "run"]
            runs = []
            for row in reader:
                active = [label for label in comp_labels if row[label] == "1"]
                runs.append(active)
            designs[name] = runs

    print(f"Loaded {len(designs)} designs: {list(designs.keys())}")
    return designs


# ---------------------------------------------------------------------------
# Load existing results for resume
# ---------------------------------------------------------------------------

def load_existing_results(design_name: str) -> dict:
    """Load already-completed results for a design. Returns {run_idx: result_dict}."""
    fpath = OUT_DIR / f"results_{design_name}.json"
    if not fpath.exists():
        return {}
    with open(fpath) as f:
        data = json.load(f)
    existing = {}
    for entry in data:
        existing[entry["run_idx"]] = entry
    return existing


def save_results(design_name: str, results: list[dict]):
    fpath = OUT_DIR / f"results_{design_name}.json"
    with open(fpath, "w") as f:
        json.dump(results, f, indent=2)


# ---------------------------------------------------------------------------
# Run one design
# ---------------------------------------------------------------------------

def run_one_design(design_name: str, runs: list[list[str]], problems: list[dict]):
    """Run all configurations for one design."""
    n_runs = len(runs)

    # Load existing results for resume
    existing = load_existing_results(design_name)
    all_results = [existing.get(i) for i in range(n_runs)]

    completed = sum(1 for r in all_results if r is not None)
    if completed == n_runs:
        print(f"  [{design_name}] Already complete ({n_runs}/{n_runs} runs). Skipping.")
        return [r for r in all_results if r is not None]

    print(f"  [{design_name}] Resuming from {completed}/{n_runs} completed runs.")

    consecutive_failures = 0
    t_start = time.time()

    for run_idx in range(n_runs):
        if all_results[run_idx] is not None:
            continue  # already done

        active_labels = runs[run_idx]
        run_label = f"{design_name}_run{run_idx+1}"

        # Progress
        elapsed = time.time() - t_start
        done_this_session = sum(1 for i in range(run_idx) if all_results[i] is not None) - completed
        if done_this_session > 0:
            eta = elapsed / done_this_session * (n_runs - completed - done_this_session) / 60
            print(f"\n  --- {run_label} ({completed + done_this_session + 1}/{n_runs}, "
                  f"ETA: {eta:.1f} min) ---")
        else:
            print(f"\n  --- {run_label} ({completed + 1}/{n_runs}) ---")
        print(f"      Active: {active_labels}")

        # Run all problems
        n_correct = 0
        n_total = len(problems)
        problem_results = []

        for i, prob in enumerate(problems):
            prompt = assemble_prompt(active_labels, prob["question"])
            response_text = call_llm(prompt["system"], prompt["user"])

            if response_text == "":
                consecutive_failures += 1
                if consecutive_failures >= MAX_CONSECUTIVE_FAILURES:
                    print(f"      Server may have crashed. Waiting {CRASH_WAIT_SECONDS}s...")
                    time.sleep(CRASH_WAIT_SECONDS)
                    consecutive_failures = 0
                    # Retry this problem once
                    response_text = call_llm(prompt["system"], prompt["user"])
            else:
                consecutive_failures = 0

            parsed = parse_llm_answer(response_text)
            correct = check_answer(parsed, prob["answer_number"])
            if correct:
                n_correct += 1

            problem_results.append({
                "problem_idx": i,
                "truth": prob["answer_number"],
                "parsed": parsed,
                "correct": bool(correct),
            })

            status = "✓" if correct else "✗"
            print(f"      Problem {i+1}/{n_total}: truth={prob['answer_number']}, "
                  f"parsed={parsed}, {status}", end="\r")

            time.sleep(DELAY_BETWEEN_PROBLEMS)

        accuracy = n_correct / n_total * 100
        print(f"\n      Accuracy: {accuracy:.1f}% ({n_correct}/{n_total})")

        all_results[run_idx] = {
            "run_idx": run_idx,
            "active_labels": active_labels,
            "accuracy": accuracy,
            "n_correct": n_correct,
            "n_total": n_total,
            "problems": problem_results,
        }

        # Save after every run
        save_results(design_name, [r for r in all_results if r is not None])

    return [r for r in all_results if r is not None]


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    print("=" * 70)
    print("PHASE 3: LLM EXPERIMENT")
    print("=" * 70)

    # Check ollama
    import requests
    try:
        r = requests.get("http://localhost:11434/api/tags", timeout=5)
        print(f"Ollama OK. Models: {[m['name'] for m in r.json().get('models', [])]}")
    except Exception:
        print("ERROR: Cannot connect to Ollama. Start it first.")
        return

    # Load problems
    print(f"\nLoading {M} GSM8K problems (seed={RANDOM_SEED})...")
    problems = load_gsm8k_problems(M, RANDOM_SEED)

    # Load designs
    print("\nLoading designs...")
    designs = load_designs()

    # Run each design
    summary_rows = []
    for design_name, runs in designs.items():
        print(f"\n{'='*60}")
        print(f"DESIGN: {design_name} ({len(runs)} runs × {M} problems)")
        print(f"{'='*60}")

        results = run_one_design(design_name, runs, problems)

        # Summarize
        accuracies = [r["accuracy"] for r in results]
        mean_acc = sum(accuracies) / len(accuracies)
        print(f"\n  [{design_name}] Mean accuracy across runs: {mean_acc:.2f}%")

        # Save accuracy vector (this is the response y for Phase 4)
        y_path = OUT_DIR / f"y_{design_name}.csv"
        with open(y_path, "w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["run", "accuracy"])
            for r in results:
                writer.writerow([r["run_idx"] + 1, r["accuracy"]])

        summary_rows.append({
            "design": design_name,
            "n_runs": len(runs),
            "mean_accuracy": round(mean_acc, 2),
            "min_accuracy": round(min(accuracies), 2),
            "max_accuracy": round(max(accuracies), 2),
        })

    # Save overall summary
    with open(OUT_DIR / "experiment_summary.csv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=["design", "n_runs", "mean_accuracy",
                                                "min_accuracy", "max_accuracy"])
        writer.writeheader()
        writer.writerows(summary_rows)

    print(f"\n{'='*70}")
    print("EXPERIMENT COMPLETE")
    print(f"{'='*70}")
    print(f"\nResults saved to {OUT_DIR}/")
    print(f"  results_<design>.json  — raw per-problem results")
    print(f"  y_<design>.csv         — accuracy vector (response for Phase 4)")
    print(f"  experiment_summary.csv — summary across designs")


if __name__ == "__main__":
    main()
