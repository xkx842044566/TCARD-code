"""
Phase 5: Train-Split Validation of Screening Predictions
==========================================================
For each design from Phase 4, build three prompt configurations of
cardinality k=3 using the design's FULL no-intercept OLS coefficients
(beta_full_ols, computed in Phase 4 and saved in effects_<design>.csv):

  - baseline:  no components (empty prompt, shared across all designs)
  - positive:  the k=3 components with largest beta_full_ols
  - negative:  the k=3 components with smallest beta_full_ols

Because beta_full_ols is the no-intercept OLS on ALL 15 components
(no selection, no regularization), every design produces a complete,
unambiguous ranking of all 15 components and can always support a
k=3 validation — even if its Lasso screening selected fewer than
3 positive or 3 negative components.

Each configuration runs on the same set of M_VAL problems from the
GSM8K TRAINING split (disjoint from the test split used in Phase 3).
Results are crash-safe and resumable.

Usage:
  1. ollama serve &
  2. Phase 3 complete (y_<design>.csv exists)
  3. Phase 4 complete (effects_<design>.csv exists with beta_full_ols)
  4. python phase5_validation.py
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

K = 3                       # cardinality constraint
M_VAL = 100                 # problems per validation prompt
VAL_SEED = 2026             # different from Phase 0/3 seeds
DELAY_BETWEEN_PROBLEMS = 0.1

ANALYSIS_DIR = Path("analysis_output")      # Phase 4 outputs
OUT_DIR = Path("validation_output")
OUT_DIR.mkdir(exist_ok=True)

# None = validate all designs that have effects_<design>.csv
DESIGN_FILTER = None
# Example: DESIGN_FILTER = ["CE_phi_tuned", "CE_phi_default",
#                           "greedy_rep_pair", "random"]

# Run the 15 singleton (k=1) references on the validation split.
# Useful as a marginal-effect reference for the paper; ~15 x M_VAL LLM calls.
RUN_SINGLETONS = False

MAX_CONSECUTIVE_FAILURES = 3
CRASH_WAIT_SECONDS = 60

# ---------------------------------------------------------------------------
# Components (must match Phase 3 exactly)
# ---------------------------------------------------------------------------

COMPONENTS = {
    "StepByStep":    "Think through this step by step.",
    "ExpertRole":    "You are an expert mathematician.",
    "OneExample":    None,  # worked example
    "ReadCarefully": "Read the question carefully and make sure you use exactly the numbers given in the problem.",
    "Verify":        "After you finish, verify your answer is correct.",
    "Restate":       "Begin by restating the problem in your own words.",
    "Units":         "Pay attention to units and convert them if necessary.",
    "Estimate":      "Before solving, estimate what a reasonable answer would be.",
    "DrawTable":     "Organize the given information in a table or list before solving.",
    "ShowArith":     "Write out each arithmetic calculation explicitly; do not skip steps.",
    "Algebra":       "Define variables and set up equations before computing.",
    "SubProblems":   "If the problem has multiple parts, solve each part separately.",
    "Concise":       "Keep your reasoning concise and avoid unnecessary text.",
    "DoubleCheck":   "Double-check each intermediate calculation before proceeding.",
    "Summary":       "End with a one-sentence summary stating your final answer.",
}

WORKED_EXAMPLE = """Here is a worked example:

Question: A farmer has 3 fields. Each field has 12 rows of corn, and each row has
8 stalks. How many stalks of corn does the farmer have in total?
Solution: Each field has 12 * 8 = 96 stalks. The farmer has 3 fields, so the total
is 3 * 96 = 288 stalks. The final answer is 288
"""

COMPONENT_ORDER = [
    "ExpertRole", "Restate", "Estimate", "DrawTable",
    "OneExample", "StepByStep", "Algebra", "SubProblems",
    "ShowArith", "Units", "Verify", "DoubleCheck",
    "Concise", "ReadCarefully", "Summary"
]

# ---------------------------------------------------------------------------
# GSM8K train-split loader (local file first, then HuggingFace)
# ---------------------------------------------------------------------------

def extract_gsm8k_answer(answer_text: str) -> float:
    m = re.search(r"####\s*([\d,.\-]+)", answer_text)
    if m:
        return float(m.group(1).replace(",", ""))
    nums = re.findall(r"[\d,]+\.?\d*", answer_text)
    if nums:
        return float(nums[-1].replace(",", ""))
    return float("nan")


def load_gsm8k_test(n_problems: int, seed: int) -> list[dict]:
    """Load from local gsm8k_test.jsonl first, then fall back to HF."""
    local_path = Path("gsm8k_test.jsonl")
    if local_path.exists():
        all_items = []
        with open(local_path) as f:
            for line in f:
                all_items.append(json.loads(line))
        rng = random.Random(seed)
        sampled = rng.sample(all_items, min(n_problems, len(all_items)))
        problems = [{
            "question": item["question"],
            "answer_number": extract_gsm8k_answer(item["answer"]),
        } for item in sampled]
        print(f"Loaded {len(problems)} problems from local gsm8k_test.jsonl")
        return problems

    try:
        from datasets import load_dataset
        ds = load_dataset("openai/gsm8k", "main", split="train")
        rng = random.Random(seed)
        indices = rng.sample(range(len(ds)), min(n_problems, len(ds)))
        problems = []
        for idx in indices:
            item = ds[idx]
            problems.append({
                "question": item["question"],
                "answer_number": extract_gsm8k_answer(item["answer"]),
            })
        print(f"Loaded {len(problems)} problems from HuggingFace GSM8K train split.")
        return problems
    except Exception as e:
        raise FileNotFoundError(
            f"Cannot load GSM8K train split. Place gsm8k_test.jsonl in the "
            f"working directory or install the 'datasets' package. Error: {e}"
        )


# ---------------------------------------------------------------------------
# Prompt assembly & LLM calling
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


def call_llm(system_msg: str, user_msg: str, max_retries: int = 3) -> str:
    import requests
    for attempt in range(1, max_retries + 1):
        try:
            response = requests.post(
                "http://localhost:11434/api/chat",
                json={
                    "model": MODEL,
                    "messages": [
                        {"role": "system", "content": system_msg},
                        {"role": "user", "content": user_msg},
                    ],
                    "stream": False,
                    "options": {"temperature": 0.0, "num_predict": MAX_TOKENS},
                },
                timeout=120,
            )
            return response.json()["message"]["content"]
        except Exception:
            if attempt < max_retries:
                time.sleep(5)
    return ""


def parse_llm_answer(response_text: str) -> float:
    lines = [l.strip() for l in response_text.strip().split("\n") if l.strip()]
    if not lines:
        return float("nan")
    m = re.search(r"(\d[\d,]*\.?\d*)\s*$", lines[-1])
    if m:
        return float(m.group(1).replace(",", ""))
    return float("nan")


def check_answer(parsed: float, truth: float) -> bool:
    if parsed != parsed or truth != truth:
        return False
    return abs(parsed - truth) < 0.01 + 1e-9 * abs(truth)


# ---------------------------------------------------------------------------
# Load effects and build positive/negative configs from beta_full_ols
# ---------------------------------------------------------------------------

def load_effects(design_name: str) -> list[dict] | None:
    """
    Load per-component effects from Phase 4. Returns a list of dicts with
    keys: component, beta_lasso, beta_ols, beta_full_ols, selected.
    Returns None if the file is missing or lacks beta_full_ols.
    """
    fpath = ANALYSIS_DIR / f"effects_{design_name}.csv"
    if not fpath.exists():
        return None
    rows = []
    with open(fpath) as f:
        reader = csv.DictReader(f)
        if "beta_full_ols" not in reader.fieldnames:
            print(f"  [{design_name}] effects CSV is missing beta_full_ols column. "
                  f"Re-run Phase 4.")
            return None
        for row in reader:
            rows.append({
                "component":     row["component"],
                "beta_lasso":    float(row["beta_lasso"]),
                "beta_ols":      float(row["beta_ols"]),
                "beta_full_ols": float(row["beta_full_ols"]),
                "selected":      int(row["selected"]),
            })
    return rows


def build_validation_configs(design_name: str, k: int = K) -> dict | None:
    """
    Rank all 15 components by beta_full_ols (no-intercept OLS on centered y,
    all components). Top-k positive -> positive config; top-k negative ->
    negative config.

    Because beta_full_ols is always defined for all 15 components, this
    function works for every design regardless of how many components
    its Lasso screening selected.

    Returns None only if effects CSV is missing or malformed.
    """
    effects = load_effects(design_name)
    if not effects:
        return None

    # Sort by beta_full_ols
    sorted_pos = sorted(effects, key=lambda x: -x["beta_full_ols"])
    sorted_neg = sorted(effects, key=lambda x: x["beta_full_ols"])

    positive_labels = [e["component"]     for e in sorted_pos[:k]]
    positive_betas  = [e["beta_full_ols"] for e in sorted_pos[:k]]
    negative_labels = [e["component"]     for e in sorted_neg[:k]]
    negative_betas  = [e["beta_full_ols"] for e in sorted_neg[:k]]

    # Sanity warnings (do not skip; still run the validation)
    if positive_betas[0] <= 0:
        print(f"  [{design_name}] WARNING: top positive beta_full_ols "
              f"= {positive_betas[0]:.2f} <= 0")
    if negative_betas[0] >= 0:
        print(f"  [{design_name}] WARNING: top negative beta_full_ols "
              f"= {negative_betas[0]:.2f} >= 0")

    return {
        "baseline":       [],
        "positive":       positive_labels,
        "negative":       negative_labels,
        "positive_betas": positive_betas,
        "negative_betas": negative_betas,
    }


# ---------------------------------------------------------------------------
# Run one prompt configuration on all validation problems
# ---------------------------------------------------------------------------

def run_one_config(config_name: str, active_labels: list[str],
                   problems: list[dict]) -> dict:
    n_correct = 0
    n_total = len(problems)
    problem_results = []
    consecutive_failures = 0

    print(f"    Running: {config_name} -> "
          f"{active_labels if active_labels else '[baseline]'}")

    for i, prob in enumerate(problems):
        prompt = assemble_prompt(active_labels, prob["question"])
        response_text = call_llm(prompt["system"], prompt["user"])

        if response_text == "":
            consecutive_failures += 1
            if consecutive_failures >= MAX_CONSECUTIVE_FAILURES:
                print(f"      Server may have crashed. Waiting "
                      f"{CRASH_WAIT_SECONDS}s...")
                time.sleep(CRASH_WAIT_SECONDS)
                consecutive_failures = 0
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

        if (i + 1) % 25 == 0:
            running = n_correct / (i + 1) * 100
            print(f"      Problem {i+1}/{n_total}: running acc = "
                  f"{running:.1f}%", end="\r")

        time.sleep(DELAY_BETWEEN_PROBLEMS)

    accuracy = n_correct / n_total * 100
    print(f"      Final: {n_correct}/{n_total} = {accuracy:.2f}%")

    return {
        "config_name": config_name,
        "active_labels": active_labels,
        "n_correct": n_correct,
        "n_total": n_total,
        "accuracy": accuracy,
        "problem_results": problem_results,
    }


# ---------------------------------------------------------------------------
# Singleton reference sweep (optional)
# ---------------------------------------------------------------------------

def run_singleton_reference(problems: list[dict]) -> dict:
    """
    Run all 15 components individually (k=1) on the same validation problems.
    Crash-safe: saves after each singleton, resumes from cache.
    """
    results_path = OUT_DIR / "results_singletons.json"
    existing = {}
    if results_path.exists():
        with open(results_path) as f:
            existing = json.load(f)
        print(f"  Loaded {len(existing)} cached singleton results")

    all_results = {}
    component_labels = list(COMPONENTS.keys())

    for i, label in enumerate(component_labels):
        if label in existing:
            all_results[label] = existing[label]
            print(f"    [{i+1}/15] {label}: cached "
                  f"({existing[label]['accuracy']:.2f}%)")
            continue

        print(f"\n    --- Singleton {i+1}/15: {label} ---")
        result = run_one_config(f"singleton_{label}", [label], problems)
        all_results[label] = result

        with open(results_path, "w") as f:
            json.dump(all_results, f, indent=2)

    return all_results


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    print("=" * 70)
    print("PHASE 5: VALIDATION ON GSM8K TRAIN SPLIT")
    print("=" * 70)
    print("Ranking: no-intercept OLS (beta_full_ols) from Phase 4")

    # Check ollama
    import requests
    try:
        r = requests.get("http://localhost:11434/api/tags", timeout=5)
        print(f"Ollama OK. Models: "
              f"{[m['name'] for m in r.json().get('models', [])]}")
    except Exception:
        print("ERROR: Cannot connect to Ollama.")
        return

    # Load validation problems
    print(f"\nLoading {M_VAL} problems from GSM8K train split (seed={VAL_SEED})...")
    problems = load_gsm8k_test(M_VAL, VAL_SEED)

    with open(OUT_DIR / "validation_problems.json", "w") as f:
        json.dump([{
            "question": p["question"],
            "answer_number": p["answer_number"],
        } for p in problems], f, indent=2)

    # Find designs with Phase 4 effects
    effect_files = sorted(glob.glob(str(ANALYSIS_DIR / "effects_*.csv")))
    design_names = [Path(f).stem.replace("effects_", "") for f in effect_files]
    if DESIGN_FILTER is not None:
        design_names = [d for d in design_names if d in DESIGN_FILTER]

    print(f"\nValidating {len(design_names)} designs: {design_names}")

    # ---- Shared baseline ----
    baseline_path = OUT_DIR / "results_baseline.json"
    if baseline_path.exists():
        print("\nBaseline already computed. Loading...")
        with open(baseline_path) as f:
            baseline_result = json.load(f)
    else:
        print("\nRunning BASELINE (no components)")
        baseline_result = run_one_config("baseline", [], problems)
        with open(baseline_path, "w") as f:
            json.dump(baseline_result, f, indent=2)

    baseline_acc = baseline_result["accuracy"]
    print(f"\nBaseline accuracy: {baseline_acc:.2f}%")

    # ---- Optional singleton sweep ----
    singleton_results = {}
    if RUN_SINGLETONS:
        print(f"\n{'='*60}")
        print("SINGLETON REFERENCE (one component at a time)")
        print(f"{'='*60}")
        singleton_results = run_singleton_reference(problems)

        print(f"\n  {'Component':<15} {'Train Delta':>12}")
        print("  " + "-" * 29)
        for label, result in singleton_results.items():
            delta = result["accuracy"] - baseline_acc
            print(f"  {label:<15} {delta:>+12.2f}")

        # Save singleton summary CSV
        with open(OUT_DIR / "singleton_summary.csv", "w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["component", "accuracy", "delta_from_baseline"])
            for label, result in singleton_results.items():
                delta = result["accuracy"] - baseline_acc
                writer.writerow([
                    label,
                    f"{result['accuracy']:.2f}",
                    f"{delta:.2f}",
                ])
        print(f"\n  Saved: {OUT_DIR}/singleton_summary.csv")

    # ---- Per-design validation ----
    summary_rows = []

    for design_name in design_names:
        print(f"\n{'='*60}")
        print(f"VALIDATING: {design_name}")
        print(f"{'='*60}")

        configs = build_validation_configs(design_name, k=K)
        if configs is None:
            print(f"  Effects CSV missing or malformed. Skipping.")
            continue

        print(f"  Positive set: {configs['positive']} "
              f"(betas: {[round(b, 2) for b in configs['positive_betas']]})")
        print(f"  Negative set: {configs['negative']} "
              f"(betas: {[round(b, 2) for b in configs['negative_betas']]})")

        design_results_path = OUT_DIR / f"results_{design_name}.json"
        if design_results_path.exists():
            print(f"  Already complete. Loading cached results...")
            with open(design_results_path) as f:
                design_results = json.load(f)
        else:
            design_results = {"design": design_name, "configs": configs}

            print("\n  Running POSITIVE prompt...")
            design_results["positive"] = run_one_config(
                "positive", configs["positive"], problems)

            print("\n  Running NEGATIVE prompt...")
            design_results["negative"] = run_one_config(
                "negative", configs["negative"], problems)

            with open(design_results_path, "w") as f:
                json.dump(design_results, f, indent=2)

        pos_acc = design_results["positive"]["accuracy"]
        neg_acc = design_results["negative"]["accuracy"]
        gap = pos_acc - neg_acc

        print(f"\n  Positive: {pos_acc:.2f}%")
        print(f"  Baseline: {baseline_acc:.2f}%")
        print(f"  Negative: {neg_acc:.2f}%")
        print(f"  Gap (Pos - Neg): {gap:.2f}%")

        summary_rows.append({
            "design": design_name,
            "positive_components": ", ".join(configs["positive"]),
            "negative_components": ", ".join(configs["negative"]),
            "positive_accuracy": round(pos_acc, 2),
            "baseline_accuracy": round(baseline_acc, 2),
            "negative_accuracy": round(neg_acc, 2),
            "gap_pos_minus_neg":  round(gap, 2),
            "gap_pos_minus_base": round(pos_acc - baseline_acc, 2),
            "gap_base_minus_neg": round(baseline_acc - neg_acc, 2),
        })

    # ---- Save summary ----
    with open(OUT_DIR / "validation_summary.csv", "w", newline="") as f:
        fieldnames = ["design", "positive_components", "negative_components",
                      "positive_accuracy", "baseline_accuracy",
                      "negative_accuracy",
                      "gap_pos_minus_neg", "gap_pos_minus_base",
                      "gap_base_minus_neg"]
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(summary_rows)

    # ---- Final ranking print ----
    print(f"\n{'='*70}")
    print("VALIDATION SUMMARY (ranked by Pos - Neg gap)")
    print(f"{'='*70}")
    print(f"\nBaseline accuracy: {baseline_acc:.2f}%\n")

    ranked = sorted(summary_rows, key=lambda x: -x["gap_pos_minus_neg"])
    print(f"{'Design':<20} {'Pos%':>8} {'Neg%':>8} {'Gap':>8}")
    print("-" * 48)
    for row in ranked:
        print(f"{row['design']:<20} {row['positive_accuracy']:>8.2f} "
              f"{row['negative_accuracy']:>8.2f} "
              f"{row['gap_pos_minus_neg']:>+8.2f}")

    print(f"\n\nResults saved to {OUT_DIR}/")
    print(f"  validation_problems.json  — train-split problems used")
    print(f"  results_baseline.json     — baseline prompt results")
    print(f"  results_<design>.json     — per-design pos/neg results")
    print(f"  validation_summary.csv    — ranking table")
    if RUN_SINGLETONS:
        print(f"  results_singletons.json   — per-singleton results")
        print(f"  singleton_summary.csv     — singleton summary")


if __name__ == "__main__":
    main()