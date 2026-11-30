"""
Phase 0: Pilot Study for TCARD Prompt Component Screening
===========================================================
Goal: Estimate individual effects of 15 prompt components on LLM math accuracy.
       These estimates calibrate the simulation-based w1 tuning in Phase 1.

Setup:
  - 15 prompt components (binary: included or not)
  - 1 baseline run (no components) + 15 singleton runs = 16 configurations
  - Each configuration is evaluated on M fixed GSM8K problems
  - Response: proportion of problems answered correctly

Output:
  - pilot_results.json: raw results (per-problem correctness for each config)
  - pilot_summary.csv: estimated individual effects, noise level, sparsity

Usage:
  1. Set your Anthropic API key as environment variable ANTHROPIC_API_KEY
  2. Run: python phase0_pilot.py
"""

import os
import re
import json
import time
import random
import csv
from pathlib import Path

# ---------------------------------------------------------------------------
# 0. Configuration
# ---------------------------------------------------------------------------

# LLM settings
MODEL = "llama3.1:8b" #MODEL = "claude-haiku-4-5-20251001"
TEMPERATURE = 0.0        # deterministic for reproducibility
MAX_TOKENS = 1024

# Pilot settings
M = 50                   # number of GSM8K problems per configuration
BASELINE_REPEATS = 1     # repeat baseline to estimate pure noise sigma
EFFECT_THRESHOLD = 1.0   # percentage points; components above this are "active"

# Output directory
OUT_DIR = Path("pilot_output")
OUT_DIR.mkdir(exist_ok=True)

# Seed for reproducibility of problem sampling
RANDOM_SEED = 1998


# ---------------------------------------------------------------------------
# 1. Define the 15 prompt components
# ---------------------------------------------------------------------------

COMPONENTS = {
    1:  {"label": "StepByStep",
         "text": "Think through this step by step."},
    2:  {"label": "ExpertRole",
         "text": "You are an expert mathematician."},
    3:  {"label": "OneExample",
         "text": None},  # handled specially — we insert a worked example
    4:  {"label": "ReadCarefully",
         "text": "Read the question carefully and make sure you use exactly the numbers given in the problem."},
    5:  {"label": "Verify",
         "text": "After you finish, verify your answer is correct."},
    6:  {"label": "Restate",
         "text": "Begin by restating the problem in your own words."},
    7:  {"label": "Units",
         "text": "Pay attention to units and convert them if necessary."},
    8:  {"label": "Estimate",
         "text": "Before solving, estimate what a reasonable answer would be."},
    9:  {"label": "DrawTable",
         "text": "Organize the given information in a table or list before solving."},
    10: {"label": "ShowArith",
         "text": "Write out each arithmetic calculation explicitly; do not skip steps."},
    11: {"label": "Algebra",
         "text": "Define variables and set up equations before computing."},
    12: {"label": "SubProblems",
         "text": "If the problem has multiple parts, solve each part separately."},
    13: {"label": "Concise",
         "text": "Keep your reasoning concise and avoid unnecessary text."},
    14: {"label": "DoubleCheck",
         "text": "Double-check each intermediate calculation before proceeding."},
    15: {"label": "Summary",
         "text": "End with a one-sentence summary stating your final answer."},
}

# One worked example for component 3 (OneExample)
WORKED_EXAMPLE = """Here is a worked example:

Question: A farmer has 3 fields. Each field has 12 rows of corn, and each row has 
8 stalks. How many stalks of corn does the farmer have in total?
Solution: Each field has 12 × 8 = 96 stalks. The farmer has 3 fields, so the total 
is 3 × 96 = 288 stalks. The answer is 288.
"""


# ---------------------------------------------------------------------------
# 2. Load GSM8K problems
# ---------------------------------------------------------------------------

def load_gsm8k_problems(n_problems: int, seed: int) -> list[dict]:
    """
    Load GSM8K test problems.

    Each problem is a dict with keys:
      - "question": the problem text
      - "answer_number": the ground-truth numerical answer (float)
      - "answer_text": the full solution text from the dataset

    We try three strategies in order:
      (a) HuggingFace datasets library (if installed)
      (b) Local JSONL file at ./gsm8k_test.jsonl (if you downloaded it)
      (c) A small hardcoded set of 10 problems (for quick testing only)
    """
    problems = []

    # --- Strategy (a): HuggingFace datasets ---
    try:
        from datasets import load_dataset
        ds = load_dataset("openai/gsm8k", "main", split="test")
        rng = random.Random(seed)
        indices = rng.sample(range(len(ds)), min(n_problems, len(ds)))
        for idx in indices:
            item = ds[idx]
            answer_text = item["answer"]
            # GSM8K format: solution text ending with #### <number>
            num = extract_gsm8k_answer(answer_text)
            problems.append({
                "question": item["question"],
                "answer_number": num,
                "answer_text": answer_text,
            })
        print(f"Loaded {len(problems)} problems from HuggingFace GSM8K dataset.")
        return problems
    except Exception as e:
        print(f"HuggingFace datasets not available ({e}). Trying local file...")

    # --- Strategy (b): Local JSONL file ---
    local_path = Path("gsm8k_train.jsonl")
    if local_path.exists():
        all_items = []
        with open(local_path) as f:
            for line in f:
                all_items.append(json.loads(line))
        rng = random.Random(seed)
        sampled = rng.sample(all_items, min(n_problems, len(all_items)))
        for item in sampled:
            answer_text = item["answer"]
            num = extract_gsm8k_answer(answer_text)
            problems.append({
                "question": item["question"],
                "answer_number": num,
                "answer_text": answer_text,
            })
        print(f"Loaded {len(problems)} problems from local file.")
        return problems

    # --- Strategy (c): Hardcoded mini-set for testing ---
    print("WARNING: Using hardcoded mini-set (10 problems). "
          "Install 'datasets' or provide gsm8k_test.jsonl for full experiment.")
    hardcoded = [
        {"question": "Natalia sold clips to 48 of her friends in April, and then she sold half as many clips in May. How many clips did Natalia sell altogether in April and May?",
         "answer_number": 72.0,
         "answer_text": "#### 72"},
        {"question": "Weng earns $12 an hour for babysitting. Yesterday, she just did 50 minutes of babysitting. How much did she earn?",
         "answer_number": 10.0,
         "answer_text": "#### 10"},
        {"question": "Betty is saving money for a new wallet which costs $100. Betty has only half of the money she needs. Her parents decided to give her $15 for that purpose, and her grandparents twice as much as her parents. How much more money does Betty need to make to buy the wallet?",
         "answer_number": 5.0,
         "answer_text": "#### 5"},
        {"question": "Julie is reading a 120-page book. Yesterday, she was able to read 12 pages and today, she read twice as many pages as yesterday. If she wants to read half of the remaining pages tomorrow, how many pages should she read?",
         "answer_number": 42.0,
         "answer_text": "#### 42"},
        {"question": "James writes a 3-page letter to 2 different friends twice a week. How many pages does he write a year?",
         "answer_number": 624.0,
         "answer_text": "#### 624"},
        {"question": "Mark has a garden with flowers. He planted plants of three colors in it. Ten of them are yellow, and there are 80% more of those in red. Blue flowers make up only 25% of red flowers. How many flowers does Mark have in his garden?",
         "answer_number": 35.0,
         "answer_text": "#### 35"},
        {"question": "Albert is wondering how much pizza he can eat in one day. He buys 2 large pizzas and 2 small pizzas. A large pizza has 16 slices and a small pizza has 8 slices. If he eats it all, how many pieces does he eat that day?",
         "answer_number": 48.0,
         "answer_text": "#### 48"},
        {"question": "Ken created a care package to send to his brother, who was away at boarding school. Ken placed a box on a scale, and then he poured into the box enough jelly beans to bring the weight to 2 pounds. Then, he added enough brownies to cause the weight to triple. Next, he added another 2 pounds of jelly beans. And finally, he added enough gummy worms to double the weight once again. What was the final weight of the box of goodies, in pounds?",
         "answer_number": 16.0,
         "answer_text": "#### 16"},
        {"question": "Alexis is applying for a new job and bought a new set of business clothes to wear to the interview. She went to a department store with a budget of $200 and spent $30 on a button-up shirt, $46 on suit pants, $38 on a suit coat, $11 on socks, and $18 on a belt. She also purchased a pair of shoes, but lost the receipt for them. She has $16 left from her budget. How much did she pay for the shoes?",
         "answer_number": 41.0,
         "answer_text": "#### 41"},
        {"question": "Tina makes $18.00 an hour. If she works more than 8 hours per shift, she is eligible for overtime, which is paid by your hourly wage + 1/2 your hourly wage. If she works 10 hours every day for 5 days, how much money does she make?",
         "answer_number": 990.0,
         "answer_text": "#### 990"},
    ]
    return hardcoded[:min(n_problems, len(hardcoded))]


def extract_gsm8k_answer(answer_text: str) -> float:
    """Extract the numerical answer from GSM8K answer text (after ####)."""
    match = re.search(r"####\s*([\d,.\-]+)", answer_text)
    if match:
        return float(match.group(1).replace(",", ""))
    # Fallback: try to find the last number in the text
    numbers = re.findall(r"[\d,]+\.?\d*", answer_text)
    if numbers:
        return float(numbers[-1].replace(",", ""))
    return float("nan")


# ---------------------------------------------------------------------------
# 3. Prompt assembly
# ---------------------------------------------------------------------------

def assemble_prompt(active_components: list[int], question: str) -> dict:
    """
    Assemble a prompt from the active component indices.
    
    PATCH: Forces a strict output format as the very last instruction,
    telling the LLM to write ONLY a number after #### on the final line.
    """
    # Fixed ordering: determines where each component appears in the prompt
    COMPONENT_ORDER = [2, 6, 8, 9, 3, 1, 11, 12, 10, 7, 5, 14, 13, 4, 15]
 
    system_parts = []
    pre_question_parts = []
    post_question_parts = []
 
    for comp_id in COMPONENT_ORDER:
        if comp_id not in active_components:
            continue
 
        if comp_id == 2:  # ExpertRole goes in system message
            system_parts.append(COMPONENTS[comp_id]["text"])
        elif comp_id == 3:  # OneExample goes before the question
            pre_question_parts.append(WORKED_EXAMPLE)
        elif comp_id == 15:  # Summary goes after the question (before format block)
            post_question_parts.append(COMPONENTS[comp_id]["text"])
        else:
            pre_question_parts.append(COMPONENTS[comp_id]["text"])
 
    # Build system message
    system_msg = " ".join(system_parts) if system_parts else "Slove this problem:"
 
    # Build user message
    user_parts = []
    if pre_question_parts:
        user_parts.append("\n".join(pre_question_parts))
        user_parts.append("")  # blank line before question
    
    user_parts.append(f"Question: {question}")
    
    if post_question_parts:
        user_parts.append("")
        user_parts.append("\n".join(post_question_parts))
 
    # CRITICAL: Strict output format as the VERY LAST thing in the prompt.
    # This must come after everything else so the LLM sees it right before generating.
    user_parts.append("")
    user_parts.append(
        "IMPORTANT: Your very last line must be exactly in this format with nothing else on that line:\n"
        "The final answer is <your single numerical answer>\n"
        "Do not put any words, units, or extra numbers on that final line."
    )
 
    user_msg = "\n".join(user_parts)
    return {"system": system_msg, "user": user_msg}


# ---------------------------------------------------------------------------
# 4. LLM calling and answer parsing
# ---------------------------------------------------------------------------

def call_llm(system_msg: str, user_msg: str, max_retries: int = 3) -> str:
    """Call a local ollama model with timeout and retry logic."""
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
                "options": {
                    "temperature": 0.0,
                    "num_predict": MAX_TOKENS,  # cap generation length
                },
            }, timeout=120)  # 120-second hard timeout
            return response.json()["message"]["content"]

        except requests.exceptions.Timeout:
            print(f"    [WARN] Timeout on attempt {attempt}/{max_retries}")
        except requests.exceptions.ConnectionError:
            print(f"    [WARN] Connection error on attempt {attempt}/{max_retries}, "
                  "waiting 10s...")
            time.sleep(10)
        except Exception as e:
            print(f"    [WARN] Unexpected error on attempt {attempt}/{max_retries}: {e}")

        if attempt < max_retries:
            time.sleep(3)

    print("    [ERROR] All retries failed, returning empty response")
    return ""
    
# def call_llm(system_msg: str, user_msg: str) -> str:
#     """Call the Anthropic API and return the assistant's text response."""
#     import anthropic
#     client = anthropic.Anthropic()  # reads ANTHROPIC_API_KEY from env

#     message = client.messages.create(
#         model=MODEL,
#         max_tokens=MAX_TOKENS,
#         temperature=TEMPERATURE,
#         system=system_msg,
#         messages=[{"role": "user", "content": user_msg}],
#     )
#     return message.content[0].text


def parse_llm_answer(response_text: str) -> float:
    """Extract the number from the last non-empty line."""
    lines = [l.strip() for l in response_text.strip().split("\n") if l.strip()]
    if not lines:
        return float("nan")
    
    match = re.search(r"(\d[\d,]*\.?\d*)\s*$", lines[-1])
    if match:
        return float(match.group(1).replace(",", ""))
    
    return float("nan")

def check_answer(parsed: float, truth: float, tol: float = 0.01) -> bool:
    """Check if the parsed answer matches the ground truth within tolerance."""
    if parsed != parsed or truth != truth:  # NaN check
        return False
    return abs(parsed - truth) < tol + 1e-9 * abs(truth)


# ---------------------------------------------------------------------------
# 5. Run one configuration
# ---------------------------------------------------------------------------

def run_configuration(
    config_name: str,
    active_components: list[int],
    problems: list[dict],
    delay: float = 0.1,
) -> dict:
    """
    Run all problems under one prompt configuration.

    Returns a dict with:
      - config_name, active_components
      - per_problem: list of {question, truth, parsed, correct, response}
      - accuracy: float (proportion correct)
    """
    #has_output_tag = (4 in active_components)
    results = []

    for i, prob in enumerate(problems):
        prompt = assemble_prompt(active_components, prob["question"])

        try:
            response_text = call_llm(prompt["system"], prompt["user"])
            #print(f"--- RAW RESPONSE ---\n{response_text}\n--- END ---")
        except Exception as e:
            print(f"  [ERROR] Problem {i+1}: {e}")
            response_text = ""

        parsed = parse_llm_answer(response_text)
        correct = check_answer(parsed, prob["answer_number"])

        results.append({
            "problem_idx": i,
            "question": prob["question"][:80] + "...",
            "truth": prob["answer_number"],
            "parsed": parsed,
            "correct": correct,
            "response_length": len(response_text),
        })

        # Progress
        status = "✓" if correct else "✗"
        print(f"  [{config_name}] Problem {i+1}/{len(problems)}: "
              f"truth={prob['answer_number']}, parsed={parsed}, {status}")

        time.sleep(delay)  # rate limiting

    accuracy = sum(r["correct"] for r in results) / len(results) * 100
    print(f"  [{config_name}] Accuracy: {accuracy:.1f}%\n")

    return {
        "config_name": config_name,
        "active_components": active_components,
        "per_problem": results,
        "accuracy": accuracy,
    }


# ---------------------------------------------------------------------------
# 6. Main pilot study
# ---------------------------------------------------------------------------

def run_pilot():
    """Execute the full Phase 0 pilot study."""

    print("=" * 70)
    print("PHASE 0: PILOT STUDY FOR TCARD PROMPT COMPONENT SCREENING")
    print("=" * 70)

    # Check LLM backend
    import requests
    try:
        r = requests.get("http://localhost:11434/api/tags", timeout=5)
        models = [m["name"] for m in r.json().get("models", [])]
        print(f"\nOllama is running. Available models: {models}")
        if MODEL not in models:
            print(f"WARNING: Model '{MODEL}' not found. Pull it with: ollama pull {MODEL}")
            return
    except Exception:
        print("\nERROR: Cannot connect to Ollama at localhost:11434.")
        print("  Start it with: CUDA_VISIBLE_DEVICES=1 ollama serve &")
        return

    # Load problems
    print(f"\nLoading {M} GSM8K problems (seed={RANDOM_SEED})...")
    problems = load_gsm8k_problems(M, RANDOM_SEED)
    print(f"Loaded {len(problems)} problems.\n")

    # Save the problem set for reproducibility
    with open(OUT_DIR / "problems.json", "w") as f:
        json.dump([{"question": p["question"], "answer_number": p["answer_number"]}
                    for p in problems], f, indent=2)

    all_results = {}

    # ---- Baseline runs (repeated for noise estimation) ----
    print("-" * 70)
    print(f"Running BASELINE (no components) × {BASELINE_REPEATS} repeats")
    print("-" * 70)

    baseline_accuracies = []
    for rep in range(BASELINE_REPEATS):
        config_name = f"baseline_rep{rep+1}"
        print(f"\n--- {config_name} ---")
        result = run_configuration(config_name, [], problems)
        all_results[config_name] = result
        baseline_accuracies.append(result["accuracy"])

    baseline_mean = sum(baseline_accuracies) / len(baseline_accuracies)
    if len(baseline_accuracies) > 1:
        baseline_std = (sum((a - baseline_mean)**2 for a in baseline_accuracies)
                        / (len(baseline_accuracies) - 1)) ** 0.5
    else:
        baseline_std = 0.0

    print(f"\nBaseline accuracy: {baseline_mean:.2f}% ± {baseline_std:.2f}%")

    # ---- Singleton runs (one component at a time) ----
    print("\n" + "-" * 70)
    print("Running SINGLETON configurations (one component each)")
    print("-" * 70)

    singleton_results = {}
    total_configs = 15
    pilot_start = time.time()
    for idx, comp_id in enumerate(range(1, 16)):
        config_name = f"singleton_{COMPONENTS[comp_id]['label']}"
        elapsed = time.time() - pilot_start
        if idx > 0:
            eta = elapsed / idx * (total_configs - idx) / 60
            print(f"\n--- {config_name} (component {comp_id}) "
                  f"[{idx+1}/{total_configs}, ETA: {eta:.1f} min] ---")
        else:
            print(f"\n--- {config_name} (component {comp_id}) "
                  f"[{idx+1}/{total_configs}] ---")
        result = run_configuration(config_name, [comp_id], problems)
        all_results[config_name] = result
        singleton_results[comp_id] = result["accuracy"]

        # Save intermediate results after each config (in case of interruption)
        with open(OUT_DIR / "pilot_results_partial.json", "w") as f:
            serializable = {}
            for k, v in all_results.items():
                sv = dict(v)
                sv["per_problem"] = [
                    {kk: (bool(vv) if isinstance(vv, bool) else vv)
                     for kk, vv in pp.items()}
                    for pp in v["per_problem"]
                ]
                serializable[k] = sv
            json.dump(serializable, f, indent=2)

    # ---- Compute individual effects ----
    print("\n" + "=" * 70)
    print("PILOT RESULTS SUMMARY")
    print("=" * 70)

    effects = {}
    for comp_id in range(1, 16):
        delta = singleton_results[comp_id] - baseline_mean
        effects[comp_id] = {
            "label": COMPONENTS[comp_id]["label"],
            "singleton_accuracy": singleton_results[comp_id],
            "delta": delta,
            "abs_delta": abs(delta),
        }

    # Sort by absolute effect size
    sorted_effects = sorted(effects.values(), key=lambda x: -x["abs_delta"])

    print(f"\nBaseline accuracy (mean of {BASELINE_REPEATS} reps): "
          f"{baseline_mean:.2f}%")
    print(f"Baseline run-to-run std (sigma_hat): {baseline_std:.2f}%")
    print(f"\nIndividual effects (sorted by |delta|):")
    print(f"{'Rank':<5} {'Component':<15} {'Accuracy':<12} {'Delta':<10} {'Active?'}")
    print("-" * 55)

    active_count = 0
    for rank, eff in enumerate(sorted_effects, 1):
        is_active = eff["abs_delta"] > EFFECT_THRESHOLD
        if is_active:
            active_count += 1
        marker = " ***" if is_active else ""
        print(f"{rank:<5} {eff['label']:<15} {eff['singleton_accuracy']:>8.2f}%   "
              f"{eff['delta']:>+7.2f}%  {marker}")

    # ---- Compute calibration quantities for Phase 1 ----
    active_effects = [e for e in sorted_effects if e["abs_delta"] > EFFECT_THRESHOLD]
    inactive_effects = [e for e in sorted_effects if e["abs_delta"] <= EFFECT_THRESHOLD]

    q_hat = len(active_effects)
    if active_effects:
        D_hat = sum(e["abs_delta"] for e in active_effects) / len(active_effects)
    else:
        D_hat = 0.0

    # Noise estimate: use baseline std if available, otherwise use std of inactive deltas
    if baseline_std > 0:
        sigma_hat = baseline_std
    elif len(inactive_effects) > 1:
        mean_inactive = sum(e["delta"] for e in inactive_effects) / len(inactive_effects)
        sigma_hat = (sum((e["delta"] - mean_inactive)**2 for e in inactive_effects)
                     / (len(inactive_effects) - 1)) ** 0.5
    else:
        sigma_hat = 1.0  # fallback

    snr_hat = D_hat / sigma_hat if sigma_hat > 0 else float("inf")

    print(f"\n{'=' * 55}")
    print(f"CALIBRATION FOR PHASE 1 (w1 tuning)")
    print(f"{'=' * 55}")
    print(f"  Estimated sparsity (q_hat):         {q_hat}")
    print(f"  Mean active effect size (D_hat):     {D_hat:.2f}%")
    print(f"  Noise level (sigma_hat):             {sigma_hat:.2f}%")
    print(f"  Signal-to-noise ratio (SNR):         {snr_hat:.2f}")
    print(f"  Effect threshold used:               {EFFECT_THRESHOLD}%")

    # ---- Save everything ----

    # Raw results
    with open(OUT_DIR / "pilot_results.json", "w") as f:
        # Convert booleans for JSON
        serializable = {}
        for k, v in all_results.items():
            sv = dict(v)
            sv["per_problem"] = [
                {kk: (bool(vv) if isinstance(vv, bool) else vv)
                 for kk, vv in pp.items()}
                for pp in v["per_problem"]
            ]
            serializable[k] = sv
        json.dump(serializable, f, indent=2)

    # Summary CSV
    with open(OUT_DIR / "pilot_summary.csv", "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["component_id", "label", "singleton_accuracy",
                         "delta", "abs_delta", "active"])
        for comp_id in range(1, 16):
            e = effects[comp_id]
            writer.writerow([
                comp_id, e["label"], f"{e['singleton_accuracy']:.2f}",
                f"{e['delta']:.2f}", f"{e['abs_delta']:.2f}",
                1 if e["abs_delta"] > EFFECT_THRESHOLD else 0
            ])

    # Calibration parameters for Phase 1
    calibration = {
        "baseline_mean": baseline_mean,
        "baseline_std": baseline_std,
        "baseline_repeats": BASELINE_REPEATS,
        "q_hat": q_hat,
        "D_hat": D_hat,
        "sigma_hat": sigma_hat,
        "snr_hat": snr_hat,
        "effect_threshold": EFFECT_THRESHOLD,
        "effects": {comp_id: effects[comp_id] for comp_id in range(1, 16)},
        "active_components": [e["label"] for e in active_effects],
        "model": MODEL,
        "temperature": TEMPERATURE,
        "n_problems": len(problems),
        "random_seed": RANDOM_SEED,
    }
    with open(OUT_DIR / "pilot_calibration.json", "w") as f:
        json.dump(calibration, f, indent=2)

    print(f"\nResults saved to {OUT_DIR}/")
    print(f"  pilot_results.json      — raw per-problem results")
    print(f"  pilot_summary.csv       — effect estimates table")
    print(f"  pilot_calibration.json  — calibration params for Phase 1")
    print(f"  problems.json           — the {len(problems)} problems used")

    return calibration


# ---------------------------------------------------------------------------
# 7. Entry point
# ---------------------------------------------------------------------------

if __name__ == "__main__":
    calibration = run_pilot()