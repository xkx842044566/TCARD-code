"""
Dry-run: Preview prompts for Phase 0 without making API calls.
Run this first to verify that prompt assembly looks correct.
"""

from phase0_pilot import (
    COMPONENTS, assemble_prompt, load_gsm8k_problems, RANDOM_SEED
)


def preview_prompts():
    # Load a few problems
    problems = load_gsm8k_problems(3, RANDOM_SEED)

    print("=" * 70)
    print("PROMPT PREVIEW (dry run — no API calls)")
    print("=" * 70)

    # Show baseline (no components)
    print("\n" + "=" * 70)
    print("CONFIG: baseline (no components active)")
    print("=" * 70)
    prompt = assemble_prompt([], problems[0]["question"])
    print(f"\n[SYSTEM]: {prompt['system']}")
    print(f"\n[USER]:\n{prompt['user']}")
    print(f"\n[TRUTH]: {problems[0]['answer_number']}")

    # Show a few singleton configurations
    for comp_id in [1, 3, 4, 11]:
        print("\n" + "=" * 70)
        label = COMPONENTS[comp_id]["label"]
        print(f"CONFIG: singleton_{label} (component {comp_id} only)")
        print("=" * 70)
        prompt = assemble_prompt([comp_id], problems[0]["question"])
        print(f"\n[SYSTEM]: {prompt['system']}")
        print(f"\n[USER]:\n{prompt['user']}")

    # Show a k=3 configuration (preview of what Phase 3 will look like)
    active = [1, 4, 11]  # StepByStep + OutputTag + Algebra
    labels = [COMPONENTS[c]["label"] for c in active]
    print("\n" + "=" * 70)
    print(f"CONFIG: k=3 example — {labels}")
    print("=" * 70)
    prompt = assemble_prompt(active, problems[0]["question"])
    print(f"\n[SYSTEM]: {prompt['system']}")
    print(f"\n[USER]:\n{prompt['user']}")

    # Show another k=3 combination
    active = [2, 3, 14]  # ExpertRole + OneExample + DoubleCheck
    labels = [COMPONENTS[c]["label"] for c in active]
    print("\n" + "=" * 70)
    print(f"CONFIG: k=3 example — {labels}")
    print("=" * 70)
    prompt = assemble_prompt(active, problems[1]["question"])
    print(f"\n[SYSTEM]: {prompt['system']}")
    print(f"\n[USER]:\n{prompt['user']}")

    # Summary of all 15 components
    print("\n" + "=" * 70)
    print("ALL 15 COMPONENTS")
    print("=" * 70)
    for comp_id in range(1, 16):
        c = COMPONENTS[comp_id]
        text_preview = c["text"][:60] + "..." if c["text"] and len(c["text"]) > 60 else c["text"]
        if comp_id == 3:
            text_preview = "[Worked example — see WORKED_EXAMPLE constant]"
        print(f"  {comp_id:>2}. {c['label']:<15} {text_preview}")

    # Design space stats
    from math import comb
    p, k = 15, 3
    print(f"\n{'=' * 70}")
    print(f"DESIGN SPACE SUMMARY")
    print(f"{'=' * 70}")
    print(f"  p = {p} components, k = {k} active per prompt")
    print(f"  Total possible configurations: C({p},{k}) = {comb(p,k)}")
    print(f"  Planned run size: n = 45 (about {45/comb(p,k)*100:.1f}% coverage)")
    print(f"  Target replication per component: r_bar = n*k/p = {45*3/15:.1f}")
    print(f"  Target pairwise co-occurrence: lambda_bar = n*k*(k-1)/(p*(p-1)) = {45*3*2/(15*14):.2f}")


if __name__ == "__main__":
    preview_prompts()
