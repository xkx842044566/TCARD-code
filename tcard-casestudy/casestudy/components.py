"""
The 15 candidate prompt components (Table 1 of the paper).

This module is the ONLY definition of the component texts, the worked example,
and the fixed prompt ordering. The original pipeline carried three separate
copies (phase0_pilot.py, phase3_experiment.py, phase5_validation.py), which is
how they drifted apart.

COMPONENT_ORDER fixes where each component appears in the assembled prompt, so
that the only thing varying between runs is which components are switched on.

THE WORKED EXAMPLE DRIFTED ACROSS PHASES
----------------------------------------
The OneExample component inserts a worked example, and its text was NOT the
same in all three original scripts:

  phase0  multiplication sign U+00D7, closing sentence "The answer is 288."
          (with a period, and without the word "final")
  phase3  the same U+00D7 text, closing "The final answer is 288" (no period)
  phase5  ASCII "*" instead of U+00D7, and no trailing spaces on two lines

phase3 versus phase5 is the consequential pair: OneExample is one of the 15
screened components, so any design that ranked it into its positive or negative
top-3 was validated against a different version of the component than the one
it screened.

All three variants are preserved verbatim below so the pipeline reproduces what
was actually run. Do not unify them without re-running the affected phase.
"""

from __future__ import annotations

COMPONENTS: dict[str, str | None] = {
    "StepByStep":    "Think through this step by step.",
    "ExpertRole":    "You are an expert mathematician.",
    "OneExample":    None,  # handled specially: inserts the worked example
    "ReadCarefully": "Read the question carefully and make sure you use exactly "
                     "the numbers given in the problem.",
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

# Canonical column order for design matrices and coefficient vectors.
# Matches the row order of Table 1 and the component IDs 1..15 used in Phase 0.
LABELS: list[str] = list(COMPONENTS.keys())

# Position of each component within the assembled prompt. Grouped as:
#   role setting -> pre-processing -> reasoning strategy -> in-context example
#   -> post-processing -> output formatting
COMPONENT_ORDER: list[str] = [
    "ExpertRole", "Restate", "Estimate", "DrawTable",
    "OneExample", "StepByStep", "Algebra", "SubProblems",
    "ShowArith", "Units", "Verify", "DoubleCheck",
    "Concise", "ReadCarefully", "Summary",
]

# Preserved byte for byte, trailing spaces and all. See the module docstring.
WORKED_EXAMPLE_PILOT = (
    "Here is a worked example:\n\n"
    "Question: A farmer has 3 fields. Each field has 12 rows of corn, and each row has \n"
    "8 stalks. How many stalks of corn does the farmer have in total?\n"
    "Solution: Each field has 12 \u00d7 8 = 96 stalks. The farmer has 3 fields, so the total \n"
    "is 3 \u00d7 96 = 288 stalks. The answer is 288.\n"
)

WORKED_EXAMPLE_SCREENING = (
    "Here is a worked example:\n\n"
    "Question: A farmer has 3 fields. Each field has 12 rows of corn, and each row has \n"
    "8 stalks. How many stalks of corn does the farmer have in total?\n"
    "Solution: Each field has 12 \u00d7 8 = 96 stalks. The farmer has 3 fields, so the total \n"
    "is 3 \u00d7 96 = 288 stalks. The final answer is 288\n"
)

WORKED_EXAMPLE_VALIDATION = (
    "Here is a worked example:\n\n"
    "Question: A farmer has 3 fields. Each field has 12 rows of corn, and each row has\n"
    "8 stalks. How many stalks of corn does the farmer have in total?\n"
    "Solution: Each field has 12 * 8 = 96 stalks. The farmer has 3 fields, so the total\n"
    "is 3 * 96 = 288 stalks. The final answer is 288\n"
)

WORKED_EXAMPLES: dict[str, str] = {
    "pilot": WORKED_EXAMPLE_PILOT,
    "screening": WORKED_EXAMPLE_SCREENING,
    "validation": WORKED_EXAMPLE_VALIDATION,
}

assert set(COMPONENT_ORDER) == set(COMPONENTS), "COMPONENT_ORDER must cover every component"
assert len(COMPONENTS) == 15, "The case study screens exactly p = 15 components"
