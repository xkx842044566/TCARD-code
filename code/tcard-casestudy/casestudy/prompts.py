"""
Prompt assembly.

Three variants are preserved deliberately, matching the three original scripts.
Merging them would silently change what was run:

  "pilot"       Phase 0. Longer trailing format block, its own worked example,
                and Summary rendered after the question rather than before it.
  "screening"   Phase 3, the main experiment.
  "validation"  Phase 5. Identical to "screening" EXCEPT for the worked example
                text, which uses "*" rather than the multiplication sign.

Only "screening" produced the responses behind the design table and the
coefficient heatmap. "validation" produced the Delta_+ / Delta_- figure.
"pilot" fed the D_hat / sigma_hat calibration and nothing else.

See casestudy/components.py for the worked-example discrepancy.

NOTE ON THE BASELINE SYSTEM MESSAGE
-----------------------------------
When no component sets a system message, the fallback is the literal string
"Slove this problem:" (sic). This typo is present in all three original
scripts and is therefore consistent across every run, every design, and the
baseline. It is preserved verbatim: correcting the spelling would change the
null prompt and invalidate every accuracy number in the paper.
"""

from __future__ import annotations

from .components import COMPONENTS, COMPONENT_ORDER, WORKED_EXAMPLES

BASELINE_SYSTEM_MESSAGE = "Slove this problem:"  # sic -- see module docstring

VARIANTS = ("pilot", "screening", "validation")

_FORMAT_SHORT = (
    "IMPORTANT: End your response with exactly this sentence:\n"
    "The final answer is <number>"
)

_FORMAT_PILOT = (
    "IMPORTANT: Your very last line must be exactly in this format with "
    "nothing else on that line:\n"
    "The final answer is <your single numerical answer>\n"
    "Do not put any words, units, or extra numbers on that final line."
)

# Components rendered AFTER the question rather than before it.
# Phase 0 placed Summary after the question (immediately before the format
# block); Phases 3 and 5 placed it before, with the other pre-question
# instructions. Another drift between the original copies, preserved here.
_POST_QUESTION: dict[str, set[str]] = {
    "pilot": {"Summary"},
    "screening": set(),
    "validation": set(),
}


def assemble_prompt(active: list[str], question: str, variant: str) -> dict:
    """
    Build the system/user message pair for one prompt configuration.

    Parameters
    ----------
    active : component labels switched on for this run.
    question : the GSM8K problem text.
    variant : one of "pilot", "screening", "validation". Required, because
        the phases genuinely differ and a default would hide that.
    """
    if variant not in VARIANTS:
        raise ValueError(f"variant must be one of {VARIANTS}, got {variant!r}")

    unknown = set(active) - set(COMPONENTS)
    if unknown:
        raise ValueError(f"Unknown component labels: {sorted(unknown)}")

    worked_example = WORKED_EXAMPLES[variant]

    system_parts: list[str] = []
    pre_question: list[str] = []
    post_question: list[str] = []

    for label in COMPONENT_ORDER:
        if label not in active:
            continue
        if label == "ExpertRole":
            system_parts.append(COMPONENTS[label])
        elif label == "OneExample":
            pre_question.append(worked_example)
        elif label in _POST_QUESTION[variant]:
            post_question.append(COMPONENTS[label])
        else:
            pre_question.append(COMPONENTS[label])

    system_msg = " ".join(system_parts) if system_parts else BASELINE_SYSTEM_MESSAGE

    user_parts: list[str] = []
    if pre_question:
        user_parts.append("\n".join(pre_question))
        user_parts.append("")

    user_parts.append(f"Question: {question}")

    if post_question:
        user_parts.append("")
        user_parts.append("\n".join(post_question))

    user_parts.append("")
    user_parts.append(_FORMAT_PILOT if variant == "pilot" else _FORMAT_SHORT)

    return {"system": system_msg, "user": "\n".join(user_parts)}
