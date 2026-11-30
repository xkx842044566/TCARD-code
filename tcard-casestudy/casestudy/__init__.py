"""
Shared library for the TCARD prompt-component screening case study.

Scripts in scripts/ import from here. Nothing in this package writes files or
calls the LLM at import time.
"""

from .components import COMPONENTS, COMPONENT_ORDER, LABELS, WORKED_EXAMPLES
from .designs import design_name, is_design_file, load_design_matrix
from .config import CONFIG, DATA_DIR, OUTPUT_DIR, out_dir, section
from .gsm8k import check_answer, load_problems, parse_llm_answer
from .llm import CrashGuard, call_llm, check_server
from .prompts import BASELINE_SYSTEM_MESSAGE, assemble_prompt

__all__ = [
    "COMPONENTS", "COMPONENT_ORDER", "LABELS", "WORKED_EXAMPLES",
    "CONFIG", "DATA_DIR", "OUTPUT_DIR", "out_dir", "section",
    "load_design_matrix", "is_design_file", "design_name",
    "load_problems", "parse_llm_answer", "check_answer",
    "call_llm", "check_server", "CrashGuard",
    "assemble_prompt", "BASELINE_SYSTEM_MESSAGE",
]
