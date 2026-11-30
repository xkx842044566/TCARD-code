"""
Local Ollama backend.

All model settings come from config/experiment.yaml. The original scripts
duplicated this caller three times with the model string, temperature, and
endpoint hardcoded in each copy.
"""

from __future__ import annotations

import time

import requests

from .config import section

_MODEL = section("model")
_RUNTIME = section("runtime")


def check_server() -> list[str]:
    """
    Verify Ollama is reachable and the configured model is pulled.
    Returns the list of available model names. Raises on failure.
    """
    tags_url = _MODEL["endpoint"].rsplit("/api/", 1)[0] + "/api/tags"
    try:
        r = requests.get(tags_url, timeout=5)
        available = [m["name"] for m in r.json().get("models", [])]
    except Exception as e:
        raise RuntimeError(
            f"Cannot reach Ollama at {tags_url}. Start it with:\n"
            f"  CUDA_VISIBLE_DEVICES=1 ollama serve &"
        ) from e

    if _MODEL["name"] not in available:
        raise RuntimeError(
            f"Model {_MODEL['name']!r} not found. Pull it with:\n"
            f"  ollama pull {_MODEL['name']}\n"
            f"Available: {available}"
        )
    return available


def call_llm(system_msg: str, user_msg: str, max_retries: int | None = None) -> str:
    """
    One chat completion. Returns "" after exhausting retries, which the callers
    treat as a failed run for crash detection.
    """
    if max_retries is None:
        max_retries = _RUNTIME["llm_max_retries"]

    for attempt in range(1, max_retries + 1):
        try:
            response = requests.post(
                _MODEL["endpoint"],
                json={
                    "model": _MODEL["name"],
                    "messages": [
                        {"role": "system", "content": system_msg},
                        {"role": "user", "content": user_msg},
                    ],
                    "stream": False,
                    "options": {
                        "temperature": _MODEL["temperature"],
                        "num_predict": _MODEL["max_tokens"],
                    },
                },
                timeout=_MODEL["request_timeout_s"],
            )
            return response.json()["message"]["content"]
        except Exception:
            if attempt < max_retries:
                time.sleep(5)
    return ""


class CrashGuard:
    """
    Pause and retry when the inference server dies mid-sweep.

    Replaces the identical consecutive-failure counters that were inlined in
    phase3_experiment.py and phase5_validation.py.
    """

    def __init__(self) -> None:
        self.max_failures = _RUNTIME["max_consecutive_failures"]
        self.wait_s = _RUNTIME["crash_wait_s"]
        self._consecutive = 0

    def record(self, ok: bool) -> None:
        if ok:
            self._consecutive = 0
            return
        self._consecutive += 1
        if self._consecutive >= self.max_failures:
            print(
                f"  [CRASH GUARD] {self._consecutive} consecutive failures. "
                f"Waiting {self.wait_s}s for the server to recover."
            )
            time.sleep(self.wait_s)
            self._consecutive = 0
