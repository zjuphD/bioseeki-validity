#!/usr/bin/env python3
"""Minimal 1-call connectivity smoke test for real LLM API configured in .env.local."""

from __future__ import annotations

import json
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from validity_compiler.adapt_llm import LLMAdapter  # noqa: E402


def main() -> int:
    llm = LLMAdapter(mode="api", workspace_root=ROOT)
    out, usage = llm._call_chat_api(
        system_prompt="Return strict JSON: {\"status\": \"ok\", \"echo\": \"ready\"}.",
        user_prompt="Ping connectivity check.",
        json_mode=True,
    )
    print(json.dumps({
        "base_url": llm.base_url,
        "requested_model": llm.model,
        "returned_model": llm.last_model_snapshot,
        "system_fingerprint": llm.last_system_fingerprint,
        "usage": usage,
        "response": out,
    }, indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
