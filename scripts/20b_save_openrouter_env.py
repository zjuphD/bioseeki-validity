#!/usr/bin/env python3
"""Save OpenRouter API key from macOS clipboard into .env.openrouter (chmod 600) without printing the secret."""

from __future__ import annotations

import os
import pathlib
import subprocess

ROOT = pathlib.Path(__file__).resolve().parent.parent
ENV_PATH = ROOT / ".env.openrouter"


def main() -> int:
    key = subprocess.check_output(["pbpaste"], text=True).strip()
    if not key.startswith("sk-or-v1-") or len(key) < 20:
        print(f"Clipboard does not contain an sk-or-v1-* key (len={len(key)}).")
        return 1
    content = (
        "BIOSEEKI_LLM_BASE_URL=https://openrouter.ai/api/v1\n"
        f"BIOSEEKI_LLM_API_KEY={key}\n"
    )
    ENV_PATH.write_text(content, encoding="utf-8")
    os.chmod(ENV_PATH, 0o600)
    print(f"Saved .env.openrouter securely (len={len(key)}, tail={key[-4:]}, mode=0600).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
