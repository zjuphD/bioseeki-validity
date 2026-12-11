#!/usr/bin/env python3
"""Query public OpenRouter /api/v1/models catalog for our 3x3 factorial candidates."""

from __future__ import annotations

import json
import urllib.request


def main() -> int:
    req = urllib.request.Request(
        "https://openrouter.ai/api/v1/models",
        headers={"User-Agent": "BioSeeki-Catalog/1.5"},
    )
    with urllib.request.urlopen(req, timeout=30) as resp:
        data = json.loads(resp.read().decode("utf-8"))
    models = data.get("data", [])
    print(f"Total OpenRouter models: {len(models)}")
    groups = {
        "gemini-4": [],
        "minimax": [],
        "gpt-oss": [],
        "gemma-4": [],
        "qwen": [],
    }
    for m in models:
        mid = m.get("id", "")
        low = mid.lower()
        pricing = m.get("pricing", {})
        prompt_m = float(pricing.get("prompt", 0) or 0) * 1e6
        comp_m = float(pricing.get("completion", 0) or 0) * 1e6
        entry = f"{mid:45s}  in=${prompt_m:.3f}/M  out=${comp_m:.3f}/M"
        if "gemini-4" in low or "neon" in low or "hydrogen" in low:
            groups["gemini-4"].append(entry)
        if "minimax" in low and ("m4" in low or "m3" in low or "m2.5" in low):
            groups["minimax"].append(entry)
        if "gpt-oss" in low:
            groups["gpt-oss"].append(entry)
        if "gemma-4" in low or "gemma4" in low:
            groups["gemma-4"].append(entry)
        if "qwen" in low and ("qwen4" in low or "qwen-4" in low or "35b" in low or "qwen3.6" in low):
            groups["qwen"].append(entry)

    for g, items in groups.items():
        print(f"\n=== {g} ({len(items)}) ===")
        for it in sorted(items):
            print(" ", it)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
