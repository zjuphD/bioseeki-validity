#!/usr/bin/env python3
"""Query available flagship OpenAI models and Modelsell Qwen open-weights models."""

from __future__ import annotations

import json
import pathlib
import urllib.request

ROOT = pathlib.Path(__file__).resolve().parent.parent


def read_env_file(path: pathlib.Path) -> dict[str, str]:
    out: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if line and not line.startswith("#") and "=" in line:
            k, v = line.split("=", 1)
            out[k.strip()] = v.strip()
    return out


def fetch_models(base_url: str, api_key: str) -> list[str]:
    req = urllib.request.Request(
        f"{base_url.rstrip('/')}/models",
        headers={"Authorization": f"Bearer {api_key}", "User-Agent": "BioSeeki-Probe/1.5"},
    )
    with urllib.request.urlopen(req, timeout=30) as resp:
        data = json.loads(resp.read().decode("utf-8"))
    return sorted(m["id"] for m in data.get("data", []) if "id" in m)


def main() -> int:
    oai = read_env_file(ROOT / ".env.openai")
    oai_models = fetch_models(oai["BIOSEEKI_LLM_BASE_URL"], oai["BIOSEEKI_LLM_API_KEY"])
    interesting_oai = [m for m in oai_models if any(k in m for k in ("gpt-5", "gpt-4.1", "gpt-4o", "o3", "o4"))]
    print("OpenAI flagship candidates:", json.dumps(interesting_oai[:50], indent=2))

    ms = read_env_file(ROOT / ".env.local")
    try:
        ms_models = fetch_models(ms["BIOSEEKI_LLM_BASE_URL"], ms["BIOSEEKI_LLM_API_KEY"])
        qwen_ms = [m for m in ms_models if "qwen" in m.lower()]
        print("Modelsell Qwen candidates:", json.dumps(qwen_ms[:40], indent=2))
    except Exception as exc:  # noqa: BLE001
        print("Modelsell /models query note:", exc)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
