#!/usr/bin/env python3
"""List open-weights candidates on Modelsell (.env.modelsell_6m) and smoke-test top replacements for Model #6."""

from __future__ import annotations

import json
import pathlib
import urllib.request

ROOT = pathlib.Path(__file__).resolve().parent.parent


def read_env(p: pathlib.Path) -> dict[str, str]:
    out: dict[str, str] = {}
    for line in p.read_text(encoding="utf-8").splitlines():
        if line.strip() and not line.startswith("#") and "=" in line:
            k, v = line.split("=", 1)
            out[k.strip()] = v.strip()
    return out


def fetch_models(base: str, key: str) -> list[str]:
    req = urllib.request.Request(
        f"{base.rstrip('/')}/models",
        headers={"Authorization": f"Bearer {key}", "User-Agent": "BioSeeki/1.5"},
    )
    with urllib.request.urlopen(req, timeout=25) as resp:
        data = json.loads(resp.read().decode("utf-8"))
    return sorted(m["id"] for m in data.get("data", []) if "id" in m)


def ping(base: str, key: str, model: str, temp: float = 0.0) -> bool:
    payload = json.dumps({
        "model": model,
        "temperature": temp,
        "response_format": {"type": "json_object"},
        "messages": [
            {"role": "system", "content": "Return strict JSON: {\"status\": \"ok\"}"},
            {"role": "user", "content": "Ping."},
        ],
    }).encode("utf-8")
    req = urllib.request.Request(
        f"{base.rstrip('/')}/chat/completions",
        data=payload,
        headers={"Content-Type": "application/json", "Authorization": f"Bearer {key}", "User-Agent": "BioSeeki/1.5"},
    )
    try:
        with urllib.request.urlopen(req, timeout=30) as resp:
            body = json.loads(resp.read().decode("utf-8"))
        print(f"[OK] {model} -> returned={body.get('model')} usage={body.get('usage')} text={body['choices'][0]['message']['content'][:60]}")
        return True
    except Exception as exc:  # noqa: BLE001
        err_txt = str(exc)
        if hasattr(exc, "read"):
            err_txt += " " + exc.read().decode("utf-8", errors="ignore")[:140]
        print(f"[ERR] {model} -> {err_txt}")
        return False


def main() -> int:
    m6 = read_env(ROOT / ".env.modelsell_6m")
    models = fetch_models(m6["BIOSEEKI_LLM_BASE_URL"], m6["BIOSEEKI_LLM_API_KEY"])
    keywords = ("gemma", "llama", "kimi", "mimo", "mistral", "gpt-oss", "qwen3.6", "qwen3.5", "qwen3-")
    matched = [m for m in models if any(k in m.lower() for k in keywords) and "minimax" not in m.lower()]
    print("Matched Modelsell open-weights candidates:", json.dumps(matched, indent=2))

    # Pick concrete candidates to smoke test
    candidates = []
    for preferred in (
        "gemma-4-26b-a4b",
        "gemma-4-31b-it",
        "gemma-3-27b-it",
        "kimi-k2.6",
        "kimi-k2.5",
        "mimo-v2.6-flash",
        "gpt-oss-120b",
        "gpt-oss-20b",
    ):
        if preferred in models:
            candidates.append(preferred)
    # Also add any other gemma/llama found (up to 4)
    for m in matched:
        if any(k in m.lower() for k in ("gemma", "llama")) and m not in candidates and len(candidates) < 10:
            candidates.append(m)

    print("Smoke-testing:", candidates)
    for c in candidates:
        ping(m6["BIOSEEKI_LLM_BASE_URL"], m6["BIOSEEKI_LLM_API_KEY"], c, 0.0)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
