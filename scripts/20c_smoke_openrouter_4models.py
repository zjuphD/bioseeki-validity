#!/usr/bin/env python3
"""Smoke-test the 4 selected OpenRouter models for our 3x3 factorial matrix."""

from __future__ import annotations

import json
import pathlib
import urllib.request

ROOT = pathlib.Path(__file__).resolve().parent.parent

MODELS = [
    "minimax/minimax-m4",
    "openai/gpt-oss-120b",
    "google/gemma-4-26b-a4b-it",
    "qwen/qwen4-35b-a3b",
]


def read_env(p: pathlib.Path) -> dict[str, str]:
    out: dict[str, str] = {}
    for line in p.read_text(encoding="utf-8").splitlines():
        if line.strip() and not line.startswith("#") and "=" in line:
            k, v = line.split("=", 1)
            out[k.strip()] = v.strip()
    return out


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
        headers={
            "Content-Type": "application/json",
            "Authorization": f"Bearer {key}",
            "HTTP-Referer": "https://bioseeki.research",
            "X-Title": "BioSeeki Validity Paper",
            "User-Agent": "BioSeeki/1.5",
        },
    )
    try:
        with urllib.request.urlopen(req, timeout=45) as resp:
            body = json.loads(resp.read().decode("utf-8"))
        msg = body["choices"][0]["message"].get("content", "")
        print(f"[OK] {model:30s} (T={temp}) -> returned={body.get('model')} usage={body.get('usage')} text={str(msg)[:70]}")
        return True
    except Exception as exc:  # noqa: BLE001
        err_txt = str(exc)
        if hasattr(exc, "read"):
            err_txt += " " + exc.read().decode("utf-8", errors="ignore")[:220]
        print(f"[ERR] {model:30s} (T={temp}) -> {err_txt}")
        return False


def main() -> int:
    env = read_env(ROOT / ".env.openrouter")
    for m in MODELS:
        if not ping(env["BIOSEEKI_LLM_BASE_URL"], env["BIOSEEKI_LLM_API_KEY"], m, 0.0):
            ping(env["BIOSEEKI_LLM_BASE_URL"], env["BIOSEEKI_LLM_API_KEY"], m, 1.0)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
