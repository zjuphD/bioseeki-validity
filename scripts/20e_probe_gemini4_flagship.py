#!/usr/bin/env python3
"""Test Google Gemini-4 flagship models across OpenRouter, Modelsell Google AI Studio (.env.gemini4), and Modelsell Smart (.env.modelsell_6m)."""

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


def ping(label: str, base: str, key: str, model: str, temp: float = 0.0) -> bool:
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
            "User-Agent": "BioSeeki/1.5",
        },
    )
    try:
        with urllib.request.urlopen(req, timeout=35) as resp:
            body = json.loads(resp.read().decode("utf-8"))
        msg = body["choices"][0]["message"].get("content", "")
        print(f"[OK]  {label:14s} {model:28s} -> returned={body.get('model')} text={str(msg)[:45]}")
        return True
    except Exception as exc:  # noqa: BLE001
        err_txt = str(exc)
        if hasattr(exc, "read"):
            err_txt += " " + exc.read().decode("utf-8", errors="ignore")[:150]
        print(f"[ERR] {label:14s} {model:28s} -> {err_txt}")
        return False


def main() -> int:
    # 1. OpenRouter
    or_env = read_env(ROOT / ".env.openrouter")
    for m in ("google/gemini-4-argon", "google/gemini-4-carbon", "~google/gemini-neon-latest"):
        ping("openrouter", or_env["BIOSEEKI_LLM_BASE_URL"], or_env["BIOSEEKI_LLM_API_KEY"], m)

    # 2. Modelsell Google AI Studio (.env.gemini4)
    g4_env = read_env(ROOT / ".env.gemini4")
    for m in ("gemini-4-neon", "gemini-4-argon", "gemini-4-carbon"):
        ping("ms_aistudio", g4_env["BIOSEEKI_LLM_BASE_URL"], g4_env["BIOSEEKI_LLM_API_KEY"], m)

    # 3. Modelsell Price first (.env.modelsell_6m)
    m6_env = read_env(ROOT / ".env.modelsell_6m")
    for m in ("gemini-4-neon", "gemini-4-argon", "gemini-4-carbon"):
        ping("ms_smart", m6_env["BIOSEEKI_LLM_BASE_URL"], m6_env["BIOSEEKI_LLM_API_KEY"], m)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
