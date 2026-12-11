#!/usr/bin/env python3
"""Smoke-test gpt-6.1-terra on Official OpenAI API (.env.openai)."""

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


def ping(base: str, key: str, model: str, temp: float) -> bool:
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
        print(f"[OK] {model} (T={temp}) -> returned={body.get('model')} usage={body.get('usage')} text={body['choices'][0]['message']['content'][:60]}")
        return True
    except Exception as exc:  # noqa: BLE001
        err_txt = str(exc)
        if hasattr(exc, "read"):
            err_txt += " " + exc.read().decode("utf-8", errors="ignore")[:180]
        print(f"[ERR] {model} (T={temp}) -> {err_txt}")
        return False


def main() -> int:
    oai = read_env(ROOT / ".env.openai")
    for t in (0.0, 1.0):
        if ping(oai["BIOSEEKI_LLM_BASE_URL"], oai["BIOSEEKI_LLM_API_KEY"], "gpt-6.1-terra", t):
            break
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
