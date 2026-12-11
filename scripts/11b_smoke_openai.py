#!/usr/bin/env python3
"""Test chat/completions + json_object + temperature=0 compatibility on official OpenAI snapshots."""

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


def test_model(base_url: str, api_key: str, model: str, temp: float = 0.0) -> None:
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
        f"{base_url.rstrip('/')}/chat/completions",
        data=payload,
        headers={"Content-Type": "application/json", "Authorization": f"Bearer {api_key}"},
    )
    try:
        with urllib.request.urlopen(req, timeout=30) as resp:
            body = json.loads(resp.read().decode("utf-8"))
        print(f"[OK] {model} (T={temp}) -> returned={body.get('model')} usage={body.get('usage')} text={body['choices'][0]['message']['content']}")
    except urllib.error.HTTPError as exc:
        err_body = exc.read().decode("utf-8", errors="ignore")[:300]
        print(f"[ERR] {model} (T={temp}) -> HTTP {exc.code}: {err_body}")


def main() -> int:
    oai = read_env_file(ROOT / ".env.openai")
    for m, t in (("gpt-6.2-sol", 1.0), ("gpt-6.2-astra", 1.0), ("gpt-6-luna", 1.0)):
        test_model(oai["BIOSEEKI_LLM_BASE_URL"], oai["BIOSEEKI_LLM_API_KEY"], m, t)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
