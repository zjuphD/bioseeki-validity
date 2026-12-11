#!/usr/bin/env python3
"""Smoke-test exact model IDs and temperature support for the 4 new Modelsell models."""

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


def main() -> int:
    cfg = read_env(ROOT / ".env.modelsell_6m")
    base = cfg["BIOSEEKI_LLM_BASE_URL"].rstrip("/")
    key = cfg["BIOSEEKI_LLM_API_KEY"]

    # Check exact model IDs from /v1/models for gemma/qwen/glm/gemini-4
    try:
        req = urllib.request.Request(f"{base}/models", headers={"Authorization": f"Bearer {key}", "User-Agent": "BioSeeki/1.5"})
        with urllib.request.urlopen(req, timeout=30) as resp:
            all_ids = [m["id"] for m in json.loads(resp.read().decode("utf-8")).get("data", [])]
        matched = sorted(m for m in all_ids if any(k in m.lower() for k in ("gemini-4", "glm-5.3", "qwen3.6-35b", "gemma")))
        print("Matched /v1/models IDs:", json.dumps(matched, indent=2))
    except Exception as exc:  # noqa: BLE001
        print("/v1/models check error:", exc)
        matched = []

    gemma_candidates = [m for m in matched if "gemma" in m.lower()] or ["Gemma 4-26B-A4B", "gemma-4-26b-a4b"]
    targets = ["gemini-4-neon", "glm-5.3-flash", "qwen3.6-35b-a3b", gemma_candidates[0]]

    for model in targets:
        for temp in (0.0, 1.0):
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
                f"{base}/chat/completions",
                data=payload,
                headers={"Content-Type": "application/json", "Authorization": f"Bearer {key}", "User-Agent": "BioSeeki/1.5"},
            )
            try:
                with urllib.request.urlopen(req, timeout=45) as resp:
                    body = json.loads(resp.read().decode("utf-8"))
                print(f"[OK] {model} (T={temp}) -> returned={body.get('model')} usage={body.get('usage')} text={body['choices'][0]['message']['content'][:80]}")
                break
            except Exception as exc:  # noqa: BLE001
                err_txt = str(exc)
                if hasattr(exc, "read"):
                    err_txt += " " + exc.read().decode("utf-8", errors="ignore")[:200]
                print(f"[ERR] {model} (T={temp}) -> {err_txt}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
