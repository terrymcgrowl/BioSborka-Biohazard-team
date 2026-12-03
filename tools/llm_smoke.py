"""Live check of the LLM chain with your real keys. Costs a few cents; nothing is written except a temp cache.

    set -a; source .env; set +a      # or export the keys by hand
    python tools/llm_smoke.py        # exit code 0 = every configured provider works and fallback works

Per configured hop: plain JSON answer, Russian text in/out, latency. Then the fallback itself: a first hop with a
deliberately broken key must be skipped and parked, and the next real hop must answer. Keys are never printed.
"""
from __future__ import annotations

import os
import sys
import tempfile
import time

from patentgen import llm

SCHEMA = {"type": "object", "properties": {"answer": {"type": "integer"}}, "required": ["answer"],
          "additionalProperties": False}
RU_SCHEMA = {"type": "object", "properties": {"title": {"type": "string"}}, "required": ["title"],
             "additionalProperties": False}


def _single(hop: llm._Hop, cache: str) -> llm.LLMClient:
    return llm.LLMClient(hop.provider, hop.model, cache)


def _check_hop(hop: llm._Hop, cache: str) -> bool:
    c = _single(hop, cache)
    t0 = time.time()
    try:
        r = c.complete_json('Return JSON {"answer": 17+25} and nothing else.', SCHEMA)
        ok_json = r["answer"] == 42
        ru = c.complete_json('Верни JSON {"title": "..."} с одним русским словом "ингибитор" в поле title.', RU_SCHEMA)
        ok_ru = "ингибитор" in ru["title"].lower()
    except llm.LLMError as e:
        print(f"  FAIL  {hop.name:7} {hop.model}: {e}")
        return False
    print(f"  {'OK  ' if ok_json and ok_ru else 'FAIL'}  {hop.name:7} {hop.model}: json={ok_json} ru={ok_ru} "
          f"{time.time() - t0:.1f}s")
    return ok_json and ok_ru


def _check_fallback(hops: list[llm._Hop], cache: str) -> bool:
    broken = llm._Hop("broken", llm.HttpProvider("https://api.openai.com/v1", "sk-invalid-key"), "gpt-4o")
    fb = llm.FallbackProvider([broken, *hops])
    c = llm.LLMClient(fb, "smoke", cache)
    try:
        r1 = c.complete_json('Return JSON {"answer": 6*7}.', SCHEMA)
        r2 = c.complete_json('Return JSON {"answer": 50-8}.', SCHEMA)
    except llm.LLMError as e:
        print(f"  FAIL  fallback: {e}")
        return False
    ok = r1["answer"] == 42 and r2["answer"] == 42 and fb.last_name == hops[0].name and "broken" not in c.usage
    print(f"  {'OK  ' if ok else 'FAIL'}  fallback: broken key skipped, answered by {fb.last_name}; usage={c.usage}")
    return ok


def main() -> int:
    if os.environ.get("LLM_BASE_URL") and os.environ.get("LLM_API_KEY") and os.environ.get("LLM_MODEL"):
        print("NOTE: LLM_BASE_URL/LLM_API_KEY/LLM_MODEL are set -> single custom endpoint, chain disabled.")
    try:
        hops = llm._hops_from_env()
    except llm.LLMError as e:
        print(f"No provider configured: {e}")
        return 2
    print("Configured chain:", " > ".join(f"{h.name}({h.model})" for h in hops))
    with tempfile.TemporaryDirectory() as cache:
        per_hop = {h.name: _check_hop(h, cache) for h in hops}
        results = list(per_hop.values())
        working = [h for h in hops if per_hop[h.name]]
        print("Fallback:")
        if working:
            results.append(_check_fallback(working, cache))
        else:
            print("  SKIP  no working provider to fall back to")
            results.append(False)
    print("ALL OK" if all(results) else "SOME CHECKS FAILED")
    return 0 if all(results) else 1


if __name__ == "__main__":
    sys.exit(main())
