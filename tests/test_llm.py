"""Tests for patentgen.llm: cache, retry with error feedback, schema validation (fake provider only)."""
import hashlib
import json

import pytest
from pydantic import BaseModel

from patentgen import llm
from patentgen.llm import FakeProvider, LLMClient, LLMError

SCHEMA = {"type": "object", "properties": {"n": {"type": "integer"}}, "required": ["n"],
          "additionalProperties": False}


def client(tmp_path, responses):
    p = FakeProvider(responses)
    return LLMClient(p, model="m", cache_dir=tmp_path / "cache"), p


def test_valid_json_and_cache_hit(tmp_path):
    c, p = client(tmp_path, ['{"n": 1}'])
    assert c.complete_json("q", SCHEMA) == {"n": 1}
    assert c.complete_json("q", SCHEMA) == {"n": 1}  # second call served from disk
    assert len(p.calls) == 1
    c2 = LLMClient(FakeProvider([]), model="m", cache_dir=tmp_path / "cache")  # fresh client, same dir
    assert c2.complete_json("q", SCHEMA) == {"n": 1}


def test_cache_key_is_sha256_of_model_system_prompt_schema(tmp_path):
    c, _ = client(tmp_path, ['{"n": 1}'])
    c.complete_json("q", SCHEMA, system="s")
    payload = json.dumps(["m", "s", "q", SCHEMA], sort_keys=True, ensure_ascii=False)
    key = hashlib.sha256(payload.encode()).hexdigest()
    assert (tmp_path / "cache" / f"{key}.json").exists()


def test_different_prompt_or_model_misses_cache(tmp_path):
    c, p = client(tmp_path, ['{"n": 1}', '{"n": 2}'])
    assert c.complete_json("a", SCHEMA) == {"n": 1}
    assert c.complete_json("b", SCHEMA) == {"n": 2}
    assert len(p.calls) == 2


def test_retry_feeds_error_back_then_succeeds(tmp_path):
    c, p = client(tmp_path, ["not json", '{"n": "x"}', '```json\n{"n": 3}\n```'])
    assert c.complete_json("q", SCHEMA) == {"n": 3}
    assert len(p.calls) == 3
    last = p.calls[-1]
    assert last[-1]["role"] == "user" and "invalid" in last[-1]["content"].lower()
    assert any(m["role"] == "assistant" and m["content"] == '{"n": "x"}' for m in last)


def test_gives_up_after_three_retries_and_does_not_cache(tmp_path):
    c, p = client(tmp_path, ["bad"] * 10)
    with pytest.raises(LLMError):
        c.complete_json("q", SCHEMA)
    assert len(p.calls) == 4  # 1 attempt + 3 retries
    assert not list((tmp_path / "cache").glob("*.json"))


def test_pydantic_schema_returns_model(tmp_path):
    class Out(BaseModel):
        n: int

    c, _ = client(tmp_path, ['{"n": 5}'])
    out = c.complete_json("q", Out)
    assert isinstance(out, Out) and out.n == 5


def test_complete_text_cached(tmp_path):
    c, p = client(tmp_path, ["hello"])
    assert c.complete_text("q", system="s") == "hello"
    assert c.complete_text("q", system="s") == "hello"
    assert len(p.calls) == 1


def test_temperature_zero_passed_to_provider(tmp_path):
    c, p = client(tmp_path, ["x"])
    c.complete_text("q")
    assert p.temperatures == [0]


def _clear_llm_env(monkeypatch):
    for k in llm.LLM_ENV_KEYS:
        monkeypatch.delenv(k, raising=False)


def test_env_config_missing_raises(monkeypatch):
    _clear_llm_env(monkeypatch)
    with pytest.raises(LLMError, match="Missing LLM configuration"):
        llm.client_from_env()
    assert llm.env_configured() is False


def test_error_message_never_contains_api_key(monkeypatch, tmp_path):
    _clear_llm_env(monkeypatch)
    monkeypatch.setenv("LLM_BASE_URL", "http://127.0.0.1:1/v1")
    monkeypatch.setenv("LLM_API_KEY", "SECRET-KEY-123")
    monkeypatch.setenv("LLM_MODEL", "m")
    c = llm.client_from_env(cache_dir=tmp_path)
    with pytest.raises(LLMError) as e:
        c.complete_text("q")
    assert "SECRET-KEY-123" not in str(e.value)


def test_fallback_skips_dead_primary_then_pins(tmp_path):
    dead = FakeProvider(lambda _m: (_ for _ in ()).throw(llm.LLMError("down")))
    gpt = FakeProvider(["not json", '{"n": 1}'])
    yandex = FakeProvider(["should not be called"])
    fb = llm.FallbackProvider([
        llm._Hop("claude", dead, "claude-x"),
        llm._Hop("openai", gpt, "gpt-x"),
        llm._Hop("yandex", yandex, "ya-x"),
    ])
    c = LLMClient(fb, "claude-x>gpt-x>ya-x", tmp_path / "cache")
    assert c.complete_json("q", SCHEMA) == {"n": 1}
    assert fb.last_name == "openai"
    assert len(dead.calls) == 1
    assert len(gpt.calls) == 2  # invalid JSON then retry on the same hop
    assert yandex.calls == []
    assert c.complete_json("q", SCHEMA) == {"n": 1}  # cache keyed by chain label
    assert len(gpt.calls) == 2


def test_fallback_all_dead_raises(tmp_path):
    def boom(msg):
        def _fn(_m):
            raise llm.LLMError(msg)
        return FakeProvider(_fn)

    fb = llm.FallbackProvider([
        llm._Hop("claude", boom("timeout"), "c"),
        llm._Hop("openai", boom("HTTP error 503"), "o"),
    ])
    c = LLMClient(fb, "c>o", tmp_path)
    with pytest.raises(LLMError, match="All LLM providers failed") as e:
        c.complete_text("q")
    assert "timeout" in str(e.value) and "503" in str(e.value)


def test_client_from_env_chain_order_and_partial(monkeypatch, tmp_path):
    _clear_llm_env(monkeypatch)
    monkeypatch.setenv("ANTHROPIC_API_KEY", "ak")
    monkeypatch.setenv("OPENAI_API_KEY", "ok")
    monkeypatch.setenv("YANDEX_API_KEY", "yk")
    monkeypatch.setenv("YANDEX_FOLDER_ID", "folder")
    c = llm.client_from_env(tmp_path)
    assert isinstance(c.provider, llm.FallbackProvider)
    assert [h.name for h in c.provider.hops] == ["claude", "openai", "yandex"]
    assert c.model == (f"claude:{llm.DEFAULT_CLAUDE_MODEL}>openai:{llm.DEFAULT_OPENAI_MODEL}"
                       f">yandex:gpt://folder/{llm.DEFAULT_YANDEX_MODEL}")
    assert llm.env_configured() is True

    _clear_llm_env(monkeypatch)
    monkeypatch.setenv("OPENAI_API_KEY", "ok")
    c2 = llm.client_from_env(tmp_path)
    assert isinstance(c2.provider, llm.HttpProvider)  # one hop, no wrapper
    assert c2.model == llm.DEFAULT_OPENAI_MODEL


def test_legacy_llm_triple_overrides_chain(monkeypatch, tmp_path):
    _clear_llm_env(monkeypatch)
    monkeypatch.setenv("ANTHROPIC_API_KEY", "ak")
    monkeypatch.setenv("LLM_BASE_URL", "http://127.0.0.1:11434/v1")
    monkeypatch.setenv("LLM_API_KEY", "ollama")
    monkeypatch.setenv("LLM_MODEL", "qwen3:14b")
    c = llm.client_from_env(tmp_path)
    assert isinstance(c.provider, llm.HttpProvider)
    assert c.model == "qwen3:14b"


def test_yandex_model_uri_expanded_from_folder(monkeypatch, tmp_path):
    _clear_llm_env(monkeypatch)
    monkeypatch.setenv("YANDEX_API_KEY", "yk")
    monkeypatch.setenv("YANDEX_FOLDER_ID", "b1gx")
    c = llm.client_from_env(tmp_path)
    assert c.model == "gpt://b1gx/yandexgpt/latest"
    monkeypatch.setenv("YANDEX_MODEL", "yandexgpt-5.1")
    assert llm.client_from_env(tmp_path).model == "gpt://b1gx/yandexgpt-5.1"
    monkeypatch.setenv("YANDEX_MODEL", "gpt://other/aliceai-llm/latest")  # full URI is left alone
    assert llm.client_from_env(tmp_path).model == "gpt://other/aliceai-llm/latest"


def test_yandex_without_folder_is_skipped(monkeypatch, tmp_path):
    _clear_llm_env(monkeypatch)
    monkeypatch.setenv("YANDEX_API_KEY", "yk")
    assert llm.env_configured() is False
    monkeypatch.setenv("OPENAI_API_KEY", "ok")
    c = llm.client_from_env(tmp_path)
    assert c.model == llm.DEFAULT_OPENAI_MODEL


class _Clock:
    def __init__(self):
        self.t = 0.0

    def __call__(self):
        return self.t


def _hop(name, provider):
    return llm._Hop(name, provider, name + "-m")


def test_auth_error_parks_hop_forever(tmp_path):
    bad = FakeProvider(lambda _m: (_ for _ in ()).throw(llm.LLMError("LLM HTTP error 401", status=401)))
    ok = FakeProvider(lambda _m: "hi")
    clock = _Clock()
    fb = llm.FallbackProvider([_hop("claude", bad), _hop("openai", ok)], clock=clock)
    c = LLMClient(fb, "chain", tmp_path)
    assert c.complete_text("a") == "hi"
    clock.t += 10_000
    assert c.complete_text("b") == "hi"
    assert len(bad.calls) == 1  # never asked again
    assert c.usage == {"openai": 2}


def test_timeout_parks_hop_for_cooldown_then_retries(tmp_path):
    flaky = FakeProvider(lambda _m: (_ for _ in ()).throw(llm.LLMError("LLM request failed: TimeoutError")))
    ok = FakeProvider(lambda _m: "hi")
    clock = _Clock()
    fb = llm.FallbackProvider([_hop("claude", flaky), _hop("openai", ok)], clock=clock)
    c = LLMClient(fb, "chain", tmp_path)
    c.complete_text("a")
    c.complete_text("b")
    assert len(flaky.calls) == 1  # parked, no second timeout
    clock.t += llm.COOLDOWN_S + 1
    c.complete_text("c")
    assert len(flaky.calls) == 2  # cooldown over


def test_all_parked_temporarily_still_tries(tmp_path):
    seq = iter([llm.LLMError("blip"), "ok"])

    def fn(_m):
        v = next(seq)
        if isinstance(v, Exception):
            raise v
        return v

    fb = llm.FallbackProvider([_hop("claude", FakeProvider(fn))], clock=_Clock())
    c = LLMClient(fb, "chain", tmp_path)
    with pytest.raises(LLMError):
        c.complete_text("a")
    assert c.complete_text("b") == "ok"  # the only hop is parked but is tried anyway


def test_invalid_json_escalates_to_next_hop(tmp_path):
    bad = FakeProvider(lambda _m: "never json")
    good = FakeProvider(['{"n": 7}'])
    fb = llm.FallbackProvider([_hop("claude", bad), _hop("openai", good)])
    c = LLMClient(fb, "chain", tmp_path)
    assert c.complete_json("q", SCHEMA) == {"n": 7}
    assert len(bad.calls) == llm.MAX_RETRIES + 1
    assert [m["role"] for m in good.calls[0]] == ["user"]  # clean conversation, no foreign error feedback
    assert c.usage == {"openai": 1}


def test_invalid_everywhere_raises_after_all_hops(tmp_path):
    fb = llm.FallbackProvider([_hop("claude", FakeProvider(lambda _m: "x")),
                               _hop("openai", FakeProvider(lambda _m: "y"))])
    with pytest.raises(LLMError, match="No valid JSON"):
        LLMClient(fb, "chain", tmp_path).complete_json("q", SCHEMA)


def test_usage_counts_cache_hits(tmp_path):
    c, _ = client(tmp_path, ['{"n": 1}'])
    c.complete_json("q", SCHEMA)
    c.complete_json("q", SCHEMA)
    assert c.usage == {"single": 1, "cache": 1}


def test_http_error_carries_status(monkeypatch):
    def boom(req, timeout=None):
        raise llm.urllib.error.HTTPError(req.full_url, 401, "no", {}, None)

    monkeypatch.setattr(llm.urllib.request, "urlopen", boom)
    with pytest.raises(LLMError) as e:
        llm.HttpProvider("https://x/v1", "SECRET").chat([{"role": "user", "content": "q"}], "m", 0)
    assert e.value.status == 401 and "SECRET" not in str(e.value)
