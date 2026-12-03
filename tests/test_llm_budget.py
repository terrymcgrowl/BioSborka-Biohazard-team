"""LLM time budget: a big input (set01: ~35-50 synthesis/protocol/name prompts) must not hang the web UI."""
from pathlib import Path

import pytest

from patentgen import llm

SCHEMA = {"type": "object", "properties": {"a": {"type": "integer"}}, "required": ["a"]}


class Clock:
    def __init__(self) -> None:
        self.t = 0.0

    def __call__(self) -> float:
        return self.t


class SlowProvider:
    """Every call 'takes' `cost` seconds of the fake clock."""

    def __init__(self, clock: Clock, cost: float, reply: str = '{"a": 1}') -> None:
        self.clock, self.cost, self.reply, self.calls = clock, cost, reply, 0

    def chat(self, messages, model, temperature):
        self.calls += 1
        self.clock.t += self.cost
        return self.reply


def test_budget_stops_new_requests(tmp_path):
    clock = Clock()
    prov = SlowProvider(clock, cost=30)
    seen = []
    c = llm.LLMClient(prov, "m", tmp_path, budget_s=100, on_call=lambda n, e: seen.append(n), clock=clock)
    for i in range(4):  # 0, 30, 60, 90 s: all start inside the budget
        assert c.complete_json(f"p{i}", SCHEMA) == {"a": 1}
    with pytest.raises(llm.BudgetExhausted):
        c.complete_json("p4", SCHEMA)  # 120 s >= 100 s: refused at once, no provider call
    assert prov.calls == 4 and c.budget_exhausted and seen == [1, 2, 3, 4]
    assert c.complete_json("p0", SCHEMA) == {"a": 1}  # cached answers still work after the budget


def test_budget_caps_json_retries(tmp_path):
    clock = Clock()
    prov = SlowProvider(clock, cost=50, reply="not json")
    c = llm.LLMClient(prov, "m", tmp_path, budget_s=120, clock=clock)
    with pytest.raises(llm.BudgetExhausted):
        c.complete_json("p", SCHEMA)
    assert prov.calls == 3  # 0, 50, 100 s; the 4th retry at 150 s is not sent


def test_no_budget_by_default(tmp_path, monkeypatch):
    monkeypatch.delenv("PATENTGEN_LLM_BUDGET_S", raising=False)
    clock = Clock()
    prov = SlowProvider(clock, cost=1000)
    c = llm.LLMClient(prov, "m", tmp_path, clock=clock)
    for i in range(3):
        c.complete_json(f"p{i}", SCHEMA)
    assert prov.calls == 3 and not c.budget_exhausted


def test_fallback_does_not_start_hop_after_deadline():
    clock = Clock()

    class Dead:
        def chat(self, *a):
            clock.t += 60
            raise llm.LLMError("timeout")

    second = SlowProvider(clock, cost=1)
    fp = llm.FallbackProvider([llm._Hop("a", Dead(), "x"), llm._Hop("b", second, "y")], clock=clock)
    fp.deadline = 30
    with pytest.raises(llm.LLMError, match="budget"):
        fp.chat([{"role": "user", "content": "hi"}], "m", 0)
    assert second.calls == 0


def test_env_budget(monkeypatch, tmp_path):
    monkeypatch.setenv("ANTHROPIC_API_KEY", "k")
    monkeypatch.setenv("PATENTGEN_LLM_BUDGET_S", "15")
    assert llm.client_from_env(tmp_path, budget_s=240).budget_s == 15
    monkeypatch.setenv("PATENTGEN_LLM_BUDGET_S", "0")
    assert llm.client_from_env(tmp_path, budget_s=240).budget_s is None
    monkeypatch.delenv("PATENTGEN_LLM_BUDGET_S")
    assert llm.client_from_env(tmp_path, budget_s=240).budget_s == 240


def test_set01_with_slow_llm_finishes(tmp_path):
    """set01/messy: ~50 prompts. With a 20 s/call LLM the run used to take ~17 min with a frozen UI label;
    with a 120 s budget it stops asking after ~6 calls and still produces the draft."""
    from patentgen.pipeline import run

    inp = Path(__file__).resolve().parents[1] / "data" / "set01_wo2023083285" / "messy" / "inputs"
    clock = Clock()
    prov = SlowProvider(clock, cost=20, reply='{"compound_ref": null, "yield_pct": null, "analytics": {}}')
    c = llm.LLMClient(prov, "m", tmp_path / "cache", budget_s=120, clock=clock)
    res = run(inp, tmp_path / "out", llm=c, novelty=False, log=lambda *_: None)
    assert prov.calls <= 7
    assert res.report["llm_budget_exhausted"] is True
    assert any(i.code == "LLM_BUDGET_EXHAUSTED" for i in res.issues)
    assert res.outputs["docx"].exists()


def test_providers_filter(monkeypatch, tmp_path):
    for k in llm.LLM_ENV_KEYS:
        monkeypatch.delenv(k, raising=False)
    monkeypatch.setenv("ANTHROPIC_API_KEY", "a")
    monkeypatch.setenv("OPENAI_API_KEY", "o")
    monkeypatch.setenv("YANDEX_API_KEY", "y")
    monkeypatch.setenv("YANDEX_FOLDER_ID", "f")
    assert [h.name for h in llm._hops_from_env()] == ["claude", "openai", "yandex"]
    monkeypatch.setenv("PATENTGEN_LLM_PROVIDERS", "yandex")
    c = llm.client_from_env(tmp_path)
    assert c.model == "gpt://f/yandexgpt/latest"  # a single hop: no fallback to the paid ones
    monkeypatch.setenv("PATENTGEN_LLM_PROVIDERS", "yandex,claude")
    assert [h.name for h in llm._hops_from_env()] == ["yandex", "claude"]
    monkeypatch.delenv("YANDEX_API_KEY")
    monkeypatch.setenv("PATENTGEN_LLM_PROVIDERS", "yandex")
    with pytest.raises(llm.LLMError, match="no key"):
        llm._hops_from_env()
