"""Review patch (A): reasoning blocks, Yandex project header, empty replies."""
import io
import json

import pytest

from patentgen import llm
from patentgen.llm import FakeProvider, HttpProvider, LLMClient, LLMError

SCHEMA = {"type": "object", "properties": {"n": {"type": "integer"}}, "required": ["n"]}


@pytest.mark.parametrize("raw", [
    '<think>let me think { "n": 2 }</think>\n{"n": 1}',
    '<think>\nreasoning\n</think>```json\n{"n": 1}\n```',
    'reasoning cut at the start...</think>{"n": 1}',
])
def test_reasoning_blocks_are_stripped(tmp_path, raw):
    c = LLMClient(FakeProvider([raw]), "m", tmp_path)
    assert c.complete_json("p", SCHEMA) == {"n": 1}


class _Resp(io.BytesIO):
    def __enter__(self): return self
    def __exit__(self, *a): return False


def _patch_urlopen(monkeypatch, body, seen):
    def fake(req, timeout=None):
        seen.append(req)
        return _Resp(json.dumps(body).encode())
    monkeypatch.setattr(llm.urllib.request, "urlopen", fake)


def test_extra_headers_and_user_agent_sent(monkeypatch):
    seen = []
    _patch_urlopen(monkeypatch, {"choices": [{"message": {"content": "hi"}}]}, seen)
    out = HttpProvider("https://x/v1", "KEY", extra_headers={"OpenAI-Project": "folder1"}).chat(
        [{"role": "user", "content": "p"}], "m", 0)
    assert out == "hi"
    assert seen[0].get_header("Openai-project") == "folder1"
    assert seen[0].get_header("User-agent").startswith("patentgen")


def test_empty_content_raises_without_key(monkeypatch):
    seen = []
    _patch_urlopen(monkeypatch, {"choices": [{"message": {"content": None}}]}, seen)
    with pytest.raises(LLMError) as e:
        HttpProvider("https://x/v1", "SECRET-KEY").chat([{"role": "user", "content": "p"}], "m", 0)
    assert "SECRET-KEY" not in str(e.value)


@pytest.mark.parametrize("var", ["LLM_PROJECT", "YANDEX_FOLDER_ID"])
def test_client_from_env_sends_project_header(monkeypatch, tmp_path, var):
    for k in ("LLM_PROJECT", "YANDEX_FOLDER_ID"):
        monkeypatch.delenv(k, raising=False)
    monkeypatch.setenv("LLM_BASE_URL", "https://x/v1")
    monkeypatch.setenv("LLM_API_KEY", "KEY")
    monkeypatch.setenv("LLM_MODEL", "m")
    monkeypatch.setenv(var, "b1gfolder")
    seen = []
    _patch_urlopen(monkeypatch, {"choices": [{"message": {"content": '{"n": 3}'}}]}, seen)
    c = llm.client_from_env(tmp_path)
    assert c.complete_json("p", SCHEMA) == {"n": 3}
    assert seen[0].get_header("Openai-project") == "b1gfolder"
