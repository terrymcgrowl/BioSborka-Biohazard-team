"""Single entry point for every LLM call: OpenAI-compatible API, JSON-schema validation,
retries with error feedback, disk cache. No module-level state; the API key is never logged."""
from __future__ import annotations

import hashlib
import json
import os
import re
import urllib.error
import urllib.request
from pathlib import Path
from typing import Any, Callable, Protocol

import jsonschema
from pydantic import BaseModel, ValidationError

MAX_RETRIES = 3
Message = dict[str, str]


class LLMError(RuntimeError):
    """Configuration, transport or validation failure (message never contains the API key)."""


class Provider(Protocol):
    def chat(self, messages: list[Message], model: str, temperature: float) -> str: ...


class HttpProvider:
    """OpenAI-compatible /chat/completions over HTTP (stdlib only)."""

    def __init__(self, base_url: str, api_key: str, timeout: float = 120.0,
                 extra_headers: dict[str, str] | None = None) -> None:
        self._url = base_url.rstrip("/") + "/chat/completions"
        self._key = api_key
        self._timeout = timeout
        self._extra = dict(extra_headers or {})  # e.g. {"OpenAI-Project": <Yandex folder id>}

    def chat(self, messages: list[Message], model: str, temperature: float) -> str:
        body = json.dumps({"model": model, "messages": messages, "temperature": temperature}).encode()
        req = urllib.request.Request(self._url, data=body, method="POST", headers={
            "Content-Type": "application/json", "Authorization": f"Bearer {self._key}",
            "User-Agent": "patentgen/0.1", **self._extra})
        try:
            with urllib.request.urlopen(req, timeout=self._timeout) as r:
                content = json.loads(r.read())["choices"][0]["message"]["content"]
            if not isinstance(content, str) or not content.strip():
                raise LLMError("LLM returned an empty reply")
            return content
        except urllib.error.HTTPError as e:
            raise LLMError(f"LLM HTTP error {e.code}") from None
        except (urllib.error.URLError, OSError, KeyError, IndexError, ValueError) as e:
            raise LLMError(f"LLM request failed: {type(e).__name__}") from None


class FakeProvider:
    """Test provider: returns scripted responses in order (or calls `responder(messages)`)."""

    def __init__(self, responses: list[str] | Callable[[list[Message]], str]) -> None:
        self._responses = responses
        self.calls: list[list[Message]] = []
        self.temperatures: list[float] = []

    def chat(self, messages: list[Message], model: str, temperature: float) -> str:
        self.calls.append([dict(m) for m in messages])
        self.temperatures.append(temperature)
        if callable(self._responses):
            return self._responses(messages)
        if len(self.calls) > len(self._responses):
            raise LLMError("FakeProvider: no scripted response left")
        return self._responses[len(self.calls) - 1]


def _strip_fences(text: str) -> str:
    """Drop reasoning blocks (<think>...</think>, as emitted by Qwen3 / gpt-oss) and ```json fences."""
    text = re.sub(r"<think>.*?</think>", "", text, flags=re.S)
    if "</think>" in text:  # opening tag was cut off by the server
        text = text.rsplit("</think>", 1)[1]
    m = re.fullmatch(r"\s*```(?:json)?\s*(.*?)\s*```\s*", text, re.S)
    return m.group(1) if m else text.strip()


class LLMClient:
    def __init__(self, provider: Provider, model: str, cache_dir: str | Path = ".cache") -> None:
        self.provider, self.model, self.cache_dir = provider, model, Path(cache_dir)

    def _key(self, system: str | None, prompt: str, schema: Any) -> str:
        payload = json.dumps([self.model, system, prompt, schema], sort_keys=True, ensure_ascii=False)
        return hashlib.sha256(payload.encode()).hexdigest()

    def _read(self, key: str) -> str | None:
        f = self.cache_dir / f"{key}.json"
        return json.loads(f.read_text("utf-8"))["response"] if f.exists() else None

    def _write(self, key: str, response: str) -> None:
        self.cache_dir.mkdir(parents=True, exist_ok=True)
        (self.cache_dir / f"{key}.json").write_text(
            json.dumps({"model": self.model, "response": response}, ensure_ascii=False), "utf-8")

    def _messages(self, prompt: str, system: str | None) -> list[Message]:
        msgs = [{"role": "system", "content": system}] if system else []
        return msgs + [{"role": "user", "content": prompt}]

    def complete_text(self, prompt: str, system: str | None = None) -> str:
        key = self._key(system, prompt, None)
        cached = self._read(key)
        if cached is not None:
            return cached
        out = self.provider.chat(self._messages(prompt, system), self.model, 0)
        self._write(key, out)
        return out

    def complete_json(self, prompt: str, schema: dict[str, Any] | type[BaseModel],
                      system: str | None = None) -> Any:
        """Return parsed JSON (dict) for a JSON-schema dict, or a model instance for a pydantic class."""
        schema_repr = schema.model_json_schema() if isinstance(schema, type) else schema
        key = self._key(system, prompt, schema_repr)
        cached = self._read(key)
        if cached is not None:
            try:
                return self._validate(cached, schema, schema_repr)
            except LLMError:
                pass  # stale/corrupt cache entry: fall through and ask again
        msgs = self._messages(prompt, system)
        err = ""
        for _ in range(MAX_RETRIES + 1):
            raw = self.provider.chat(msgs, self.model, 0)
            try:
                result = self._validate(raw, schema, schema_repr)
            except LLMError as e:
                err = str(e)
                msgs = msgs + [{"role": "assistant", "content": raw}, {"role": "user", "content":
                    f"Your reply was invalid: {err}\nReturn only valid JSON matching the schema."}]
                continue
            self._write(key, raw)
            return result
        raise LLMError(f"No valid JSON after {MAX_RETRIES} retries: {err}")

    @staticmethod
    def _validate(raw: str, schema: Any, schema_repr: dict[str, Any]) -> Any:
        try:
            data = json.loads(_strip_fences(raw))
        except json.JSONDecodeError as e:
            raise LLMError(f"not valid JSON ({e.msg} at pos {e.pos})") from None
        if isinstance(schema, type):
            try:
                return schema.model_validate(data)
            except ValidationError as e:
                raise LLMError(f"schema violation: {str(e)[:500]}") from None
        try:
            jsonschema.validate(data, schema_repr)
        except jsonschema.ValidationError as e:
            raise LLMError(f"schema violation: {e.message[:500]}") from None
        return data


def client_from_env(cache_dir: str | Path = ".cache") -> LLMClient:
    """Build a client from LLM_BASE_URL, LLM_API_KEY, LLM_MODEL.
    Optional LLM_PROJECT (or YANDEX_FOLDER_ID) is sent as the OpenAI-Project header (Yandex AI Studio folder)."""
    env = {k: os.environ.get(k) for k in ("LLM_BASE_URL", "LLM_API_KEY", "LLM_MODEL")}
    missing = [k for k, v in env.items() if not v]
    if missing:
        raise LLMError("Missing environment variables: " + ", ".join(missing))
    project = os.environ.get("LLM_PROJECT") or os.environ.get("YANDEX_FOLDER_ID")
    headers = {"OpenAI-Project": project} if project else None
    return LLMClient(HttpProvider(env["LLM_BASE_URL"], env["LLM_API_KEY"], extra_headers=headers),
                     env["LLM_MODEL"], cache_dir)


def complete_json(prompt: str, schema: dict[str, Any] | type[BaseModel], system: str | None = None,
                  client: LLMClient | None = None) -> Any:
    return (client or client_from_env()).complete_json(prompt, schema, system)


def complete_text(prompt: str, system: str | None = None, client: LLMClient | None = None) -> str:
    return (client or client_from_env()).complete_text(prompt, system)
