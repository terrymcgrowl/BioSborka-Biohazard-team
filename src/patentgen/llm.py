"""Single entry point for every LLM call: OpenAI-compatible API, JSON-schema validation,
retries with error feedback, disk cache. No module-level state; the API key is never logged.

Default live chain (when --llm / client_from_env is used): Claude → ChatGPT → Yandex GPT.
A complete LLM_BASE_URL + LLM_API_KEY + LLM_MODEL triple still selects a single endpoint (Ollama, etc.).
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import time
import urllib.error
import urllib.request
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable, Protocol, Sequence

import jsonschema
from pydantic import BaseModel, ValidationError

MAX_RETRIES = 3
Message = dict[str, str]

DEFAULT_CLAUDE_BASE = "https://api.anthropic.com/v1"
DEFAULT_CLAUDE_MODEL = "claude-sonnet-4-5"
DEFAULT_OPENAI_BASE = "https://api.openai.com/v1"
DEFAULT_OPENAI_MODEL = "gpt-4o"
DEFAULT_YANDEX_BASE = "https://llm.api.cloud.yandex.net/v1"
DEFAULT_YANDEX_MODEL = "yandexgpt/latest"  # expanded to gpt://<folder>/yandexgpt/latest (Yandex requires the URI)

DEFAULT_TIMEOUT_S = 60.0  # one HTTP request; override with PATENTGEN_LLM_TIMEOUT_S
COOLDOWN_S = 60.0  # a hop that timed out / returned 429 / 5xx is not retried for this long
PERMANENT_STATUSES = frozenset({401, 403, 404})  # bad key / no access / unknown model: do not retry at all

# Cleared in tests so a developer machine's keys cannot leak into client_from_env.
LLM_ENV_KEYS = (
    "LLM_BASE_URL", "LLM_API_KEY", "LLM_MODEL", "LLM_PROJECT",
    "ANTHROPIC_API_KEY", "ANTHROPIC_BASE_URL", "ANTHROPIC_MODEL",
    "CLAUDE_API_KEY", "CLAUDE_MODEL",
    "OPENAI_API_KEY", "OPENAI_BASE_URL", "OPENAI_MODEL",
    "YANDEX_API_KEY", "YANDEX_IAM_TOKEN", "YANDEX_FOLDER_ID",
    "YANDEX_BASE_URL", "YANDEX_MODEL",
    "PATENTGEN_LLM_TIMEOUT_S", "PATENTGEN_LLM_BUDGET_S", "PATENTGEN_LLM_MAX_TOKENS", "PATENTGEN_LLM_PROVIDERS",
)


def _env_float(name: str, default: float | None) -> float | None:
    raw = (os.environ.get(name) or "").strip()
    if not raw:
        return default
    try:
        v = float(raw)
    except ValueError:
        return default
    return v if v > 0 else None  # 0 or negative = no limit


class LLMError(RuntimeError):
    """Configuration, transport or validation failure (message never contains the API key).
    `status` is the HTTP status for transport errors from HttpProvider, otherwise None."""

    def __init__(self, message: str = "", status: int | None = None) -> None:
        super().__init__(message)
        self.status = status


class Provider(Protocol):
    def chat(self, messages: list[Message], model: str, temperature: float) -> str: ...


class HttpProvider:
    """OpenAI-compatible /chat/completions over HTTP (stdlib only)."""

    def __init__(self, base_url: str, api_key: str, timeout: float | None = None,
                 extra_headers: dict[str, str] | None = None, max_tokens: int | None = None) -> None:
        self._url = base_url.rstrip("/") + "/chat/completions"
        self._key = api_key
        self._timeout = timeout or _env_float("PATENTGEN_LLM_TIMEOUT_S", DEFAULT_TIMEOUT_S) or DEFAULT_TIMEOUT_S
        mt = max_tokens or _env_float("PATENTGEN_LLM_MAX_TOKENS", None)
        self._max_tokens = int(mt) if mt else None
        self._extra = dict(extra_headers or {})  # e.g. {"OpenAI-Project": <Yandex folder id>}

    def chat(self, messages: list[Message], model: str, temperature: float) -> str:
        payload: dict[str, Any] = {"model": model, "messages": messages, "temperature": temperature}
        if self._max_tokens:
            payload["max_tokens"] = self._max_tokens
        body = json.dumps(payload).encode()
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
            raise LLMError(f"LLM HTTP error {e.code}", status=e.code) from None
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


@dataclass(frozen=True)
class _Hop:
    name: str
    provider: Provider
    model: str


class FallbackProvider:
    """Try hops in order. A hop that raises LLMError (timeout, HTTP, empty body) is skipped.

    * Within one request (one prompt incl. its JSON retries) the hop that answered stays pinned, so a
      retry does not go back to a dead primary. begin_request() resets this for the next prompt.
    * Across requests a failed hop is parked: for COOLDOWN_S after a timeout / 429 / 5xx, forever
      (client lifetime) after 401 / 403 / 404, so a wrong key or model costs one call, not one per prompt.
      If every hop is parked, the temporarily parked ones are tried anyway.
    * escalate() lets the client move on when the pinned hop keeps returning invalid JSON.
    """

    def __init__(self, hops: Sequence[_Hop], clock: Callable[[], float] = time.monotonic) -> None:
        if not hops:
            raise LLMError("No LLM providers configured")
        self.hops = list(hops)
        self._clock = clock
        self._pin: _Hop | None = None
        self._dead: set[str] = set()  # failed in the current request
        self._down_until: dict[str, float] = {}  # across requests; inf = permanent
        self.last_name: str | None = None
        self.last_model: str | None = None
        self.deadline: float | None = None  # set by LLMClient: no new hop is started after it

    def begin_request(self) -> None:
        self._pin = None
        self._dead.clear()
        self.last_name = None
        self.last_model = None

    def _permanent(self, h: _Hop) -> bool:
        return self._down_until.get(h.name) == float("inf")

    def _parked(self, h: _Hop) -> bool:
        return self._down_until.get(h.name, 0.0) > self._clock()

    def _candidates(self) -> list[_Hop]:
        alive = [h for h in self.hops if h.name not in self._dead and not self._permanent(h)]
        ready = [h for h in alive if not self._parked(h)]
        to_try = ready or alive  # everything parked temporarily: try anyway rather than fail instantly
        if self._pin is not None and self._pin in to_try:
            to_try = [self._pin] + [h for h in to_try if h is not self._pin]
        return to_try

    def _mark_failed(self, hop: _Hop, err: LLMError) -> None:
        self._dead.add(hop.name)
        if self._pin is hop:
            self._pin = None
        permanent = err.status in PERMANENT_STATUSES
        self._down_until[hop.name] = float("inf") if permanent else self._clock() + COOLDOWN_S

    def chat(self, messages: list[Message], model: str, temperature: float) -> str:
        errors: list[str] = []
        for hop in self._candidates():
            if self.deadline is not None and self._clock() >= self.deadline:
                errors.append("time budget exhausted")
                break
            try:
                out = hop.provider.chat(messages, hop.model, temperature)
            except LLMError as e:
                self._mark_failed(hop, e)
                errors.append(f"{hop.name}: {e}")
                continue
            self._pin = hop
            self.last_name = hop.name
            self.last_model = hop.model
            return out
        detail = "; ".join(errors) if errors else "no hops left"
        raise LLMError(f"All LLM providers failed: {detail}")

    def escalate(self) -> bool:
        """The pinned hop answers but cannot produce valid output: drop it for this request.
        Returns True when another hop is still available."""
        if self._pin is not None:
            self._dead.add(self._pin.name)
            self._pin = None
        return any(h.name not in self._dead and not self._permanent(h) for h in self.hops)


def _strip_fences(text: str) -> str:
    """Drop reasoning blocks (<think>...</think>, as emitted by Qwen3 / gpt-oss) and ```json fences."""
    text = re.sub(r"<think>.*?</think>", "", text, flags=re.S)
    if "</think>" in text:  # opening tag was cut off by the server
        text = text.rsplit("</think>", 1)[1]
    m = re.fullmatch(r"\s*```(?:json)?\s*(.*?)\s*```\s*", text, re.S)
    return m.group(1) if m else text.strip()


def _chain_label(hops: Sequence[_Hop]) -> str:
    return ">".join(f"{h.name}:{h.model}" for h in hops)


class BudgetExhausted(LLMError):
    """The run's LLM time budget is spent: callers fall back to the deterministic path."""


class LLMClient:
    """`budget_s` caps the wall-clock time this client spends waiting for providers over its whole life (one run):
    the clock starts at the first real request; once it is spent every further uncached call raises
    BudgetExhausted at once, so a big input (many synthesis blocks) degrades to "no LLM" instead of hanging.
    `on_call(n, elapsed_s)` is called before every real request (progress for the UI)."""

    def __init__(self, provider: Provider, model: str, cache_dir: str | Path = ".cache",
                 budget_s: float | None = None, on_call: Callable[[int, float], None] | None = None,
                 clock: Callable[[], float] = time.monotonic) -> None:
        self.provider, self.model, self.cache_dir = provider, model, Path(cache_dir)
        self.usage: dict[str, int] = {}  # hop name (or "single") -> answered calls; "cache" -> disk hits
        self.budget_s, self.on_call, self._clock = budget_s, on_call, clock
        self._t0: float | None = None
        self.requests = 0  # real (uncached) provider calls, including JSON retries
        self.budget_exhausted = False

    def elapsed(self) -> float:
        return 0.0 if self._t0 is None else self._clock() - self._t0

    def _chat(self, msgs: list[Message]) -> str:
        if self._t0 is None:
            self._t0 = self._clock()
        if self.budget_s is not None:
            if self.elapsed() >= self.budget_s:
                self.budget_exhausted = True
                raise BudgetExhausted(f"LLM time budget of {self.budget_s:g} s exhausted")
            if hasattr(self.provider, "deadline"):
                self.provider.deadline = self._t0 + self.budget_s
        self.requests += 1
        if self.on_call is not None:
            try:
                self.on_call(self.requests, self.elapsed())
            except Exception:  # a progress callback must never break a run
                pass
        return self.provider.chat(msgs, self.model, 0)

    def _count(self, name: str | None) -> None:
        k = name or "single"
        self.usage[k] = self.usage.get(k, 0) + 1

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

    def _begin(self) -> None:
        begin = getattr(self.provider, "begin_request", None)
        if callable(begin):
            begin()

    def complete_text(self, prompt: str, system: str | None = None) -> str:
        key = self._key(system, prompt, None)
        cached = self._read(key)
        if cached is not None:
            self._count("cache")
            return cached
        self._begin()
        out = self._chat(self._messages(prompt, system))
        self._count(getattr(self.provider, "last_name", None))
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
                result = self._validate(cached, schema, schema_repr)
                self._count("cache")
                return result
            except LLMError:
                pass  # stale/corrupt cache entry: fall through and ask again
        base = self._messages(prompt, system)
        err = ""
        self._begin()
        escalate = getattr(self.provider, "escalate", None)
        while True:
            msgs = base
            for _ in range(MAX_RETRIES + 1):
                raw = self._chat(msgs)
                try:
                    result = self._validate(raw, schema, schema_repr)
                except LLMError as e:
                    err = str(e)
                    msgs = msgs + [{"role": "assistant", "content": raw}, {"role": "user", "content":
                        f"Your reply was invalid: {err}\nReturn only valid JSON matching the schema."}]
                    continue
                self._count(getattr(self.provider, "last_name", None))
                self._write(key, raw)
                return result
            if callable(escalate) and escalate():  # next provider gets a clean conversation
                continue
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


def _legacy_hop() -> _Hop | None:
    base, key, model = (os.environ.get("LLM_BASE_URL"), os.environ.get("LLM_API_KEY"),
                        os.environ.get("LLM_MODEL"))
    if not (base and key and model):
        return None
    project = os.environ.get("LLM_PROJECT") or os.environ.get("YANDEX_FOLDER_ID")
    headers = {"OpenAI-Project": project} if project else None
    return _Hop("custom", HttpProvider(base, key, extra_headers=headers), model)


def _hops_from_env() -> list[_Hop]:
    legacy = _legacy_hop()
    if legacy is not None:
        return [legacy]
    hops: list[_Hop] = []
    anth = os.environ.get("ANTHROPIC_API_KEY") or os.environ.get("CLAUDE_API_KEY")
    if anth:
        hops.append(_Hop(
            "claude",
            HttpProvider(
                os.environ.get("ANTHROPIC_BASE_URL") or DEFAULT_CLAUDE_BASE,
                anth,
                extra_headers={"anthropic-version": "2023-06-01"},
            ),
            os.environ.get("CLAUDE_MODEL") or os.environ.get("ANTHROPIC_MODEL") or DEFAULT_CLAUDE_MODEL,
        ))
    oai = os.environ.get("OPENAI_API_KEY")
    if oai:
        hops.append(_Hop(
            "openai",
            HttpProvider(os.environ.get("OPENAI_BASE_URL") or DEFAULT_OPENAI_BASE, oai),
            os.environ.get("OPENAI_MODEL") or DEFAULT_OPENAI_MODEL,
        ))
    yk = os.environ.get("YANDEX_API_KEY") or os.environ.get("YANDEX_IAM_TOKEN")
    if yk:
        folder = os.environ.get("YANDEX_FOLDER_ID") or os.environ.get("LLM_PROJECT")
        model = os.environ.get("YANDEX_MODEL") or DEFAULT_YANDEX_MODEL
        if not model.startswith("gpt://") and folder:
            model = f"gpt://{folder}/{model}"
        if model.startswith("gpt://"):  # without a folder id the Yandex endpoint cannot work: skip the hop
            headers = {"OpenAI-Project": folder} if folder else None
            hops.append(_Hop(
                "yandex",
                HttpProvider(os.environ.get("YANDEX_BASE_URL") or DEFAULT_YANDEX_BASE, yk, extra_headers=headers),
                model,
            ))
    want = [w.strip().lower() for w in (os.environ.get("PATENTGEN_LLM_PROVIDERS") or "").split(",") if w.strip()]
    if want:  # e.g. PATENTGEN_LLM_PROVIDERS=yandex: only these hops, in this order (keys of the others are ignored)
        unknown = [w for w in want if w not in ("claude", "openai", "yandex")]
        if unknown:
            raise LLMError(f"PATENTGEN_LLM_PROVIDERS: unknown provider(s) {unknown}; use claude, openai, yandex")
        by_name = {h.name: h for h in hops}
        missing = [w for w in want if w not in by_name]
        if missing:
            raise LLMError(f"PATENTGEN_LLM_PROVIDERS asks for {missing} but no key is set for it "
                           "(Yandex also needs YANDEX_FOLDER_ID)")
        hops = [by_name[w] for w in dict.fromkeys(want)]
    if not hops:
        raise LLMError(
            "Missing LLM configuration: set ANTHROPIC_API_KEY (then OPENAI_API_KEY, then YANDEX_API_KEY "
            "as fallbacks), or LLM_BASE_URL, LLM_API_KEY and LLM_MODEL for a single OpenAI-compatible endpoint")
    return hops


def env_configured() -> bool:
    """True when client_from_env() would succeed (chain keys or a full LLM_* triple)."""
    try:
        _hops_from_env()
    except LLMError:
        return False
    return True


def client_from_env(cache_dir: str | Path = ".cache", budget_s: float | None = None,
                    on_call: Callable[[int, float], None] | None = None) -> LLMClient:
    """Build a client: Claude → ChatGPT → Yandex, skipping hops without keys.
    A complete LLM_BASE_URL / LLM_API_KEY / LLM_MODEL triple overrides the chain (one endpoint).
    Optional LLM_PROJECT or YANDEX_FOLDER_ID is sent as OpenAI-Project on Yandex / legacy hops.
    PATENTGEN_LLM_BUDGET_S overrides `budget_s` (0 = no limit); PATENTGEN_LLM_TIMEOUT_S sets the per-request timeout.
    """
    hops = _hops_from_env()
    provider: Provider = hops[0].provider if len(hops) == 1 else FallbackProvider(hops)
    model = hops[0].model if len(hops) == 1 else _chain_label(hops)
    budget = _env_float("PATENTGEN_LLM_BUDGET_S", budget_s)
    return LLMClient(provider, model, cache_dir, budget_s=budget, on_call=on_call)


def complete_json(prompt: str, schema: dict[str, Any] | type[BaseModel], system: str | None = None,
                  client: LLMClient | None = None) -> Any:
    return (client or client_from_env()).complete_json(prompt, schema, system)


def complete_text(prompt: str, system: str | None = None, client: LLMClient | None = None) -> str:
    return (client or client_from_env()).complete_text(prompt, system)
