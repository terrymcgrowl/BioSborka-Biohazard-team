# patentgen

Tool that turns heterogeneous chemistry/biology source files (SDF, tables, synthesis and assay
texts) into an editable DOCX draft of an international patent application (English).

Status: skeleton. Project rules: see the project's `CONTEXT.md`; public APIs: `docs/INTERFACES.md`.

```
pip install -e .[dev]
pytest
```

LLM access (only for text extraction and prose polishing, always through `patentgen.llm`):
`LLM_BASE_URL`, `LLM_API_KEY`, `LLM_MODEL` (OpenAI-compatible API). Responses are cached in `.cache/`.

Docker: `docker build -t patentgen . && docker run --rm patentgen` — see [DOCKER.md](DOCKER.md) (user guide in Russian).
