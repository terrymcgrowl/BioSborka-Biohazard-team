# patentgen

Tool that turns heterogeneous chemistry/biology source files (SDF, tables, synthesis and assay
texts) into an editable DOCX draft of an international patent application (English).

Status (2026-12-01): ingest (A2), compound registry and numbering (A3), activity binning (A4), Markush
core and three variants (B1-B2), patent sections and claims (B3), DOCX export (B4), SAR claim ladder (K4,
`patentgen.scope.sar`) and Examiner Objections report (K5, `patentgen.validate.redteam`) are done.
In progress: consistency validator (A5), end-to-end pipeline and CLI (J1), Streamlit UI (B5), Scope Engine
K1-K3. Project rules: see the project's `CONTEXT.md`; public APIs: `docs/INTERFACES.md`.

| Module | Task | What it does |
|---|---|---|
| `patentgen.ingest` | A2 | SDF, Excel/CSV, synthesis and protocol texts -> structured records with sources |
| `patentgen.registry` | A3 | links source codes to compounds, numbering 1..N, `{{cmpd:ID}}` rendering |
| `patentgen.bio` | A4 | activity categories (A/B/C...) from IC50 values and qualifiers |
| `patentgen.markush` | B1-B2 | common core, R-groups, `covers()`, narrow / medium / broad variants with metrics |
| `patentgen.render` | B3-B4 | Summary, Detailed Description, Examples, Claims; DOCX |
| `patentgen.scope.sar` | K4 | SAR table, nested claim tiers, dependent claims, inactive-in-scope examples |
| `patentgen.validate.redteam` | K5 | 'Examiner Objections': 7 deterministic checks, Markdown + DOCX (drafting aid, not legal advice) |

```
pip install -e .[dev]
pytest
```

LLM access (only for text extraction and prose polishing, always through `patentgen.llm`):
`LLM_BASE_URL`, `LLM_API_KEY`, `LLM_MODEL` (OpenAI-compatible API). Responses are cached in `.cache/`.

Docker: `docker build -t patentgen . && docker run --rm patentgen` — see [DOCKER.md](DOCKER.md) (user guide in Russian).
