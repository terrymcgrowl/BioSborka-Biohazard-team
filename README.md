# patentgen

## Быстрый старт: веб-интерфейс

```bash
docker compose up -d        # первый раз соберёт образ (1–3 минуты)
```

Откройте в браузере **http://localhost:8501**. Дальше всё мышкой:

1. **Исходные данные**: выберите готовый пример (set01, set02) или загрузите свои файлы: структуры (SDF),
   активность (CSV/XLSX), методики синтеза и биопротоколы (TXT/DOCX/PDF). Можно один ZIP со всей папкой.
   Файлы из папки `./input` рядом с `docker-compose.yml` тоже появятся в списке примеров.
2. **Настройки**: категории активности уже подставлены по найденным тестам (A: <50 нМ, B: 50–1000, ...),
   при желании поправьте; выберите узкую / среднюю / широкую формулу, мишень и заболевание.
3. **Сформировать заявку**: прогресс по этапам виден на странице, прогон занимает секунды.
4. **Результат** во вкладках: соединения и ядро Маркуша, формула изобретения с деревом пунктов, сравнение
   вариантов формулы, SAR и обрывы активности, возражения эксперта, Scope. Вкладка «Скачать» даёт ZIP со
   всеми файлами и `draft.docx`.

Остановить: `docker compose down`. Другой порт: `PATENTGEN_PORT=8080 docker compose up -d`.
Без Docker: `pip install -e .[dev]` и `streamlit run src/patentgen/ui/app.py`.
Консольный режим остался: `docker compose run --rm patentgen /work/input --bins "..."` (см. [DOCKER.md](DOCKER.md)).

---

Tool that turns heterogeneous chemistry/biology source files (SDF, tables, synthesis and assay
texts) into an editable DOCX draft of an international patent application (English).

Status (2026-12-01): ingest (A2), compound registry and numbering (A3), activity binning (A4), Markush
core and three variants (B1-B2), patent sections and claims (B3), DOCX export (B4), SAR claim ladder (K4,
`patentgen.scope.sar`) and Examiner Objections report (K5, `patentgen.validate.redteam`) are done.
Also done: consistency validator (A5), end-to-end pipeline and CLI (J1), Scope Engine K1-K3
(`patentgen.scope`), provenance and verified names (K6), benchmark (K7) and the web interface (B5, Streamlit, Russian). Project rules: see the project's `CONTEXT.md`; public APIs: `docs/INTERFACES.md`.

| Module | Task | What it does |
|---|---|---|
| `patentgen.ingest` | A2 | SDF, Excel/CSV, synthesis and protocol texts -> structured records with sources |
| `patentgen.registry` | A3 | links source codes to compounds, numbering 1..N, `{{cmpd:ID}}` rendering |
| `patentgen.bio` | A4 | activity categories (A/B/C...) from IC50 values and qualifiers |
| `patentgen.markush` | B1-B2 | common core, R-groups, `covers()`, narrow / medium / broad variants with metrics |
| `patentgen.render` | B3-B4 | Summary, Detailed Description, Examples, Claims; DOCX |
| `patentgen.pipeline` | J1 | one run from a folder of inputs to DOCX; CLI `patentgen run` |
| `patentgen.scope.{fragments,sampler,metrics,slider}` | K1 | Scope Slider: sampling the claimed space and its metrics |
| `patentgen.scope.map` / `patentgen.scope.holdout` | K2-K3 | chemical space map, scope-vs-support curve, hold-out check |
| `patentgen.ui.app` | B5 | web interface over the pipeline: upload, run with progress, results tabs, ZIP download |
| `patentgen.validate` | A5 | eight consistency checks over the finished draft |
| `patentgen.scope.sar` | K4 | SAR table, nested claim tiers, dependent claims, inactive-in-scope examples |
| `patentgen.validate.redteam` | K5 | 'Examiner Objections': 9 deterministic checks, Markdown + DOCX (drafting aid, not legal advice) |
| `patentgen.scope.cliffs` | - | activity cliffs (similar examples, very different activity) and Free-Wilson group contributions |
| `patentgen.novelty` | K9 | offline novelty radar: are the example scaffolds already in SureChEMBL/ChEMBL (needs `.[novelty]`) |

```
pip install -e .[dev]
pytest

patentgen run --input data/set01_wo2023083285/clean/inputs --out out \
              --bins "usp1_ic50=A: <50; B: 50-1000; C: 1000-10000; D: >=10000" \
              --target USP1 --disease cancer --scope
streamlit run src/patentgen/ui/app.py
```

The run writes `draft.docx` (sections, claims, structures, activity tables, Review notes, Examiner
Objections, Traceability), `claims.txt`, `sar_table.csv`, `activity.csv`, `markush_comparison.csv`,
`report.json` and, with `--scope`, `scope_map.png`, `scope_curve.png`, `scope_slider.csv`, `holdout.csv`.
Scope metrics are internal heuristics for drafting decisions, not a legal assessment.
`report.json` also holds `input_sha256` (fingerprint of every input file). `MH_MISMATCH` names the compound(s) whose
calculated [M+H]+ fits the found mass (likely swapped labels). Robustness checks: `tests/test_robustness.py`.
Ideas taken from other teams' open solutions: [docs/IDEAS_FROM_OTHER_TEAMS.md](docs/IDEAS_FROM_OTHER_TEAMS.md).

LLM access (only for text extraction and prose polishing, always through `patentgen.llm`):
Claude → ChatGPT → Yandex GPT (`ANTHROPIC_API_KEY`, `OPENAI_API_KEY`, `YANDEX_API_KEY` + `YANDEX_FOLDER_ID`).
Hops without keys are skipped. Responses are cached in `.cache/`.
A local Ollama (or any single OpenAI-compatible endpoint) still works and disables the chain:
`LLM_BASE_URL=http://127.0.0.1:11434/v1 LLM_API_KEY=ollama LLM_MODEL=qwen3:14b patentgen run ... --llm --polish`.

Docker: `docker build -t patentgen . && docker run --rm patentgen` — see [DOCKER.md](DOCKER.md) (user guide in Russian).
