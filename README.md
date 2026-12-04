# patentgen

## Готовая заявка (для жюри)

Проект международной патентной заявки, сформированный этим инструментом на материалах организаторов
(32 соединения, кейс USP1):

- **[predzashita_final/gpt/Заявка_USP1_GPT.pdf](predzashita_final/gpt/Заявка_USP1_GPT.pdf)** — PDF, основная версия (с переводом записок на английский)
- **[predzashita_final/gpt/Заявка_USP1_GPT.docx](predzashita_final/gpt/Заявка_USP1_GPT.docx)** — тот же документ в DOCX
- [predzashita_final/Заявка_USP1_32_соединения.pdf](predzashita_final/Заявка_USP1_32_соединения.pdf) / [.docx](predzashita_final/Заявка_USP1_32_соединения.docx) — прогон без LLM (методики остаются на языке источника)

Весь проект одним архивом (код, тесты, документация и готовые заявки, без мусора):
[predzashita_final/BioSborka_Biohazard_проект.zip](predzashita_final/BioSborka_Biohazard_проект.zip).

Как это воспроизвести и что ещё лежит рядом — [predzashita_final/README.md](predzashita_final/README.md).
Промпты LLM — [docs/PROMPTS.md](docs/PROMPTS.md).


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

## Для жюри: где что лежит

| Что | Где |
|---|---|
| Исходный код инструмента | `src/patentgen/` (модули по этапам, таблица ниже) |
| Все промпты LLM дословно | [docs/PROMPTS.md](docs/PROMPTS.md) (собирается из кода, тест следит за актуальностью) |
| Архитектура и интерфейсы модулей | раздел «Архитектура» ниже, [docs/INTERFACES.md](docs/INTERFACES.md) |
| Бенчмарк на реальных данных (14 наборов) | [docs/benchmark/](docs/benchmark/), `tools/benchmark.py` |
| Тесты | `tests/` (`pytest`, 570+ тестов) |
| Веб-интерфейс и Docker | `src/patentgen/ui/`, [DOCKER.md](DOCKER.md) |

### Как сформировать заявку на данных организаторов (кейс 1, USP1)

Положите файлы организаторов в одну папку так (имена файлов любые):

```
case/
  structures.sdf                              <- ISM_mols_with_activity.sdf (или ISM mols.sdf)
  Insilico_USP1_structures_activities.xlsx
  synthesis/Записка Синтетика.docx
  bio_protocols/Записка Биолога.docx
```

```bash
pip install -e .[dev]
patentgen run case --out out --target USP1 --disease cancer --scope \
  --bins "usp1_ic50=A: <50; B: 50-1000; C: 1000-10000; D: >=10000" \
  --bins "mda_mb_436_ic50=A: <50; B: 50-1000; C: 1000-10000; D: >=10000" \
  --title "Pyrimidine compounds as USP1 inhibitors and uses thereof"
# с LLM (перевод записок на английский, названия IUPAC, редактура): добавьте --llm --polish и ключи в окружение
soffice --headless --convert-to pdf --outdir out out/application.docx
```

Результат: `out/application.docx` — чистовой текст международной заявки (титул PCT, Technical Field, Summary,
Detailed Description с формулой Маркуша, Examples со структурами, методиками и таблицами активности, формула
изобретения, Abstract); `out/draft.docx` — рабочая версия для патентоведа с замечаниями проверки, возражениями
эксперта и приложением прослеживаемости (каждое число → файл и ячейка источника).

## Архитектура

```
входные файлы (SDF, XLSX/CSV, DOCX/TXT/PDF записки)
  │  ingest      — разбор файлов → структуры, результаты тестов, методики (с источником каждого факта)
  │  registry    — сопоставление кодов из разных файлов с одним соединением, нумерация 1..N
  │  bio         — категории активности (A/B/C/D) по порогам
  │  markush     — общее ядро (MCS) + R-группы → узкая / средняя / широкая формула, проверка покрытия
  │  scope       — SAR-лестница зависимых пунктов, карта хим. пространства, hold-out, обрывы активности
  │  render      — разделы заявки и формула по шаблонам; перевод записок (LLM, с проверкой чисел); DOCX
  │  validate    — 8 проверок согласованности + «возражения эксперта» (red team)
  ▼
application.docx · draft.docx · claims.txt · report.json · таблицы и графики
```

Принцип: всё, что можно проверить, делает детерминированный код (RDKit, шаблоны); LLM только помогает с
свободным текстом, и каждый её ответ проверяется программой (см. [docs/PROMPTS.md](docs/PROMPTS.md)).
Одна точка входа: `patentgen.pipeline.run()` (CLI `patentgen run`, веб-интерфейс и Docker вызывают её же).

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

The run writes `application.docx` (clean filing text: PCT title page, sections, drawn formula and
structures, claims, abstract), `draft.docx` (sections, claims, structures, activity tables, Review notes, Examiner
Objections, Traceability), `claims.txt`, `sar_table.csv`, `activity.csv`, `markush_comparison.csv`,
`report.json` and, with `--scope`, `scope_map.png`, `scope_curve.png`, `scope_slider.csv`, `holdout.csv`.
Scope metrics are internal heuristics for drafting decisions, not a legal assessment.
`report.json` also holds `input_sha256` (fingerprint of every input file). `MH_MISMATCH` names the compound(s) whose
calculated [M+H]+ fits the found mass (likely swapped labels). Robustness checks: `tests/test_robustness.py`.

All LLM prompts, verbatim: [docs/PROMPTS.md](docs/PROMPTS.md) (`python tools/dump_prompts.py` regenerates it).
With `--llm`, non-English lab notes are translated into patent English paragraph by paragraph
(`patentgen.render.translate`; a translation is accepted only if all numbers match).

LLM access (only for text extraction, translation and prose polishing, always through `patentgen.llm`):
Claude → ChatGPT → Yandex GPT (`ANTHROPIC_API_KEY`, `OPENAI_API_KEY`, `YANDEX_API_KEY` + `YANDEX_FOLDER_ID`).
Hops without keys are skipped. Responses are cached in `.cache/`.
A local Ollama (or any single OpenAI-compatible endpoint) still works and disables the chain:
`LLM_BASE_URL=http://127.0.0.1:11434/v1 LLM_API_KEY=ollama LLM_MODEL=qwen3:14b patentgen run ... --llm --polish`.

Docker: `docker build -t patentgen . && docker run --rm patentgen` — see [DOCKER.md](DOCKER.md) (user guide in Russian).
