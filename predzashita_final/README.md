# Предзащита: заявка на материалах организаторов (после экспертной сессии)

`Заявка_USP1_32_соединения.docx` / `.pdf` — проект международной заявки (PCT), целиком сформирован инструментом
из материалов организаторов: 32 структуры (`Структуры_ISM.sdf`), 32 записки химиков, USP1/UAF1 и MDA-MB-436,
hERG, PK, LC-MS и записка руководителя проекта. 106 страниц: титул PCT, Technical Field, Summary,
Detailed Description с формулой Маркуша и заместителями, 32 примера со структурами и методиками,
таблица активности, 8 пунктов формулы, Abstract.

Рабочие файлы прогона — в `rabochie_faily/` (`draft.docx` с замечаниями проверки и прослеживаемостью,
`claims.txt`, `report.json`, возражения эксперта, SAR, scope, лог).

`BioSborka_Biohazard_проект.zip` — весь проект одним архивом в структуре репозитория: код, тесты,
документация, промпты и готовые заявки (эта папка целиком). Собран из `git archive`, то есть ровно
отслеживаемые файлы — без `.git`, кешей, `__pycache__` и временных файлов. Материалов организаторов
в нём нет.

## Как воспроизвести

Нужен весь архив организаторов «Материалы_после_экспертной_сессии» (41 файл), распакованный куда угодно.
Входную папку собирает скрипт:

```bash
bash make_case.sh ~/Downloads/Материалы_после_экспертной_сессии ~/case
```

Получается:

```
case/
  structures.sdf                       <- Химия/Структуры_ISM.sdf, 32 структуры
  USP1_UAF1.xlsx  MDA-MB-436.xlsx      <- Биология/
  hERG_результаты.xlsx  PK_результаты.xlsx   <- Доклиника/
  synthesis/ISM0247.docx … ISM0517.docx      <- Химия/, 32 записки
  bio_protocols/hERG_методика.docx  PK_методика.docx  LCMS.docx  "Руководитель проекта.docx"
```

Сам архив в репо не кладу: репозиторий публичный, а это материалы организаторов с внутренними кодами.

```bash
patentgen run case --out out --target USP1 --disease cancer --scope \
  --bins "usp1_uaf1_ic50=A: <50; B: 50-1000; C: 1000-10000" \
  --bins "mda_mb_436_ic50=A: <50; B: 50-1000; C: 1000-10000" \
  --bins "herg_ic50=A: <10 uM; B: 10-20 uM; C: >=20 uM" \
  --categories-only usp1_uaf1_ic50 --categories-only mda_mb_436_ic50 --categories-only herg_ic50 \
  --title "Pyrazolo[4,3-c]pyridine compounds as USP1 inhibitors and uses thereof"
soffice --headless --convert-to pdf --outdir out out/application.docx
```

## Прогон с LLM (GPT по умолчанию)

LLM переводит русские записки на патентный английский (абзац принимается только при совпадении всех чисел),
даёт IUPAC-названия и полирует связующие абзацы. Та же команда плюс `--llm --polish` и ключ:

```bash
OPENAI_API_KEY='...' patentgen run case --out out_gpt --llm --polish --target USP1 --disease cancer --scope \
  --bins "usp1_uaf1_ic50=A: <50; B: 50-1000; C: 1000-10000" \
  --bins "mda_mb_436_ic50=A: <50; B: 50-1000; C: 1000-10000" \
  --bins "herg_ic50=A: <10 uM; B: 10-20 uM; C: >=20 uM" \
  --categories-only usp1_uaf1_ic50 --categories-only mda_mb_436_ic50 --categories-only herg_ic50 \
  --title "Pyrazolo[4,3-c]pyridine compounds as USP1 inhibitors and uses thereof"
```

Только GPT, без других провайдеров: `env -u ANTHROPIC_API_KEY -u YANDEX_API_KEY`. Модель по умолчанию берётся
из `OPENAI_MODEL`, цепочка провайдеров — `docs/PROMPTS.md`. Объём: перевод 32 записок — это сотни запросов,
поэтому разумно сначала прогнать на 2–3 записках.

## Указания руководителя проекта, которые учтены

- нумерация примеров сквозная с 1 (32 примера), внутренние коды ISM в заявку не выводятся;
- USP1 и клетки — только категории A/B/C (A ≤ 50 нМ, B 50–1000, C 1000–10000), точные значения остались
  в рабочей копии `draft.docx`;
- hERG — категориями (A < 10 мкМ, B 10–20, C ≥ 20); контрольные Ref-A и Ref-B в заявку не попали;
- PK: таблица не распозналась автоматически (один столбец кодов и несколько числовых) — значения
  в заявку не вошли, при необходимости вносятся вручную.
