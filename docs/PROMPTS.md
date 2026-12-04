# Промпты LLM в patentgen

Файл собирается автоматически из кода: `python tools/dump_prompts.py` (тест `tests/test_prompts_doc.py` следит, чтобы он не устарел). Ниже дословно всё, что инструмент отправляет в LLM.

**Где LLM, а где детерминированный код.** Структуры, нумерация соединений, категории активности, ядро и варианты формулы Маркуша, текст формулы изобретения, таблицы, проверки A5 и возражения эксперта строятся кодом (RDKit, шаблоны). LLM нужна только для разбора свободного текста, перевода, названий и стилистики, и каждый её ответ проверяется программой (JSON-схема, сверка чисел, обратная проверка названий через OPSIN, проверка покрытия примеров). Без ключей всё работает, LLM-шаги пропускаются.

**Вызов.** Все запросы идут через `src/patentgen/llm.py`: цепочка Claude → ChatGPT → YandexGPT (звенья без ключей пропускаются), температура 0, кеш ответов в `.cache/`, повтор при невалидном JSON. Включается флагом `--llm` (и `--polish` для редактуры).

## 1. Разбор таблиц активности (ingest, запасной путь)

Код: `src/patentgen/ingest/tables.py`. `llm_columns()`: вызывается, только если эвристика не нашла столбцы с кодами/активностью. Ответ проверяется JSON-схемой; номера столбцов сверяются с таблицей.

**system:**

```text
You map the columns of a spreadsheet of chemistry/biology results. Return only JSON matching the schema. Column numbers are 0-based. Never infer, correct or invent values, names or units: use only what is written in the table.
```

**user:**

```text
Schema: <COLUMN_MAP_SCHEMA>. Table (tab-separated, first rows):
<первые 15 строк таблицы>
```

**schema:**

```json
{
  "type": "object",
  "properties": {
    "id_column": {
      "type": "integer"
    },
    "assay_columns": {
      "type": "array",
      "items": {
        "type": "object",
        "properties": {
          "column": {
            "type": "integer"
          },
          "assay": {
            "type": "string"
          },
          "unit": {
            "type": [
              "string",
              "null"
            ]
          }
        },
        "required": [
          "column",
          "assay",
          "unit"
        ],
        "additionalProperties": false
      }
    }
  },
  "required": [
    "id_column",
    "assay_columns"
  ],
  "additionalProperties": false
}
```

## 2. Записки синтетика: код соединения, выход, аналитика

Код: `src/patentgen/ingest/text.py`. Для каждого блока записки синтеза. Код соединения принимается, только если он дословно есть в тексте, выход — только если это число встречается в тексте.

**system:**

```text
You extract structured data from chemistry lab notes. Return only JSON matching the schema. Copy compound references exactly as written. If a value is not stated, use null. Never infer, correct or normalize chemical names, yields or spectra.
```

**user:**

```text
Schema: <SYN_SCHEMA>. Text: <блок записки>
```

**schema:**

```json
{
  "type": "object",
  "properties": {
    "compound_ref": {
      "type": [
        "string",
        "null"
      ]
    },
    "yield_pct": {
      "type": [
        "number",
        "null"
      ]
    },
    "analytics": {
      "type": "object",
      "additionalProperties": {
        "type": "string"
      }
    }
  },
  "required": [
    "compound_ref",
    "yield_pct",
    "analytics"
  ],
  "additionalProperties": false
}
```

## 3. Записки биолога: название теста и единицы

Код: `src/patentgen/ingest/text.py`. Для каждого протокола биотеста.

**system:**

```text
You extract structured data from biological assay protocols. Return only JSON matching the schema. If a value is not stated, use null. Never infer, correct or normalize names or units.
```

**user:**

```text
Schema: <PROTO_SCHEMA>. Text: <протокол>
```

**schema:**

```json
{
  "type": "object",
  "properties": {
    "name": {
      "type": [
        "string",
        "null"
      ]
    },
    "units": {
      "type": [
        "string",
        "null"
      ]
    }
  },
  "required": [
    "name",
    "units"
  ],
  "additionalProperties": false
}
```

## 4. Перевод записок на патентный английский

Код: `src/patentgen/render/translate.py`. Каждый абзац с кириллицей переводится отдельно. Перевод принимается, только если совпадают все числа и не осталось кириллицы (`check_translation`); иначе остаётся оригинал.

**system:**

```text
You are a professional translator of chemistry and biology texts for patent applications. Translate the given paragraph into formal English as used in the Examples section of a patent application (impersonal, past tense, e.g. 'was added', 'was stirred'). Translate every word; keep all numbers, units, quantities, chemical formulas, reagent names, catalogue numbers, compound numbers and NMR/LC-MS data exactly as given (write decimal commas as decimal points: 150,00 g -> 150.00 g; translate NMR multiplicities: с -> s, д -> d, т -> t, м -> m, дд -> dd, уш. с -> br s; units too: мин -> min, ч -> h, мкм -> uM, МГц -> MHz). Use IUPAC English names for chemical names. Do not add, remove, correct or explain anything. Answer with the translated paragraph only: no comments, no quotes, no markdown.
```

**user:**

```text
Translate this paragraph into patent English:

<абзац>
```

## 5. Обобщение заместителей формулы Маркуша

Код: `src/patentgen/markush/variants.py`. Только для средней формулы. LLM лишь предлагает классы; программа проверяет каждое предложение на реальных соединениях и отклоняет, если хоть один пример перестаёт покрываться.

**system:**

```text
You help to draft the Markush formula of a patent application. Return only JSON that matches the schema. For each variable you may propose one wider substituent class (type, carbon range, optionally_substituted) and list the labels of existing classes it replaces. You only propose: a program checks every proposal against the real compounds and rejects it if any example would no longer be covered. Do not invent compounds.
```

**user (шаблон):**

```python
def _prompt(table: RGroupTable, medium: mk.MarkushSpec) -> str:
    lines = ["Variables of the Markush formula with the observed groups (SMILES, number of examples) and the current classes:"]
    for pos in table.positions:
        obs = [o for o in observations(table.frame, pos, []) if o.cls.type != "closure"]
        count: dict[str, int] = {}
        for o in obs:
            count[o.key] = count.get(o.key, 0) + 1
        groups = ", ".join(f"{k} x{n}" for k, n in sorted(count.items()))
        classes = "; ".join(c.label for c in medium.variables[pos].allowed)
        lines.append(f"{pos}: observed: {groups}\n    current classes: {classes}")
    lines.append(f"Allowed class types: {', '.join(sorted(KNOWN_TYPES))}.")
    return "\n".join(lines)
```

## 6. IUPAC-названия соединений

Код: `src/patentgen/registry/names.py`. Название принимается, только если OPSIN превращает его обратно в ту же структуру (тот же InChIKey).

**system:**

```text
You are a chemical nomenclature assistant. Reply with the IUPAC name of the given structure only: one line, no explanation, no quotes.
```

**user:**

```text
SMILES: <канонический SMILES>
```

## 7. Редактура связующих абзацев (--polish)

Код: `src/patentgen/render/sections.py`. Только шаблонные связующие абзацы. Ответ отклоняется, если изменились числа, плейсхолдеры, метки формул или категорий (`check_preserved`). Формула изобретения LLM не трогает никогда.

**system:**

```text
You are a copy editor for patent applications. You may only improve the wording and flow of the single paragraph you are given. You must NOT add, remove or change any facts, chemical structures, compound names, numbers, units, claim references, formula labels, variable names or placeholders. Every placeholder written as {{kind:value}} must stay exactly as given, character for character. Do not add citations, references, examples, advantages or explanations. Answer with the revised paragraph only: no comments, no quotes, no markdown.
```

**user:**

```text
Rewrite the following paragraph of a patent application in clear, formal patent English. Keep all numbers, placeholders in double curly braces, technical terms and the meaning exactly as given. Return only the rewritten paragraph.

TEXT:
<абзац>
```

## 8. Стиль возражений эксперта (Examiner Objections)

Код: `src/patentgen/validate/redteam.py`. Сами возражения находят 9+ детерминированных проверок; LLM только переписывает текст в стиле экспертизы, с той же проверкой чисел и меток.

**system:**

```text
You are a patent examiner writing an office-action style objection. Rewrite the given objection in formal examiner style. Hard rules: do not add or remove facts, numbers, claim numbers, variables or references; keep every {{placeholder}} exactly as is; do not add new objections; do not cite case law or literature; one paragraph, no headings.
```

**user:**

```text
Objection (<title>), location <location>:
<текст возражения>
```

## 9. Базовая линия «один промпт» (только для бенчмарка)

Код: `tools/benchmark.py`. Не часть инструмента: с ней сравниваем пайплайн в `tools/benchmark.py --llm`.

**system:**

```text
You extract data from patent input files. Reply with JSON only.
```

**user:**

```text
Below are all input files of a patent application (structures, activity tables, synthesis notes). List every exemplified compound with its activity values as written. Reply as JSON: {"compounds": [{"code": "...", "smiles": "...", "activities": {"<assay name>": "<value as written>"}}]}

FILES:
<все входные файлы>
```
