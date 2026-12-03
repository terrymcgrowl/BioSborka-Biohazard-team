"""Collect every LLM prompt of patentgen into docs/PROMPTS.md (single source of truth stays in the code).

    python tools/dump_prompts.py            # rewrite docs/PROMPTS.md
    python tools/dump_prompts.py --check    # exit 1 if docs/PROMPTS.md is out of date (used by tests)

The prompts are imported from the modules, so the document always shows exactly what is sent to the LLM.
"""
from __future__ import annotations

import inspect
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "src"), str(ROOT)]
OUT = ROOT / "docs" / "PROMPTS.md"


def _block(text: str, lang: str = "text") -> str:
    return f"```{lang}\n{text.rstrip()}\n```\n"


def build() -> str:
    from patentgen.ingest import tables, text
    from patentgen.markush import variants
    from patentgen.registry import names
    from patentgen.render import sections, translate
    from patentgen.validate import redteam
    from tools import benchmark

    items = [
        ("1. Разбор таблиц активности (ingest, запасной путь)", "src/patentgen/ingest/tables.py",
         "`llm_columns()`: вызывается, только если эвристика не нашла столбцы с кодами/активностью. "
         "Ответ проверяется JSON-схемой; номера столбцов сверяются с таблицей.",
         [("system", tables.MAP_SYSTEM),
          ("user", "Schema: <COLUMN_MAP_SCHEMA>. Table (tab-separated, first rows):\n<первые 15 строк таблицы>"),
          ("schema", json.dumps(tables.COLUMN_MAP_SCHEMA, ensure_ascii=False, indent=2))]),
        ("2. Записки синтетика: код соединения, выход, аналитика", "src/patentgen/ingest/text.py",
         "Для каждого блока записки синтеза. Код соединения принимается, только если он дословно есть в тексте, "
         "выход — только если это число встречается в тексте.",
         [("system", text.SYN_SYSTEM), ("user", "Schema: <SYN_SCHEMA>. Text: <блок записки>"),
          ("schema", json.dumps(text.SYN_SCHEMA, ensure_ascii=False, indent=2))]),
        ("3. Записки биолога: название теста и единицы", "src/patentgen/ingest/text.py",
         "Для каждого протокола биотеста.",
         [("system", text.PROTO_SYSTEM), ("user", "Schema: <PROTO_SCHEMA>. Text: <протокол>"),
          ("schema", json.dumps(text.PROTO_SCHEMA, ensure_ascii=False, indent=2))]),
        ("4. Перевод записок на патентный английский", "src/patentgen/render/translate.py",
         "Каждый абзац с кириллицей переводится отдельно. Перевод принимается, только если совпадают все числа "
         "и не осталось кириллицы (`check_translation`); иначе остаётся оригинал.",
         [("system", translate.TRANSLATE_SYSTEM), ("user", translate.TRANSLATE_PROMPT + "<абзац>")]),
        ("5. Обобщение заместителей формулы Маркуша", "src/patentgen/markush/variants.py",
         "Только для средней формулы. LLM лишь предлагает классы; программа проверяет каждое предложение на "
         "реальных соединениях и отклоняет, если хоть один пример перестаёт покрываться.",
         [("system", variants._SYSTEM), ("user (шаблон)", inspect.getsource(variants._prompt))]),
        ("6. IUPAC-названия соединений", "src/patentgen/registry/names.py",
         "Название принимается, только если OPSIN превращает его обратно в ту же структуру (тот же InChIKey).",
         [("system", names.NAME_SYSTEM), ("user", "SMILES: <канонический SMILES>")]),
        ("7. Редактура связующих абзацев (--polish)", "src/patentgen/render/sections.py",
         "Только шаблонные связующие абзацы. Ответ отклоняется, если изменились числа, плейсхолдеры, "
         "метки формул или категорий (`check_preserved`). Формула изобретения LLM не трогает никогда.",
         [("system", sections.POLISH_SYSTEM), ("user", sections._POLISH_PROMPT + "<абзац>")]),
        ("8. Стиль возражений эксперта (Examiner Objections)", "src/patentgen/validate/redteam.py",
         "Сами возражения находят 9+ детерминированных проверок; LLM только переписывает текст в стиле экспертизы, "
         "с той же проверкой чисел и меток.",
         [("system", redteam.REPHRASE_SYSTEM), ("user", "Objection (<title>), location <location>:\n<текст возражения>")]),
        ("9. Базовая линия «один промпт» (только для бенчмарка)", "tools/benchmark.py",
         "Не часть инструмента: с ней сравниваем пайплайн в `tools/benchmark.py --llm`.",
         [("system", benchmark.BASELINE_SYSTEM), ("user", benchmark.BASELINE_PROMPT + "<все входные файлы>")]),
    ]
    out = [
        "# Промпты LLM в patentgen",
        "",
        "Файл собирается автоматически из кода: `python tools/dump_prompts.py` (тест `tests/test_prompts_doc.py` "
        "следит, чтобы он не устарел). Ниже дословно всё, что инструмент отправляет в LLM.",
        "",
        "**Где LLM, а где детерминированный код.** Структуры, нумерация соединений, категории активности, ядро и "
        "варианты формулы Маркуша, текст формулы изобретения, таблицы, проверки A5 и возражения эксперта строятся "
        "кодом (RDKit, шаблоны). LLM нужна только для разбора свободного текста, перевода, названий и стилистики, "
        "и каждый её ответ проверяется программой (JSON-схема, сверка чисел, обратная проверка названий через OPSIN, "
        "проверка покрытия примеров). Без ключей всё работает, LLM-шаги пропускаются.",
        "",
        "**Вызов.** Все запросы идут через `src/patentgen/llm.py`: цепочка Claude → ChatGPT → YandexGPT "
        "(звенья без ключей пропускаются), температура 0, кеш ответов в `.cache/`, повтор при "
        "невалидном JSON. Включается флагом `--llm` (и `--polish` для редактуры).",
        "",
    ]
    for title, path, when, parts in items:
        out += [f"## {title}", "", f"Код: `{path}`. {when}", ""]
        for kind, txt in parts:
            out += [f"**{kind}:**", "", _block(txt, "python" if kind.startswith("user (") else "json" if kind == "schema" else "text")]
    return "\n".join(out).rstrip() + "\n"


def main(argv: list[str] | None = None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    text = build()
    if "--check" in argv:
        ok = OUT.exists() and OUT.read_text("utf-8") == text
        print("docs/PROMPTS.md is up to date" if ok else "docs/PROMPTS.md is out of date: run python tools/dump_prompts.py")
        return 0 if ok else 1
    OUT.write_text(text, "utf-8")
    print(f"written {OUT.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
