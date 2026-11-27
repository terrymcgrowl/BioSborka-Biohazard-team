# Public interfaces

## tools/split_patent.py (A1, готово)
Автономный инструмент, не зависит от `models.py`. Строит тестовый набор из опубликованного патента: `inputs/` (что есть у команды) и `gold/` (эталон, в инструмент не подаётся).

CLI:
```
python tools/split_patent.py --patent P --out DIR [--messy --seed N] [--activity F] [--smiles-csv F]
    [--single-value-column X] [--assay-names "a,b"] [--intermediates-json F] [--no-opsin] [--force]
```
Python:
```
build_dataset(text, out_dir, *, converter=None, messy=False, seed=0, activity_override=None,
              single_value_column=None, assay_names=None, smiles_override=None, inline_intermediates=None,
              intermediates_override=None, patent_id="PATENT", force=False) -> dict   # qa report
load_patent_text(path) -> str                      # html / txt / OCR text / pdf
parse_document(text) -> Document                   # .lines .paras .sections
split_examples(paras) -> list[ExampleBlock]        # kind: compound | intermediate | bio | method
parse_activity(lines, single_value_column=None) -> ActivityTable
class_to_interval(letter, bins) -> str             # 'A' -> '<50', 'B' -> '50-1000', 'D' -> '>10000'
OpsinConverter().to_smiles(name) -> str | None ; opsin_available() -> bool ; read_smiles_csv(path) -> dict
```
Выход: `inputs/{structures.sdf, activity*.csv|xlsx, synthesis/*, bio_protocols/*}`; `gold/{claims,markush,summary,background}.txt`, `mapping.json` (код -> номер в патенте, имя, InChIKey), `activity_classes.json`, `qa_report.json`.

Что должны учесть A2/A3/A4:
- активность в наборе №1 записана интервалами-квалификаторами (`<50`, `50-1000`, `>10000`), чисел в патенте нет;
- в `--messy` часть соединений названа в таблице только по имени, часть записей SDF без названия;
- в SDF организаторов у соединения 10 вместо 1-метил-4-CF3-имидазол-2-ила на кубане стоит 5-метил-3-CF3-пиразол-1-ил (формула та же, структура другая); в SDF также 3 соединения без синтеза и данных (13-15 из Table 1);
- строки 4, 6, 12 таблицы 2 содержат одно значение без указания колонки: ячейки пустые (см. `gold/qa_report.json`).
