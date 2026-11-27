# Набор №1: WO2023083285 A1 (Insilico Medicine, USP1)

Сгенерирован `tools/split_patent.py` из текста патента (OCR-текст из проекта).
```
python tools/split_patent.py --patent <patent.txt> --out data/set01_wo2023083285/clean --single-value-column usp1 --patent-id WO2023083285A1
python tools/split_patent.py --patent <patent.txt> --out data/set01_wo2023083285/messy --messy --seed 1 --single-value-column usp1 --patent-id WO2023083285A1
```
- 12 примеров (Compound 1-12). 12/12 структур из названий подтверждены LCMS [M+H]+ из патента.
- Table 2 сверена с оригиналом: строки 4, 6, 12 имеют значение только в колонке USP1, MDA-MB-436 у них пуст (не определялось).
- Активность в патенте дана классами A-D, поэтому в `inputs/` это интервалы (`<50`, `50-1000`, `1000-10000`, `>10000`).
- `gold/` в инструмент не подаётся.
- SDF организаторов (15 записей) отличается от этого набора у соединения 10 (пиразол вместо имидазола на кубане) и содержит соединения 13-15 без данных.
