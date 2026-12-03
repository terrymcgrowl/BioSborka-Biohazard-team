"""Plain helpers behind the web interface (no Streamlit import, so they are unit-tested directly)."""
from __future__ import annotations

import io
import os
import re
import zipfile
from collections import defaultdict
from pathlib import Path
from typing import Iterable

DEFAULT_SPEC = "A: <50; B: 50-1000; C: 1000-10000; D: >=10000"

# pipeline log tag -> human stage name shown while a run is in progress
STAGES = {
    "ingest": "Читаю входные файлы",
    "registry": "Сопоставляю соединения, коды и номера",
    "bio": "Раскладываю активность по категориям",
    "markush": "Строю формулу Маркуша (узкая / средняя / широкая)",
    "sar": "Строю лестницу SAR",
    "sections": "Пишу формулу изобретения и разделы описания",
    "claims-tree": "Рисую дерево зависимостей пунктов",
    "validate": "Проверяю черновик валидаторами",
    "cliffs": "Ищу обрывы активности и считаю Free-Wilson",
    "novelty": "Проверяю каркасы по офлайн-базе SureChEMBL",
    "redteam": "Готовлю возражения эксперта",
    "scope": "Считаю Scope Engine (карта и кривая объёма)",
}

# what the user uploads -> sub-folder name that ingest recognises
UPLOAD_DIRS = {"structures": "", "activity": "", "synthesis": "synthesis", "protocols": "bio_protocols"}

OUTPUT_TITLES = {
    "application": "Заявка, чистовой текст (DOCX)",
    "docx": "Рабочая версия заявки с замечаниями (DOCX)",
    "claims": "Формула изобретения (TXT)",
    "examiner_objections": "Возражения эксперта (MD)",
    "sar_table": "Таблица SAR (CSV)",
    "activity": "Категории активности (CSV)",
    "markush_comparison": "Сравнение вариантов формулы (CSV)",
    "free_wilson": "Вклады Free-Wilson (CSV)",
    "claims_tree": "Дерево пунктов формулы (PNG)",
    "scope_map": "Карта объёма (PNG)",
    "scope_curve": "Кривая объёма (PNG)",
    "holdout": "Проверка на отложенных примерах (CSV)",
    "report": "Полный отчёт прогона (JSON)",
}


def stage_of(line: str) -> str | None:
    """'[markush] narrow=12/12 ...' -> 'markush' (None for lines without a tag, e.g. the final summary)."""
    m = re.match(r"\s*\[([\w-]+)\]", line)
    return m.group(1) if m else None


def demo_sets(data_dir: Path, extra: Iterable[Path] = ()) -> dict[str, Path]:
    """Every ``data/<set>/<variant>/inputs`` folder, plus extra folders (e.g. the mounted ./input) that hold files."""
    found: dict[str, Path] = {}
    for p in extra:
        p = Path(p)
        if p.is_dir() and any(f.is_file() for f in p.rglob("*")):
            found[f"Ваша папка input ({p})"] = p
    for inputs in sorted(Path(data_dir).glob("*/*/inputs")):
        set_name, variant = inputs.parent.parent.name, inputs.parent.name
        label = {"clean": "чистые данные", "messy": "грязные данные"}.get(variant, variant)
        found[f"{set_name} ({label})"] = inputs
    return found


def _safe_name(name: str) -> str:
    name = os.path.basename(name.replace("\\", "/"))
    return re.sub(r"[^\w.\- ()\[\]]+", "_", name) or "file"


def save_uploads(folder: Path, files_by_kind: dict[str, list[tuple[str, bytes]]]) -> list[str]:
    """Write uploaded files into the layout ``ingest_folder`` expects; ZIP archives are unpacked as they are.

    Returns the relative paths written. Paths inside an archive are kept, but never outside ``folder``."""
    folder = Path(folder)
    written: list[str] = []
    for kind, files in files_by_kind.items():
        sub = folder / UPLOAD_DIRS.get(kind, "")
        for name, data in files:
            if name.lower().endswith(".zip"):
                written += _unzip(data, folder)
                continue
            sub.mkdir(parents=True, exist_ok=True)
            target = sub / _safe_name(name)
            target.write_bytes(data)
            written.append(target.relative_to(folder).as_posix())
    return written


def _unzip(data: bytes, folder: Path) -> list[str]:
    root = folder.resolve()
    out: list[str] = []
    with zipfile.ZipFile(io.BytesIO(data)) as zf:
        for info in zf.infolist():
            if info.is_dir() or "__MACOSX" in info.filename:
                continue
            target = (root / info.filename).resolve()
            if root not in target.parents:  # zip-slip guard
                continue
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(zf.read(info))
            out.append(target.relative_to(root).as_posix())
    return out


def detect_assays(results) -> dict[str, int]:
    """Assay id -> number of numeric results, most frequent first."""
    counts: dict[str, int] = defaultdict(int)
    for r in results:
        if r.value is not None:
            counts[r.assay_id] += 1
    return dict(sorted(counts.items(), key=lambda kv: (-kv[1], kv[0])))


def suggest_bins(assays: Iterable[str], spec: str = DEFAULT_SPEC) -> str:
    """One ``ASSAY=spec`` line per assay: a starting point the user edits in the form."""
    return "\n".join(f"{a}={spec}" for a in assays)


def zip_outputs(outputs: dict[str, Path]) -> bytes:
    """All files of one run in a ZIP (what the 'download everything' button gives)."""
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as zf:
        for p in outputs.values():
            p = Path(p)
            if p.is_file():
                zf.write(p, arcname=p.name)
    return buf.getvalue()
