"""Web interface over :func:`patentgen.pipeline.run` (Streamlit).

    streamlit run src/patentgen/ui/app.py          # locally, opens http://localhost:8501
    docker compose up                              # the same in Docker

Flow: 1) data (demo set, the mounted ./input folder or uploaded files) -> 2) settings (activity bins are
pre-filled from the assays found in the data) -> 3) run with live stage progress -> results in tabs and a
ZIP with everything. The state is the ``RunResult`` of one run in ``st.session_state``; nothing chemical is
computed in the UI itself.
"""
from __future__ import annotations

import os
import re
import shutil
import tempfile
from pathlib import Path

import pandas as pd
import streamlit as st

from patentgen.pipeline import RunResult, parse_bins, run
from patentgen.ui.helpers import (DEFAULT_SPEC, OUTPUT_TITLES, STAGES, demo_sets, detect_assays, save_uploads,
                                  stage_of, suggest_bins, zip_outputs)

REPO = Path(__file__).resolve().parents[3]
DATA = Path(os.environ.get("PATENTGEN_DATA", REPO / "data"))
EXTRA_INPUT = [Path(p) for p in os.environ.get("PATENTGEN_INPUT", "/work/input").split(os.pathsep) if p]
VARIANTS = {"narrow": "узкая", "medium": "средняя", "broad": "широкая"}
SEVERITY = {"error": "ошибка", "warning": "предупреждение", "info": "заметка"}

CSS = """
<style>
  .block-container {padding-top: 2rem; max-width: 1280px;}
  .hero {padding: 1.1rem 1.4rem; border-radius: 14px; margin-bottom: 1.2rem;
         background: linear-gradient(120deg, rgba(37,99,235,.10), rgba(16,185,129,.10));
         border: 1px solid rgba(37,99,235,.18);}
  .hero h1 {font-size: 1.9rem; margin: 0 0 .3rem 0;}
  .hero p {margin: 0; opacity: .85;}
  .step {font-weight: 600; font-size: 1.15rem; margin: .4rem 0 .2rem 0;}
  div[data-testid="stMetricValue"] {font-size: 1.7rem;}
</style>
"""


# ----------------------------------------------------------------------------------------------- input
@st.cache_data(show_spinner=False)
def _prescan(folder: str, stamp: float) -> dict:
    """Cheap ingest-only pass: what files and assays are there (cached per folder + modification time)."""
    from rdkit import RDLogger

    from patentgen.ingest import ingest_folder

    ing = ingest_folder(folder)
    RDLogger.DisableLog("rdApp.*")
    return {"files": ing.files, "compounds": len(ing.compounds), "syntheses": len(ing.syntheses),
            "protocols": len(ing.protocols), "results": len(ing.results), "assays": detect_assays(ing.results)}


def _stamp(folder: Path) -> float:
    return max((p.stat().st_mtime for p in folder.rglob("*") if p.is_file()), default=0.0)


def _upload_folder() -> Path | None:
    st.caption("Можно грузить файлы по типам или один ZIP со всей папкой. Пустые поля пропускайте.")
    c1, c2 = st.columns(2)
    files = {
        "structures": c1.file_uploader("Структуры: SDF", type=["sdf", "zip"], accept_multiple_files=True),
        "activity": c2.file_uploader("Активность: CSV / XLSX", type=["csv", "tsv", "xlsx", "xlsm"],
                                     accept_multiple_files=True),
        "synthesis": c1.file_uploader("Методики синтеза: TXT / DOCX / PDF", type=["txt", "docx", "pdf", "md"],
                                      accept_multiple_files=True),
        "protocols": c2.file_uploader("Биологические протоколы: TXT / DOCX / PDF", type=["txt", "docx", "pdf", "md"],
                                      accept_multiple_files=True),
    }
    payload = {k: [(f.name, f.getvalue()) for f in v] for k, v in files.items() if v}
    if not payload:
        return None
    key = tuple(sorted((k, n, len(b)) for k, v in payload.items() for n, b in v))
    if st.session_state.get("upload_key") != key:  # write the files once per distinct upload
        folder = Path(tempfile.mkdtemp(prefix="patentgen-in-"))
        save_uploads(folder, payload)
        st.session_state["upload_key"], st.session_state["upload_dir"] = key, str(folder)
    return Path(st.session_state["upload_dir"])


def _data_step() -> Path | None:
    st.markdown('<div class="step">1. Исходные данные</div>', unsafe_allow_html=True)
    demos = demo_sets(DATA, EXTRA_INPUT)
    source = st.radio("Откуда брать данные", ["Загрузить свои файлы", "Готовый пример"], horizontal=True,
                      index=1 if demos else 0, label_visibility="collapsed")
    if source == "Готовый пример":
        if not demos:
            st.warning("Примеров не найдено: загрузите свои файлы.")
            return None
        return demos[st.selectbox("Набор данных", list(demos))]
    return _upload_folder()


def _settings_step(scan: dict) -> dict:
    st.markdown('<div class="step">2. Настройки</div>', unsafe_allow_html=True)
    assays = scan["assays"]
    if assays:
        st.caption("Найденные тесты активности: " + ", ".join(f"`{a}` ({n})" for a, n in assays.items()))
    c1, c2 = st.columns([3, 2])
    bins = c1.text_area(
        "Категории активности (строка на тест: ТЕСТ=A: <50; B: 50-1000; ...; значения в нМ)",
        suggest_bins(list(assays) or ["ic50"], DEFAULT_SPEC), height=110, key=f"bins-{','.join(assays)}",
        help="Границы: нижняя включительно, верхняя нет. Единицы можно писать явно: 'A: <0.1 uM'.")
    markush = c2.radio("Вариант формулы для пункта 1", list(VARIANTS), index=1, horizontal=True,
                       format_func=VARIANTS.get,
                       help="Узкая: только группы из примеров. Широкая: обобщение до классов заместителей.")
    target = c2.text_input("Мишень (для пунктов о способе лечения)", placeholder="например, USP1")
    disease = c2.text_input("Заболевание", placeholder="например, рак")
    with st.expander("Дополнительно"):
        a1, a2 = st.columns(2)
        numbering = a1.selectbox("Нумерация соединений", ["source", "synthesis", "series"],
                                 format_func={"source": "как в исходных файлах", "synthesis": "по порядку синтеза",
                                              "series": "по сериям"}.get)
        scope = a2.checkbox("Scope Engine: карта и кривая объёма формулы (медленнее)", False)
        novelty = a2.checkbox("Радар новизны (офлайн SureChEMBL)", True)
        accept = a1.checkbox("Принимать единственного кандидата из очереди ручной проверки", False)
        from patentgen.llm import env_configured
        llm_ok = env_configured()
        use_llm = a1.checkbox(
            "LLM: Claude → ChatGPT → Яндекс (разбор текста, имена)",
            value=llm_ok, disabled=not llm_ok,
            help="Нужны ключи в .env. Основной — Claude; если не отвечает — ChatGPT; затем Яндекс.")
        polish = a2.checkbox("Перефразировать связующие абзацы (нужен LLM)", False, disabled=not use_llm)
    return {"bins": bins, "markush": markush, "numbering": numbering, "target": target, "disease": disease,
            "scope": scope, "novelty": novelty, "accept": accept, "llm": use_llm, "polish": polish}


# Total time the web UI may wait for LLM answers in one run (env PATENTGEN_LLM_BUDGET_S overrides, 0 = no limit).
# After it the run goes on without the LLM for the remaining blocks, so the page never hangs on a large input.
UI_LLM_BUDGET_S = 240.0


def _run(folder: Path, opts: dict) -> RunResult:
    old = st.session_state.get("out_dir")
    if old:
        shutil.rmtree(old, ignore_errors=True)
    out = Path(tempfile.mkdtemp(prefix="patentgen-out-"))
    st.session_state["out_dir"] = str(out)
    lines = [b for b in opts["bins"].splitlines() if b.strip()]
    bins = parse_bins(lines) if lines else []
    with st.status("Готовлю заявку...", expanded=True) as status:
        seen: set[str] = set()

        def log(line: str) -> None:
            tag = stage_of(line)
            if tag and tag not in seen:
                seen.add(tag)
                status.write(f"✓ {STAGES.get(tag, tag)}")
                status.update(label=STAGES.get(tag, tag) + "...")

        llm = None
        if opts.get("llm"):
            from patentgen.llm import client_from_env

            def on_call(n: int, elapsed: float) -> None:  # without this the label is frozen during LLM ingest
                status.update(label=f"Разбираю текст через LLM: запрос {n}, прошло {elapsed:.0f} с...")

            llm = client_from_env(cache_dir=os.environ.get("PATENTGEN_CACHE", ".cache"),
                                  budget_s=UI_LLM_BUDGET_S, on_call=on_call)
        res = run(folder, out, bins=bins, markush=opts["markush"], numbering=opts["numbering"],
                  accept_suggestions=opts["accept"], target=opts["target"] or None,
                  disease=opts["disease"] or None, scope=opts["scope"], novelty=opts["novelty"],
                  llm=llm, polish=bool(opts.get("polish") and llm is not None), log=log)
        status.update(label="Готово", state="complete", expanded=False)
    return res


# --------------------------------------------------------------------------------------------- results
def _mol_grid(res: RunResult, limit: int = 24):
    from rdkit import Chem
    from rdkit.Chem import Draw

    comps = [c for c in res.draft.compounds if c.smiles][:limit]
    mols = [Chem.MolFromSmiles(c.smiles) for c in comps]
    keep = [(m, c) for m, c in zip(mols, comps) if m is not None]
    if not keep:
        return None
    return Draw.MolsToGridImage([m for m, _ in keep], molsPerRow=6, subImgSize=(230, 190),
                                legends=[f"№ {c.patent_number or c.id}" for _, c in keep])


def _core_image(smarts: str, res: RunResult):
    """The core highlighted on the first example that contains it (a bare SMARTS query draws poorly)."""
    from rdkit import Chem
    from rdkit.Chem import Draw

    core = Chem.MolFromSmarts(smarts)
    if core is None:
        return None, None
    for c in res.draft.compounds:
        mol = Chem.MolFromSmiles(c.smiles) if c.smiles else None
        match = mol.GetSubstructMatch(core) if mol is not None else ()
        if match:
            bonds = [b.GetIdx() for b in mol.GetBonds()
                     if b.GetBeginAtomIdx() in match and b.GetEndAtomIdx() in match]
            img = Draw.MolToImage(mol, size=(520, 360), highlightAtoms=list(match), highlightBonds=bonds)
            return img, c.patent_number or c.id
    return None, None


def _kpis(res: RunResult) -> None:
    errors = sum(1 for i in res.issues if i.severity == "error")
    warnings = sum(1 for i in res.issues if i.severity == "warning")
    rt = res.report.get("redteam", {}).get("counts", {})
    cols = st.columns(5)
    cols[0].metric("Соединений", len(res.draft.compounds))
    if res.variants is not None:
        m = res.variants.metrics[res.variant]
        cols[1].metric("Покрытие формулой", f"{m.n_covered}/{m.n_input}",
                       help=f"Сколько примеров попадают под формулу пункта 1 ({VARIANTS.get(res.variant)} вариант)")
    else:
        cols[1].metric("Покрытие формулой", "—")
    cols[2].metric("Пунктов формулы", len(res.draft.claims))
    cols[3].metric("Возражений эксперта", sum(rt.values()) if rt else 0,
                   help=f"высокие {rt.get('high', 0)}, средние {rt.get('medium', 0)}, низкие {rt.get('low', 0)}")
    cols[4].metric("Ошибок / предупреждений", f"{errors} / {warnings}")
    if res.unmatched:
        st.warning(f"{res.unmatched} записей не удалось связать с соединениями: см. вкладку «Данные».")


def _tab_overview(res: RunResult) -> None:
    img = _mol_grid(res)
    if img is not None:
        st.subheader("Соединения-примеры")
        st.image(img)
    if res.variants is not None:
        spec = res.variants.specs[res.variant]
        c1, c2 = st.columns([1, 1])
        with c1:
            st.subheader("Ядро формулы Маркуша")
            core, num = _core_image(spec.core_smarts, res)
            if core is not None:
                st.image(core, caption=f"Ядро подсвечено на примере № {num}")
            with st.expander("SMARTS ядра"):
                st.code(spec.core_smarts, language="text")
        with c2:
            st.subheader("Заместители")
            for name, text in spec.glossary.items():
                st.markdown(f"**{name}**: {text}")


def _tab_claims(res: RunResult) -> None:
    claims = res.outputs.get("claims")
    tree = res.outputs.get("claims_tree")
    c1, c2 = st.columns([3, 2])
    with c1:
        st.subheader("Формула изобретения")
        st.text(claims.read_text("utf-8") if claims and claims.exists() else "(нет)")
    with c2:
        if tree and tree.exists():
            st.subheader("Зависимости пунктов")
            st.image(str(tree))
    st.subheader("Разделы описания")
    for key, title in (("SUMMARY", "Раскрытие изобретения"), ("DETAILED DESCRIPTION", "Подробное описание"),
                       ("EXAMPLES", "Примеры")):
        with st.expander(title):
            st.text(res.draft.sections.get(key, "(пусто)"))


def _tab_markush(res: RunResult) -> None:
    if res.variants is None:
        st.warning("Для этой серии формулу Маркуша построить не удалось.")
        return
    rows = [{"вариант": VARIANTS.get(k, k), "покрыто примеров": f"{m.n_covered}/{m.n_input}",
             "покрытие, %": round(100 * m.coverage), "оценка числа соединений": m.est_compounds,
             "классов заместителей": m.n_classes, "подкреплено примерами": f"{m.n_supported}/{m.n_classes}",
             "слабые классы": "; ".join(m.weak_classes)} for k, m in res.variants.metrics.items()]
    st.dataframe(pd.DataFrame(rows), hide_index=True, width="stretch")
    st.caption("Узкая формула надёжнее, широкая защищает больше, но требует больше примеров в поддержку.")
    with st.expander("Пояснение и полная таблица сравнения"):
        st.text(res.variants.summary)
        st.dataframe(res.variants.comparison, width="stretch")


def _tab_sar(res: RunResult) -> None:
    path = res.outputs.get("activity")
    sar = res.outputs.get("sar_table")
    fw = res.outputs.get("free_wilson")
    pairs = res.report.get("cliffs", {}).get("pairs", [])
    nov = res.report.get("novelty")
    if path and path.exists():
        st.subheader("Категории активности")
        st.dataframe(pd.read_csv(path, header=[0, 1], index_col=0), width="stretch")
    if sar and sar.exists():
        st.subheader("Лестница SAR")
        st.dataframe(pd.read_csv(sar), hide_index=True, width="stretch")
    if fw and fw.exists():
        st.subheader("Вклады заместителей (Free-Wilson)")
        st.dataframe(pd.read_csv(fw), hide_index=True, width="stretch")
        st.caption(f"Единицы pIC50, плюс = активнее. r² = {res.report.get('free_wilson', {}).get('r2')}; "
                   "подсказка для ранжирования, а не предсказательная модель.")
    if pairs:
        st.subheader("Обрывы активности")
        st.dataframe(pd.DataFrame(pairs), hide_index=True, width="stretch")
        st.caption("Почти одинаковые примеры с сильно разной активностью: эти позиции не обобщать.")
    if nov:
        st.subheader("Радар новизны (офлайн)")
        if nov.get("status") == "ok":
            c = st.columns(3)
            c[0].metric("Каркасов проверено", nov.get("n", 0))
            c[1].metric("Каркас уже встречается", nov.get("scaffold_known", 0))
            c[2].metric("Со структурными алертами", nov.get("with_alerts", 0))
        else:
            st.info(f"Не выполнено: {nov.get('reason') or nov.get('status')}")
        st.caption("Поиск каркасов по фильтру SureChEMBL. Подсказка для патентного поиска, а не заключение о новизне.")
    if not any([path and path.exists(), sar and sar.exists(), pairs, nov]):
        st.info("Укажите категории активности в настройках, чтобы получить SAR и обрывы активности.")


def _demote_headings(md: str) -> str:
    """Report headings (# .. ###) become small (#### ..) so they do not outgrow the page."""
    return re.sub(r"^(#{1,3}) ", lambda m: "#" * (len(m.group(1)) + 3) + " ", md, flags=re.M)


def _tab_checks(res: RunResult) -> None:
    md = res.outputs.get("examiner_objections")
    if md and md.exists():
        st.subheader("Возражения эксперта")
        st.caption("Что, скорее всего, спросит патентный эксперт, и как подготовиться. Подсказка для патентоведа.")
        st.markdown(_demote_headings(md.read_text("utf-8")))
    st.subheader("Замечания валидаторов")
    issues = pd.DataFrame([{"уровень": SEVERITY.get(i.severity, i.severity), "код": i.code, "сообщение": i.message,
                            "ссылки": ", ".join(i.refs)} for i in res.issues])
    if issues.empty:
        st.success("Замечаний нет.")
    else:
        levels = st.multiselect("Показывать", list(SEVERITY.values()), default=["ошибка", "предупреждение"])
        st.dataframe(issues[issues["уровень"].isin(levels)], hide_index=True, width="stretch")


def _tab_data(res: RunResult) -> None:
    st.subheader("Прочитанные файлы")
    st.dataframe(pd.DataFrame([{"файл": k, "тип": v} for k, v in res.report.get("files", {}).items()]),
                 hide_index=True, width="stretch")
    st.subheader("Реестр соединений")
    st.dataframe(pd.DataFrame([{"номер": c.patent_number, "id": c.id, "SMILES": c.smiles,
                                "коды": ", ".join(c.source_codes), "названия": ", ".join(c.names)}
                               for c in res.draft.compounds]), hide_index=True, width="stretch")
    queue = res.report.get("registry", {}).get("review_queue", [])
    st.subheader(f"Очередь ручной проверки ({len(queue)})")
    if queue:
        st.dataframe(pd.DataFrame(queue), hide_index=True, width="stretch")
        st.caption("Записи, которые не удалось однозначно связать с соединением. Исправьте исходный файл или "
                   "включите «Принимать единственного кандидата» в дополнительных настройках.")
    else:
        st.success("Все записи связаны с соединениями.")


def _tab_scope(res: RunResult) -> None:
    if "scope_map" not in res.outputs:
        st.info("Включите «Scope Engine» в дополнительных настройках и запустите ещё раз.")
        return
    c1, c2 = st.columns(2)
    c1.image(str(res.outputs["scope_map"]), caption="Карта: примеры и пространство под формулой")
    c2.image(str(res.outputs["scope_curve"]), caption="Кривая: объём формулы против надёжности")
    with st.expander("Числа"):
        st.json(res.report.get("scope", {}))
    st.caption("Внутренняя эвристика для выбора объёма формулы, не юридическая оценка.")


def _tab_export(res: RunResult) -> None:
    st.download_button("⬇ Скачать всё одним ZIP", zip_outputs(res.outputs), file_name="patentgen_results.zip",
                       mime="application/zip", type="primary")
    st.write("")
    for key, title in OUTPUT_TITLES.items():
        p = res.outputs.get(key)
        if p and Path(p).exists():
            st.download_button(f"{title}: {Path(p).name}", Path(p).read_bytes(), file_name=Path(p).name,
                               key=f"dl-{key}")


def _show(res: RunResult) -> None:
    st.markdown('<div class="step">3. Результат</div>', unsafe_allow_html=True)
    _kpis(res)
    tabs = st.tabs(["Обзор", "Формула и текст", "Маркуш", "SAR и активность", "Проверки и эксперт", "Данные",
                    "Scope", "Скачать"])
    for tab, fn in zip(tabs, (_tab_overview, _tab_claims, _tab_markush, _tab_sar, _tab_checks, _tab_data,
                              _tab_scope, _tab_export)):
        with tab:
            fn(res)


def _sidebar() -> None:
    with st.sidebar:
        st.markdown("### Как пользоваться")
        st.markdown(
            "1. Выберите готовый пример или загрузите свои файлы: структуры (SDF), активность (CSV/XLSX), "
            "методики синтеза и биопротоколы.\n"
            "2. Проверьте категории активности: они уже подставлены по найденным тестам.\n"
            "3. Нажмите **Сформировать заявку**.\n"
            "4. Смотрите результат во вкладках и скачайте всё одним ZIP.")
        st.markdown("### Что получится")
        st.markdown("- формула изобретения (3 варианта объёма)\n- таблица SAR и категории активности\n"
                    "- черновик заявки в DOCX\n- возражения эксперта и замечания валидаторов")
        st.caption("Расчёты идут локально. Если включён LLM, промпты уходят в Claude / ChatGPT / Яндекс по цепочке.")


def main() -> None:
    st.set_page_config(page_title="BioSborka: патентная заявка", page_icon="🧪", layout="wide")
    st.markdown(CSS, unsafe_allow_html=True)
    st.markdown('<div class="hero"><h1>🧪 BioSborka: черновик патентной заявки</h1>'
                '<p>Из структур, активностей и методик: формула Маркуша, формула изобретения, SAR, '
                'черновик DOCX и возражения эксперта.</p></div>', unsafe_allow_html=True)
    _sidebar()

    folder = _data_step()
    if folder is None:
        st.info("Загрузите файлы или выберите пример, чтобы продолжить.")
        return
    try:
        scan = _prescan(str(folder), _stamp(folder))
    except Exception as exc:  # noqa: BLE001 - show the failure instead of a stack trace page
        st.error(f"Не удалось прочитать данные: {type(exc).__name__}: {exc}")
        return
    st.caption(f"Найдено: файлов {len(scan['files'])}, соединений {scan['compounds']}, методик синтеза "
               f"{scan['syntheses']}, протоколов {scan['protocols']}, значений активности {scan['results']}.")
    if not scan["compounds"]:
        st.warning("В данных нет структур: добавьте SDF-файл.")

    opts = _settings_step(scan)
    if st.button("Сформировать заявку", type="primary", disabled=not scan["compounds"]):
        try:
            st.session_state["result"] = _run(folder, opts)
            st.session_state["result_for"] = str(folder)
        except Exception as exc:  # noqa: BLE001
            st.session_state.pop("result", None)
            st.error(f"Прогон упал: {type(exc).__name__}: {exc}")
    res = st.session_state.get("result")
    if res is not None and st.session_state.get("result_for") == str(folder):
        _show(res)


main()
