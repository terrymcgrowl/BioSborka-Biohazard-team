"""A4: numeric results -> user-defined activity categories (units, replicates, qualifiers, no guessing)."""
import pytest

from patentgen.bio.binning import bin_results, legend_text, parse_bins_spec
from patentgen.models import ActivityBin, AssayResult, Source

SRC = Source(file="t.csv", location="B2")


def R(value, unit="nM", rel="=", comp="c1", assay="a", vmax=None, raw=None, n=None, category=None):
    return AssayResult(compound_id=comp, assay_id=assay, value=value, unit=unit, relation=rel, value_max=vmax,
                       raw=raw, n_replicates=n, category=category, source=SRC)


def ABC(assay="a"):  # A: <100 nM, B: 100-1000 nM, C: >1000 nM
    return [ActivityBin(label="A", max=100, assay_id=assay), ActivityBin(label="B", min=100, max=1000, assay_id=assay),
            ActivityBin(label="C", min=1000, assay_id=assay)]


def cat(res, comp="c1", assay="a"):
    return res.category(comp, assay)


# ------------------------------------------------------------------ boundaries and units
@pytest.mark.parametrize("v,exp", [(0.5, "A"), (99.9, "A"), (100, "B"), (999.99, "B"), (1000, "C"), (1e6, "C")])
def test_boundaries_lower_inclusive_upper_exclusive(v, exp):
    assert cat(bin_results([R(v)], ABC())) == exp


@pytest.mark.parametrize("v,unit,exp", [(0.1, "uM", "B"), (1, "uM", "C"), (50, "pM", "A"), (0.0001, "mM", "B"),
                                        (0.09999, "uM", "A")])
def test_unit_mix_is_normalised_to_nM(v, unit, exp):
    assert cat(bin_results([R(v, unit)], ABC())) == exp


def test_bins_may_be_defined_in_other_units():
    bins = [ActivityBin(label="A", max=0.1, unit="uM", assay_id="a"), ActivityBin(label="B", min=0.1, unit="uM", assay_id="a")]
    assert cat(bin_results([R(99)], bins)) == "A" and cat(bin_results([R(100)], bins)) == "B"


def test_missing_or_unknown_unit_is_never_assumed():
    res = bin_results([R(50, None, comp="c1"), R(50, "mg/mL", comp="c2")], ABC())
    assert cat(res, "c1") == "unclassified" and cat(res, "c2") == "unclassified"
    assert sorted(i.code for i in res.issues) == ["unit_missing", "unit_unknown"]
    assert cat(bin_results([R(50, None)], ABC(), default_unit="nM")) == "A"  # only if the caller says so


# ------------------------------------------------------------------ qualifiers and ranges
@pytest.mark.parametrize("rel,v,unit,exp", [(">", 10, "uM", "C"), (">", 1000, "nM", "C"), ("<", 10, "nM", "A"),
                                            ("<", 100, "nM", "A")])
def test_qualifier_that_lies_inside_one_bin(rel, v, unit, exp):
    assert cat(bin_results([R(v, unit, rel)], ABC())) == exp


@pytest.mark.parametrize("rel,v", [(">", 500), ("<", 500), (">", 100), ("<", 1000)])
def test_qualifier_spanning_bins_is_unclassified_with_a_warning(rel, v):
    res = bin_results([R(v, "nM", rel)], ABC())
    assert cat(res) == "unclassified"
    assert [(i.severity, i.code) for i in res.issues] == [("warning", "qualifier_ambiguous")]


def test_range_results():
    patent = [ActivityBin(label="A", max=50, assay_id="a"), ActivityBin(label="B", min=50, max=1000, assay_id="a"),
              ActivityBin(label="C", min=1000, max=10000, assay_id="a"), ActivityBin(label="D", min=10000, assay_id="a")]
    assert cat(bin_results([R(50, rel="range", vmax=1000)], patent)) == "B"
    assert cat(bin_results([R(1000, rel="range", vmax=10000)], patent)) == "C"
    assert cat(bin_results([R(100, rel="range", vmax=900)], patent)) == "B"
    res = bin_results([R(40, rel="range", vmax=200)], patent)
    assert cat(res) == "unclassified" and res.issues[0].code == "range_spans_bins"


def test_several_qualifiers_are_intersected():
    assert cat(bin_results([R(1000, rel=">"), R(5000, rel=">")], ABC())) == "C"
    res = bin_results([R(5000, rel=">"), R(2000, rel="<")], ABC())
    assert cat(res) == "unclassified" and res.issues[0].code == "conflicting_results"


# ------------------------------------------------------------------ replicates
def test_replicates_use_the_geometric_mean_and_keep_n():
    res = bin_results([R(100), R(400)], ABC())  # geomean 200 -> B
    assert cat(res) == "B"
    cell = res.cells[("c1", "a")]
    assert (cell.value_nM, cell.n) == (pytest.approx(200), 2)
    assert cat(bin_results([R(10), R(1000)], ABC())) == "B"  # geomean is exactly 100: no float noise below the boundary
    res = bin_results([R(250, n=3)], ABC())
    assert res.cells[("c1", "a")].n == 3


def test_aggregation_method_is_configurable_and_nonpositive_values_are_refused():
    assert cat(bin_results([R(50), R(250)], ABC(), aggregate="mean")) == "B"      # mean 150
    assert cat(bin_results([R(50), R(250)], ABC())) == "B"                         # geomean 111.8
    assert cat(bin_results([R(10), R(310)], ABC(), aggregate="geomean")) == "A"   # geomean 55.7
    res = bin_results([R(0), R(50)], ABC())
    assert cat(res) == "unclassified" and res.issues[0].code == "geomean_nonpositive"


def test_point_conflicting_with_a_qualifier_is_not_resolved_silently():
    res = bin_results([R(50), R(10000, rel=">")], ABC())
    assert cat(res) == "unclassified" and res.issues[0].code == "qualifier_conflict"
    assert cat(bin_results([R(2000), R(1000, rel=">")], ABC())) == "C"  # consistent qualifier is simply redundant


# ------------------------------------------------------------------ missing data / published classes
def test_nd_and_missing_are_not_categories():
    res = bin_results([R(None, None, raw="ND"), R(5, comp="c2")], ABC())
    cell = res.cells[("c1", "a")]
    assert cell.category is None and cell.status == "nd" and cell.raw == "ND"
    assert res.table.loc["c1", ("a", "category")] is None or str(res.table.loc["c1", ("a", "category")]) in ("None", "nan")
    assert not any(i.severity == "error" for i in res.issues)


def test_published_class_label_is_passed_through_only_if_it_exists():
    res = bin_results([R(None, None, raw="B", category="B"), R(None, None, raw="Z", category="Z", comp="c2")], ABC())
    assert cat(res, "c1") == "B" and cat(res, "c2") == "unclassified"
    assert res.issues[0].code == "class_label_unknown"


def test_assay_without_bins_is_unclassified():
    res = bin_results([R(5, assay="other")], ABC())
    assert cat(res, assay="other") == "unclassified" and res.issues[0].code == "no_bins_for_assay"


# ------------------------------------------------------------------ table layout
def test_table_has_category_raw_value_and_warning_columns():
    rs = [R(50, comp="c1", raw="50 nM"), R(4000, "nM", ">", comp="c2", assay="a", raw=">4 uM"),
          R(7, comp="c1", assay="b")]
    res = bin_results(rs, ABC("a") + ABC("b"))
    t = res.table
    assert list(t.index) == ["c1", "c2"]
    assert [c for c in t.columns.get_level_values(1)[:5]] == ["category", "value_nM", "raw", "n", "warning"]
    assert t.loc["c1", ("a", "category")] == "A" and t.loc["c1", ("a", "raw")] == "50 nM"
    assert t.loc["c2", ("a", "category")] == "C" and t.loc["c1", ("b", "category")] == "A"
    assert str(t.loc["c2", ("b", "category")]) in ("None", "nan")  # c2 was not tested in assay b


def test_unlinked_results_are_keyed_by_reference_with_a_warning():
    r = AssayResult(compound_ref="CPD-9", assay_id="a", value=5, unit="nM", source=SRC)
    res = bin_results([r], ABC())
    assert cat(res, "CPD-9") == "A" and any(i.code == "unlinked_result" for i in res.issues)


# ------------------------------------------------------------------ bins validation, legend, spec
def test_bad_bins_are_rejected_or_flagged():
    with pytest.raises(ValueError, match="overlap"):
        bin_results([], [ActivityBin(label="A", max=200, assay_id="a"), ActivityBin(label="B", min=100, assay_id="a")])
    with pytest.raises(ValueError, match="duplicate"):
        bin_results([], [ActivityBin(label="A", max=50, assay_id="a"), ActivityBin(label="A", min=50, assay_id="a")])
    with pytest.raises(ValueError, match="unit"):
        bin_results([], [ActivityBin(label="A", max=50, unit="furlong", assay_id="a")])
    res = bin_results([R(150)], [ActivityBin(label="A", max=100, assay_id="a"), ActivityBin(label="C", min=200, assay_id="a")])
    assert any(i.code == "bins_gap" for i in res.issues) and cat(res) == "unclassified"


def test_legend_text():
    assert legend_text(ABC()) == "A: IC50 < 100 nM; B: 100 nM \u2264 IC50 < 1000 nM; C: IC50 \u2265 1000 nM"
    assert legend_text(ABC(), measure="Ki") .startswith("A: Ki < 100 nM")
    with pytest.raises(ValueError):
        legend_text(ABC("a") + ABC("b"))


def test_parse_bins_spec():
    bins = parse_bins_spec("A: <100; B: 100-1000; C: >1000", "usp1")
    assert [(b.label, b.min, b.max, b.unit, b.assay_id) for b in bins] == [
        ("A", None, 100, "nM", "usp1"), ("B", 100, 1000, "nM", "usp1"), ("C", 1000, None, "nM", "usp1")]
    bins = parse_bins_spec("A: <0.1 uM; B: >=0.1 uM", "x")
    assert [(b.min, b.max, b.unit) for b in bins] == [(None, 0.1, "uM"), (0.1, None, "uM")]
    with pytest.raises(ValueError):
        parse_bins_spec("A: roughly small", "x")


# ------------------------------------------------------------------ end to end on the A1 package
def test_patent_classes_are_reproduced_from_ingested_intervals():
    """set01 publishes classes A-D (0<A<50, 50<B<1000, 1000<C<10000, D>10000). Ingest turns them into intervals;
    binning with the same bins must give back exactly the published letters."""
    import json
    from pathlib import Path

    from patentgen.ingest import ingest_folder
    from patentgen.registry import build_from_ingest, opsin_available

    if not opsin_available():
        pytest.skip("OPSIN/Java not available")
    root = Path(__file__).resolve().parents[1] / "data" / "set01_wo2023083285" / "messy"
    gold = json.loads((root / "gold" / "mapping.json").read_text(encoding="utf-8"))
    classes = json.loads((root / "gold" / "activity_classes.json").read_text(encoding="utf-8"))["classes"]
    res = ingest_folder(root / "inputs")
    reg = build_from_ingest(res)
    from patentgen.registry import accept_candidates
    accept_candidates(reg)
    _, results = reg.attach(res.syntheses, res.results)
    patent_bins = parse_bins_spec("A: <50; B: 50-1000; C: 1000-10000; D: >=10000", "usp1_ic50") + \
        parse_bins_spec("A: <50; B: 50-1000; C: 1000-10000; D: >=10000", "mda_mb_436_ic50")
    out = bin_results(results, patent_bins)
    assert [i for i in out.issues if i.severity != "info"] == []
    n_of = {c.id: next(g["patent_number"] for g in gold["compounds"] if g["inchikey"] == c.inchikey)
            for c in reg.compounds}
    names = {"usp1_ic50": "USP1", "mda_mb_436_ic50": "MDA-MB-436"}
    checked = 0
    for (cid, assay), cell in out.cells.items():
        assert cell.category == classes[str(n_of[cid])][names[assay]], (cid, assay)
        checked += 1
    assert checked == 21
