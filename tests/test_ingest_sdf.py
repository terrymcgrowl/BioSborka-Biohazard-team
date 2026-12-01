"""A2: SDF ingest."""
from pathlib import Path

from rdkit import Chem

from patentgen.ingest.sdf import read_sdf


def _write(path: Path, items):
    w = Chem.SDWriter(str(path))
    for smi, title, props in items:
        m = Chem.MolFromSmiles(smi)
        m.SetProp("_Name", title)
        for k, v in props.items():
            m.SetProp(k, v)
        w.write(m)
    w.close()


def test_codes_names_and_canonical_structure(tmp_path):
    f = tmp_path / "mols.sdf"
    _write(f, [("OC1=CC=C(C=C1)NC(C)=O", "ISM-007", {"Name": "paracetamol", "Compound_code": "P-1", "Batch": "xx"}),
               ("CCOC(=O)c1cccn1C", "", {})])
    recs, issues = read_sdf(f, root=tmp_path)
    assert issues == []
    a, b = recs
    assert a.compound.smiles == "CC(=O)Nc1ccc(O)cc1"
    assert a.compound.inchikey.startswith("RZVAJINKPMORJF")  # paracetamol
    assert a.compound.source_codes == ["ISM-007", "P-1"] and a.compound.names == ["paracetamol"]
    assert a.props["Batch"] == "xx"  # every property is kept
    assert a.source.file == "mols.sdf" and a.source.location == "record 1"
    assert b.compound.source_codes == [] and b.source.location == "record 2"  # blank title: no code invented
    assert len({r.compound.id for r in recs}) == 2


def test_filename_like_title_is_not_a_code(tmp_path):
    f = tmp_path / "ISM mols.sdf"
    _write(f, [("CCO", "ISM mols.sdf", {}), ("CCC", "ISM mols.sdf", {})])
    recs, issues = read_sdf(f, root=tmp_path)
    assert all(r.compound.source_codes == [] for r in recs)
    assert [i.code for i in issues] == ["sdf_title_not_a_code"]
    assert issues[0].severity == "info"


def test_unparsable_record_is_reported_and_skipped(tmp_path):
    f = tmp_path / "bad.sdf"
    _write(f, [("CCO", "A", {})])
    good = f.read_text()
    bad = good.replace("A\n", "B\n", 1).replace("  2  1  1  0", "  2  1  1  0")
    # pentavalent carbon: valid molfile syntax but fails sanitization
    bad = ("B\n  RDKit          2D\n\n  6  5  0  0  0  0  0  0  0  0999 V2000\n"
           + "    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n" * 6
           + "  1  2  1  0\n  1  3  1  0\n  1  4  1  0\n  1  5  1  0\n  1  6  1  0\nM  END\n$$$$\n")
    f.write_text(good + bad + good.replace("A\n", "C\n", 1))
    recs, issues = read_sdf(f, root=tmp_path)
    assert [r.compound.source_codes for r in recs] == [["A"], ["C"]]
    assert [(i.severity, i.code) for i in issues] == [("error", "sdf_unparsable")]
    assert "record 2" in issues[0].message and issues[0].refs == ["bad.sdf:record 2"]


def test_salt_is_flagged_not_merged(tmp_path):
    f = tmp_path / "salt.sdf"
    _write(f, [("CC(=O)Nc1ccc(O)cc1.Cl", "S1", {})])
    recs, issues = read_sdf(f, root=tmp_path)
    assert len(recs) == 1
    assert [i.code for i in issues] == ["sdf_multi_fragment"]


def test_activity_fields_in_sdf_become_assay_results(tmp_path):
    from patentgen.ingest.sdf import assay_results
    rec = "\n  RDKit\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0\nM  END\n"
    (tmp_path / "a.sdf").write_text(
        rec + ">  <Compound_No>  (1) \n7\n\n>  <USP1_IC50_nM>  (1) \n18.7\n\n>  <USP1_IC50_Category>  (1) \nA\n\n"
        ">  <MDA_IC50_Category>  (1) \nB\n\n>  <MW>  (1) \n16\n\n$$$$\n")
    recs, _ = read_sdf(tmp_path / "a.sdf")
    res, issues = assay_results(recs)
    by = {r.assay_id: r for r in res}
    assert set(by) == {"usp1_ic50", "mda_ic50"} and not issues
    assert by["usp1_ic50"].value == 18.7 and by["usp1_ic50"].unit == "nM" and by["usp1_ic50"].compound_ref == "7"
    assert by["mda_ic50"].category == "B" and by["mda_ic50"].value is None
