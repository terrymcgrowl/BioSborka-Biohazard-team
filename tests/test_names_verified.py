"""K6b: LLM names are accepted only after a round trip through the (mocked) converter gives the same structure."""
from patentgen.llm import FakeProvider, LLMClient
from patentgen.models import Compound
from patentgen.registry.names import name_compounds, verified_name


class Conv:
    table = {"ethanol": "CCO", "methanol": "CO"}

    def to_smiles(self, name):
        return self.table.get(name)


def client(tmp_path, answers):
    return LLMClient(FakeProvider(answers), model="m", cache_dir=tmp_path)


def test_accepts_matching_name(tmp_path):
    assert verified_name("OCC", client(tmp_path, ["ethanol\n"]), Conv()) == ("ethanol", None)


def test_rejects_wrong_or_unparsable_name(tmp_path):
    assert verified_name("OCC", client(tmp_path / "a", ["methanol"]), Conv())[0] is None
    assert "OPSIN" in verified_name("OCC", client(tmp_path / "b", ["ethyl alcoholz"]), Conv())[1]


def test_name_compounds_keeps_existing_and_warns(tmp_path):
    cs = [Compound(id="a", smiles="CCO"), Compound(id="b", smiles="CCN"), Compound(id="c", smiles="C", names=["methane"])]
    out, issues = name_compounds(cs, client(tmp_path, ["ethanol", "ethanamine"]), Conv())
    assert [c.names for c in out] == [["ethanol"], [], ["methane"]]
    assert [i.code for i in issues] == ["name_not_verified"]


def test_real_opsin_if_available(tmp_path):
    from patentgen.registry import opsin_available
    if not opsin_available():
        return
    assert verified_name("Clc1ccccn1", client(tmp_path, ["2-chloropyridine"]))[0] == "2-chloropyridine"
