"""K7: benchmark metrics on set01/clean and the naive-baseline scorer with a scripted LLM."""
import json

from patentgen.llm import FakeProvider, LLMClient
from tools import benchmark as B


def test_pipeline_metrics_set01_clean():
    r = B.run_pipeline("set01", "clean")
    assert r["structures_found"] == 1.0 and r["link_accuracy"] == 1.0 and r["numbering_gapless"] is True
    assert r["activity_accuracy"] == 1.0 and r["coverage_medium"] == 1.0 and r["val_errors"] == 0


def test_baseline_scoring(tmp_path):
    ans = {"compounds": [{"code": "CMP-001", "smiles": "", "activities": {"IC50": "24 nM"}},
                         {"code": "CMP-002", "activities": {"IC50": "99"}}]}  # one right, one wrong
    client = LLMClient(FakeProvider([json.dumps(ans)]), model="m", cache_dir=tmp_path)
    r = B.run_baseline("set02", "clean", client)
    assert r["n_compounds"] == 2 and r["activity_accuracy"] == 1 / 24
