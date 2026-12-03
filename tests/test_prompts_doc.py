"""docs/PROMPTS.md must show the prompts exactly as they are in the code."""
from tools.dump_prompts import main


def test_prompts_doc_is_up_to_date():
    assert main(["--check"]) == 0, "run: python tools/dump_prompts.py"
