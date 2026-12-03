"""render.translate: Russian lab notes -> patent English, accepted only with the same numbers."""
from patentgen import llm
from patentgen.models import AssayProtocol, Source, SynthesisRecord
from patentgen.render.translate import check_translation, translate_inputs

RU = "Смесь перемешивал при 100 °C 16 ч. Получил 82,10 г продукта, выход 53%. Na₂SO₄."
EN = "The mixture was stirred at 100 °C for 16 h. 82.10 g of the product was obtained, yield 53%. Na2SO4."


def test_check_translation_accepts_same_numbers_and_rejects_changes():
    assert check_translation(RU, EN) == []
    assert any("numbers" in p for p in check_translation(RU, EN.replace("82.10", "8.21")))
    assert any("Cyrillic" in p for p in check_translation(RU, EN + " выход"))


def test_translate_inputs_keeps_original_when_rejected(tmp_path):
    answers = {RU: EN, "Второй абзац 5 мл.": "Second paragraph 6 ml."}

    def respond(messages):
        para = messages[-1]["content"].split("\n\n", 1)[1]
        return answers.get(para, para)

    client = llm.LLMClient(llm.FakeProvider(respond), "fake", tmp_path / "cache")
    rec = SynthesisRecord(compound_id="c1", text=RU + "\n\nВторой абзац 5 мл.", source=Source(file="s.docx"))
    proto = AssayProtocol(id="a1", name="A1", text="Already English, 2 nM.", source=Source(file="b.txt"))
    syn, prot, issues, stats = translate_inputs([rec], [proto], client)
    assert syn[0].text == EN + "\n\nВторой абзац 5 мл."  # 2nd paragraph: number changed -> original kept
    assert prot[0] is proto and stats == {"translated": 1, "kept": 1}
    assert [i.code for i in issues] == ["TRANSLATION_REJECTED"]
    assert rec.text.startswith("Смесь")  # input not modified


def test_translate_without_client_is_identity():
    rec = SynthesisRecord(compound_id="c1", text=RU, source=Source(file="s.docx"))
    syn, _, issues, stats = translate_inputs([rec], [], None)
    assert syn[0].text == RU and not issues and stats == {"translated": 0, "kept": 0}
