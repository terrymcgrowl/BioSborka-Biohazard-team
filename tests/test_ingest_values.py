"""A2: parsing of measurement cells into (relation, value, unit)."""
import pytest

from patentgen.ingest.values import detect_decimal_comma, parse_value


@pytest.mark.parametrize("cell,rel,val,vmax,unit", [
    (">10 uM", ">", 10, None, "uM"),
    (">10 µM", ">", 10, None, "uM"),
    ("< 0.5", "<", 0.5, None, "nM"),            # unit comes from the column default
    ("12", "=", 12, None, "nM"),
    ("12.5 nM", "=", 12.5, None, "nM"),
    ("12 +- 3", "=", 12, None, "nM"),
    ("12 ± 3", "=", 12, None, "nM"),
    ("12 +/- 3 uM", "=", 12, None, "uM"),
    ("50-1000", "range", 50, 1000, "nM"),
    ("50–1000 nM", "range", 50, 1000, "nM"),
    ("1.2E-3", "=", 0.0012, None, "nM"),
    ("1,234.5", "=", 1234.5, None, "nM"),
    ("1,000", "=", 1000, None, "nM"),            # thousands separator unless the table uses decimal commas
    ("~10", "=", 10, None, "nM"),
])
def test_numeric_cells(cell, rel, val, vmax, unit):
    p = parse_value(cell, default_unit="nM")
    assert (p.kind, p.relation, p.value, p.value_max, p.unit) == ("value", rel, val, vmax, unit)
    assert p.raw == cell.strip()


@pytest.mark.parametrize("cell", ["ND", "n.d.", "N/D", "nd", "NT", "n/a", "not determined", "—", "-", "Not tested"])
def test_not_determined(cell):
    p = parse_value(cell)
    assert p.kind == "nd" and p.value is None and p.raw == cell.strip()


@pytest.mark.parametrize("cell", ["", "   ", None])
def test_blank(cell):
    assert parse_value(cell).kind == "blank"


def test_decimal_comma_only_when_table_uses_it():
    assert parse_value("0,5", decimal_comma=True).value == 0.5
    assert parse_value("1,5", decimal_comma=False).kind == "unparsed"  # neither thousands nor declared decimal comma
    assert detect_decimal_comma(["0,5", "12", "3,25"]) is True
    assert detect_decimal_comma(["1,000", "12", "2,500"]) is False


def test_ge_le_are_approximated_with_a_note():
    p = parse_value("≥10", default_unit="nM")
    assert (p.relation, p.value) == (">", 10) and "ge_approximated" in p.notes
    p = parse_value("<=5")
    assert (p.relation, p.value) == ("<", 5) and "le_approximated" in p.notes


def test_replicates_and_sd_notes():
    p = parse_value("12 ± 3 (n=3)", default_unit="nM")
    assert (p.value, p.n_replicates) == (12, 3) and "sd_dropped" in p.notes


def test_percent_unit():
    p = parse_value("45%")
    assert (p.value, p.unit) == (45, "%")


def test_class_letter_and_junk_are_never_guessed():
    p = parse_value("B")
    assert p.kind == "class" and p.value is None and p.raw == "B"
    p = parse_value("inactive")
    assert p.kind == "unparsed" and p.value is None and p.raw == "inactive"
    assert parse_value("12 apples").kind == "unparsed"
