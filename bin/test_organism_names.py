#!/usr/bin/env python3
"""Tests for organism_names.py. Run: python3 bin/test_organism_names.py"""
import os
import tempfile

from organism_names import annotate_names, norm_name, pick_equivalents, pick_names

ROWS = [
    ("6313", "Angiostrongylus cantonensis", "scientific name"),
    ("6313", "rat lungworm", "genbank common name"),
    ("3052499", "Orthohantavirus sinnombreense", "scientific name"),
    ("3052499", "Sin Nombre virus", "equivalent name"),
    ("729", "Parahaemophilus parainfluenzae", "scientific name"),
    ("729", "Haemophilus parainfluenzae", "equivalent name"),
    ("287", "Pseudomonas aeruginosa", "scientific name"),
    ("562", "Escherichia coli", "scientific name"),
    ("562", "E. coli", "common name"),
    ("286", "Pseudomonas", "scientific name"),
    ("286", "RNA similarity group I", "common name"),
]


def test_pick():
    assert norm_name("[Clostridium] innocuum") == norm_name("Clostridium innocuum")
    # a common name that only repeats the scientific one is no second form
    assert pick_names({"scientific name": ["Variola virus"], "common name": ["variola virus"]}) == ("Variola virus", "")
    # GenBank's choice wins over other common names
    assert pick_names({"scientific name": ["A b"], "common name": ["x"], "genbank common name": ["y"]}) == ("A b", "y")
    # a sheet name NCBI does not list for this taxid is not passed off as its common name
    assert pick_names({"scientific name": ["Orthobunyavirus oropoucheense"]}, "Western equine encephalitis virus")[1] == ""
    assert pick_names({}) == ("", "")


def test_equivalents():
    # every one, once, without repeats of the scientific name; lab labels last
    assert pick_equivalents({"scientific name": ["Rotavirus A"], "equivalent name": [
        "Rotavirus group A", "rotavirus a", "RV-A", "rv a", "HRV-A"]}) == ["RV-A", "HRV-A", "Rotavirus group A"]
    assert pick_equivalents({"scientific name": ["x"]}) == []


def test_annotate():
    sheet = {"6313": "Rat lungworm", "3052499": "Sin Nombre virus", "729": "Haemophilus parainfluenzae"}
    tree = [{"key": "286", "members": [{"key": "287", "members": [{"key": "287"}, {"key": "1279007"}]}]},
            {"key": "6313"}, {"key": "3052499"}, {"key": "729"}, {"key": "562"}]
    with tempfile.TemporaryDirectory() as d:
        with open(os.path.join(d, "names.dmp"), "w") as f:
            for t, n, c in ROWS:
                f.write(f"{t}\t|\t{n}\t|\t\t|\t{c}\t|\n")
        assert annotate_names(tree, d, sheet) == 7
    got = {n["key"]: (n.get("scientific_name"), n.get("common_name")) for n in tree[1:]}
    assert got == {
        "6313": ("Angiostrongylus cantonensis", "rat lungworm"),
        "3052499": ("Orthohantavirus sinnombreense", "Sin Nombre virus"),
        "729": ("Parahaemophilus parainfluenzae", None),  # an older scientific name, not a common one
        "562": ("Escherichia coli", None)}, got  # an abbreviation is not a common name
    assert "common_name" not in tree[0]  # nor is a lab group label
    sp = tree[0]["members"][0]
    assert sp["scientific_name"] == sp["members"][0]["scientific_name"] == "Pseudomonas aeruginosa"
    assert "scientific_name" not in sp["members"][1] and "common_name" not in sp["members"][0]
    assert tree[3]["equivalent_names"] == ["Haemophilus parainfluenzae"] and "equivalent_names" not in tree[4]
    # no taxdump: nothing changes
    for missing in (None, "", "/nonexistent"):
        t = [{"key": "562"}]
        assert annotate_names(t, missing) == 0 and t == [{"key": "562"}]


if __name__ == "__main__":
    test_pick()
    test_equivalents()
    test_annotate()
    print("organism_names: all tests passed")
