#!/usr/bin/env python3
"""Tests for taxon_info.py. Run: python3 bin/test_taxon_info.py"""
import os
import tempfile

from taxon_info import annotate_taxon_info

HOST = ["562\t|\tbacteria,vertebrates\t|\n", "10244\t|\thuman,vertebrates\t|\n", "95341\t|\thuman,human  stool\t|\n"]
IMAGES = [
    "1\t|\timage:Escherichia coli\t|\thttp://www.ncbi.nlm.nih.gov/Taxonomy/taxi/images/4591\t|\t"
    "Public Domain (https://creativecommons.org/public-domain/)\t|\t\t|\tWikimedia Commons\t|\t\t|\t562 99\t|\n",
    "2\t|\timage:Bad\t|\tjavascript:alert(1)\t|\tCC\t|\t\t|\tx\t|\t\t|\t10244\t|\n",
]


def _dump(d, name, rows):
    with open(os.path.join(d, name), "w") as f:
        f.writelines(rows)


def test_annotate():
    tree = [{"key": "561", "subkey": "562", "members": [
        {"key": "562", "subkey": "562", "members": [{"key": "562", "subkey": "562"}, {"key": "83333", "subkey": "562"}]}]},
        {"key": "10244"}, {"key": "95341"}, {"key": "287"}]
    with tempfile.TemporaryDirectory() as d:
        _dump(d, "host.dmp", HOST)
        _dump(d, "images.dmp", IMAGES)
        assert annotate_taxon_info(tree, d) == (4, 3)
    genus, species = tree[0], tree[0]["members"][0]
    assert species["hosts"] == ["bacteria", "vertebrates"]
    assert tree[2]["hosts"] == ["human", "human stool"]
    # hosts are never taken from the species; a picture is, and says so
    strain = species["members"][1]
    assert "hosts" not in strain and strain["images"][0]["taxid"] == "562"
    assert strain["images"][0]["url"].startswith("https://www.ncbi.nlm.nih.gov/")
    # a genus does not take the picture of one of its species
    assert "images" not in genus and "hosts" not in genus
    assert "images" not in tree[1]  # not a web address
    assert tree[3] == {"key": "287"}


def test_no_files():
    """The files can be missing, and a run can have no taxdump."""
    with tempfile.TemporaryDirectory() as d:
        for missing in (None, "", "/nonexistent", d):
            t = [{"key": "562"}]
            assert annotate_taxon_info(t, missing) == (0, 0) and t == [{"key": "562"}]


if __name__ == "__main__":
    test_annotate()
    test_no_files()
    print("taxon_info: all tests passed")
