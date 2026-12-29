#!/usr/bin/env python3
"""Scientific, common and equivalent names of each reported taxid, from NCBI names.dmp.

The pathogen sheet names some organisms by common name ("Rat lungworm") and
others by scientific name, and the report shows that name. match_paths.py stores
these on every node of its JSON (`scientific_name`, `common_name`, and the list
`equivalent_names`); the HTML report shows the other names under the first and can
switch between them.
Display only: `name`, keys and scores are not changed. A form NCBI does not have
is left out, never guessed (nor copied from a parent taxon).
"""
import os
import re

# Entries NCBI files as common names that are lab labels or abbreviations, not names:
# "CDC Enteric Group 75", "RNA similarity group I", "... oral taxon 193", "E. coli".
_NOT_A_NAME = re.compile(r'\b(?:group|taxon)\b|"|^[A-Z]\. ', re.IGNORECASE)


def norm_name(s):
    """Case, spacing and punctuation do not make a different name: '[Clostridium] innocuum'."""
    return re.sub(r"[^a-z0-9]+", "", str(s or "").lower())


def read_names(names_dmp, taxids):
    """{taxid: {name class: [names]}} for `taxids` only (names.dmp has millions of rows)."""
    out, want = {}, {str(t) for t in taxids}
    with open(names_dmp, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            tid = line.split("\t", 1)[0].strip()
            if tid not in want:
                continue
            p = [x.strip() for x in line.split("|")]
            if len(p) >= 4:
                out.setdefault(tid, {}).setdefault(p[3], []).append(p[1])
    return out


def pick_names(classes, sheet_name=""):
    """(scientific, common) from one taxid's name classes; '' when there is none.

    Common name: GenBank common name, else the pathogen sheet's virus name if NCBI
    lists it for this taxid, else NCBI's other common name. Since virus species got
    binomials ("Orthohantavirus sinnombreense"), NCBI files the everyday virus names
    under "equivalent name", which for other organisms holds older scientific names.
    Lab labels and abbreviations are skipped (_NOT_A_NAME).
    """
    sci = (classes.get("scientific name") or [""])[0]
    known = {norm_name(n) for c in ("equivalent name", "acronym", "genbank acronym") for n in classes.get(c, [])}
    sheet = [sheet_name] if "virus" in str(sheet_name).lower() and norm_name(sheet_name) in known else []
    for n in classes.get("genbank common name", []) + sheet + classes.get("common name", []):
        if norm_name(n) != norm_name(sci) and not _NOT_A_NAME.search(n):
            return sci, n
    return sci, ""


def pick_equivalents(classes):
    """All of NCBI's equivalent names, each once and without repeats of the scientific
    name. The report shows the first one, so lab labels (_NOT_A_NAME) go last."""
    seen, out = {norm_name(n) for n in classes.get("scientific name", [])}, []
    for n in sorted(classes.get("equivalent name", []), key=lambda n: bool(_NOT_A_NAME.search(n))):
        if norm_name(n) not in seen:
            seen.add(norm_name(n))
            out.append(n)
    return out


def lookup_names(taxdump, taxids, sheet_names=None):
    """{taxid: (scientific, common, [equivalent])}; {} when `taxdump` has no names.dmp."""
    path = os.path.join(str(taxdump or ""), "names.dmp")
    if not taxdump or not os.path.isfile(path):
        return {}
    sheet_names = sheet_names or {}
    return {t: (*pick_names(c, sheet_names.get(t, "")), pick_equivalents(c)) for t, c in read_names(path, taxids).items()}


def walk(nodes):
    for n in nodes or []:
        yield n
        yield from walk(n.get("members"))


def annotate_names(organisms, taxdump, sheet_names=None):
    """Set `scientific_name` / `common_name` / `equivalent_names` on every node (genus, species, strain) of the
    organism tree. Returns the number of nodes named."""
    nodes = list(walk(organisms))
    names = lookup_names(taxdump, {str(n.get("key", "")) for n in nodes}, sheet_names)
    count = 0
    for n in nodes:
        sci, com, equiv = names.get(str(n.get("key", "")), ("", "", []))
        if sci:
            n["scientific_name"] = sci
        if com:
            n["common_name"] = com
        if equiv:
            n["equivalent_names"] = equiv
        count += bool(sci or com or equiv)
    return count
