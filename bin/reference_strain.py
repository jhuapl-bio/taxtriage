"""Name the strain behind a species-taxid reference.

Many RefSeq assemblies have no strain-level taxid, so NCBI files them under the
species taxid (GCF_000763245.3, P. aeruginosa CCBH4851 -> taxid 287). Their
strain row then carries the bare species name and looks like the parent of the
other strain rows. The FASTA description still names the strain; match_paths.py
stores it as `reference_strain` and the HTML report shows it after the name.
Display only: names, keys and scores are not changed.
"""
import re

_STRAIN_RE = re.compile(
    r"\b(?:strain|str\.|isolate)\s+(.+?)"
    r"(?=\s+(?:strain|isolate|chromosome|plasmid|contig|scaffold|segment|complete|genome|genomic|"
    r"whole|unplaced|unitig|DNA|RNA)\b|\s*[,;]|\s*$)",
    re.IGNORECASE,
)


def strain_from_description(description):
    """'P. aeruginosa strain CCBH4851 chromosome' -> 'CCBH4851' ('' when not named)."""
    m = _STRAIN_RE.search(str(description or ""))
    return m.group(1).strip() if m else ""


def annotate_reference_strains(strains, reference_hits):
    """Set `reference_strain` on strain nodes whose taxid IS their species taxid.

    Uses the strain named in the reference descriptions (most reads first; "+n"
    when the taxid pools n more strains). When none is named, falls back to the
    accession, but only if another strain of that species is present: a lone
    'Monkeypox virus' row needs no qualifier. Returns the number labelled.
    """
    strains = list(strains)
    by_key, per_species = {}, {}
    for acc, hit in reference_hits.items():
        by_key.setdefault(str(hit.get("key", "")), []).append((acc, hit))
    for s in strains:
        sk = str(s.get("subkey", s.get("key", "")))
        per_species[sk] = per_species.get(sk, 0) + 1

    n = 0
    for s in strains:
        key = str(s.get("key", ""))
        if not key or key != str(s.get("subkey", key)):
            continue
        hits = sorted(
            by_key.get(key, []),
            key=lambda ah: (float(ah[1].get("numreads", 0) or 0), float(ah[1].get("length", 0) or 0)),
            reverse=True,
        )
        names = list(dict.fromkeys(
            x for x in (strain_from_description(h.get("description")) for _, h in hits) if x))
        if names:
            label = names[0] + (f" +{len(names) - 1}" if len(names) > 1 else "")
        elif hits and per_species[key] > 1:
            label = str(hits[0][0])
        else:
            continue
        s["reference_strain"] = label
        n += 1
    return n
