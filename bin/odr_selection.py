"""Which organisms the Organism Discovery Report (ODR, the PDF) lists.

This is the single source of truth for the PDF's main-table selection. It is
used by:

  * create_report.py  — builds the PDF / odr.txt / odr.xlsx
  * make_report.py    — tags every HTML-report record with ``In ODR`` so the
                        report's "PDF (ODR) view" toggle shows exactly the rows
                        the PDF shows

Moved verbatim out of create_report.py; keep this module free of
reportlab / matplotlib so make_report.py can import it cheaply.

Which ROWS the main table draws (odr_listed_rows — the PDF table loop in
create_report.create_combined_sample_table follows the same steps):
  * strains are first gathered per genus with get_qualifying_strains (below);
  * flat layout (--no_subkey, or every subkey == key): one row per strain;
  * species layout (default): per species (subkey) group, the strains that
    pass on their OWN TASS and are not the species-level record itself
    (key == subkey) are "visible" (subkey_display_rows). One visible strain
    is drawn alone in place of the species row; otherwise the species row is
    drawn, followed by every visible strain. A species-level record such as
    "Pseudomonas aeruginosa" (key 287 under subkey 287) is therefore never a
    row of its own: it is what the species row summarises.

A strain is a candidate when (get_qualifying_strains):
  1. its microbial category is reportable (should_include_strain): Primary
     always; Opportunistic / Potential / Commensal / Uncategorized only with
     the matching --show_* flag; on sterile sample types any annotated
     organism, AND
  2. it has >= min_reads reads, AND
  3. its TASS >= the sample's min_conf, or its parent species (subkey) group
     passes min_conf and is itself reportable (subkey promotion).

min_conf per sample comes from get_sample_min_conf: --min_conf, else the
thresholds-JSON best cutoff in the sample metadata, else a sample-type default.
"""
from body_site_normalization import normalize_body_site
from microbial_category import UNCATEGORIZED, normalize_category

ODR_SHOW_FLAGS = ("show_opportunistic", "show_potentials", "show_commensals", "show_unidentified")


def odr_categories(args):
    """Categories the PDF lists for these --show_* flags (Primary is always on)."""
    cats = ["Primary"]
    if getattr(args, "show_opportunistic", False):
        cats.append("Opportunistic")
    if getattr(args, "show_potentials", False):
        cats.append("Potential")
    if getattr(args, "show_commensals", False):
        cats.append("Commensal")
    if getattr(args, "show_unidentified", False):
        cats.append(UNCATEGORIZED)
    return cats

def get_all_strains(species_group):
    """Extract all strain-level members from a species group.

    Handles both the new 3-level hierarchy (toplevelkey → subkey groups → strains)
    and the legacy flat hierarchy (toplevelkey → strains) for backwards compatibility.

    Returns a flat list of strain dicts.
    """
    strains = []
    for member in species_group.get('members', []):
        if 'members' in member and member['members']:
            # New structure: member is a subkey group with nested strains
            strains.extend(member['members'])
        else:
            # Legacy flat structure: member is a strain directly
            strains.append(member)
    return strains

def get_subkey_groups(species_group):
    """Extract subkey-level groups from a species group.

    Returns the members list directly (each element is a subkey group with
    its own 'members' list of strains).  For legacy flat data, wraps strains
    into synthetic subkey groups.
    """
    members = species_group.get('members', [])
    if not members:
        return []
    # Check if this is the new nested structure
    if any('members' in m and m['members'] for m in members):
        return members
    # Legacy: wrap flat strains into subkey groups
    from collections import defaultdict
    by_subkey = defaultdict(list)
    for s in members:
        sk = str(s.get('subkey', s.get('key', 'unknown')))
        by_subkey[sk].append(s)
    groups = []
    for sk, strain_list in by_subkey.items():
        best = max(strain_list, key=lambda x: x.get('tass_score', 0))
        groups.append({
            'key': sk,
            'subkey': sk,
            'subkeyname': best.get('subkeyname', best.get('name', '')),
            'toplevelkey': best.get('toplevelkey', ''),
            'toplevelname': best.get('toplevelname', ''),
            'members': strain_list,
        })
    return groups

def get_qualifying_strains(species_group, args, min_conf, min_reads=1):
    """Return strains that qualify for display, including subkey-promoted strains.

    A strain qualifies if:
      1. It passes the confidence threshold on its own, OR
      2. Its parent subkey group passes the confidence threshold AND the strain
         belongs to an includable microbial category.

    This ensures that species-level aggregations (which may have a higher TASS
    than any single strain) can promote their strains into the report.
    """
    qualified = []
    seen = set()

    # Pass 1: strains that qualify on their own merit
    for strain in get_all_strains(species_group):
        if should_include_strain(strain, args) and has_min_reads(strain, min_reads):
            if passes_confidence_threshold(strain, min_conf):
                qualified.append(strain)
                seen.add(id(strain))

    # Pass 2: subkey promotion — include strains whose parent subkey group
    # passes the threshold even if the individual strain doesn't
    for sk_grp in get_subkey_groups(species_group):
        if not passes_confidence_threshold(sk_grp, min_conf):
            continue
        if not should_include_strain(sk_grp, args):
            continue
        for strain in sk_grp.get('members', []):
            if id(strain) in seen:
                continue
            if should_include_strain(strain, args) and has_min_reads(strain, min_reads):
                qualified.append(strain)
                seen.add(id(strain))

    return qualified

def canonical_category(microbial_category):
    """Standard category for a value read from a match_paths JSON."""
    return normalize_category(microbial_category)

def should_include_strain(strain, args, sampletype=None):
    category = canonical_category(strain.get('microbial_category'))
    # Resolve sample type from argument or from the strain's own data
    _st = sampletype or strain.get('sampletype') or strain.get('normalized_sample_site') or ''
    # For sterile sample types, anything listed from the pathogen sheet
    # (i.e. any annotated organism) should always be shown regardless of category
    if _st:
        normalized_st = normalize_body_site(str(_st).lower())
        if normalized_st == "sterile":
            is_annotated = strain.get('is_annotated', 'No')
            if is_annotated == 'Yes' or 'Primary' in category or 'sterile' in category.lower():
                return True
    if 'Primary' in category:
        return True
    if "Opportunistic" in category and args.show_opportunistic:
        return True
    if 'Potential' in category and args.show_potentials:
        return True
    if 'Commensal' in category and args.show_commensals:
        return True
    if category == UNCATEGORIZED and args.show_unidentified:
        return True
    return False

def passes_confidence_threshold(strain, threshold):
    tass_score = strain.get('tass_score', 0)
    return tass_score >= threshold

_SAMPLETYPE_CONF_MAP = {
    'sterile': 10,
    'blood':   10,
    'csf':     10,
    'stool':   50,
    'oral':    45,
    'nasal':   45,
    'skin':    55,
    'wound':   55,
    "vaginal": 50,
}

_DEFAULT_CONF = 50

def get_sample_min_conf(sample_name, species_groups, explicit_conf,
                        input_metadata=None):
    """Return ``(min_conf, source_label)`` for a sample.

    Resolution order:

    1. ``--min_conf`` CLI flag (user-provided, overrides everything).
    2. ``best_cutoffs`` from the per-sample metadata written by
       ``match_paths.py`` (derived from the thresholds JSON).
       We prefer the **toplevelkey** cutoff because the report groups
       organisms at that level.
    3. Hard-coded ``_SAMPLETYPE_CONF_MAP`` based on the body-site type.

    *source_label* is a human-readable string describing where the value
    came from (displayed in the report header).
    """
    # 1. Explicit CLI flag
    if explicit_conf is not None:
        return explicit_conf, "user-specified (--min_conf)"

    # 2. Best cutoff from thresholds JSON (via match_paths metadata)
    meta = (input_metadata or {}).get(sample_name, {})
    best_cutoffs = meta.get('best_cutoffs')
    if best_cutoffs:
        # Use the preferred granularity from match_paths (default: subkey),
        # then fall back through the remaining levels.
        _pref = meta.get('preferred_granularity', 'subkey')
        _fallback_order = [_pref] + [
            g for g in ("subkey", "key", "toplevelkey") if g != _pref
        ]
        for _level in _fallback_order:
            _lc = best_cutoffs.get(_level, {})
            _bt = _lc.get("best_threshold") if isinstance(_lc, dict) else None
            if _bt is not None:
                _src = meta.get('best_cutoffs_source', 'thresholds JSON')
                return float(_bt), f"derived from optimised thresholds ({', '.join(_src.split('|'))}, {_level})"

    # 3. Sampletype-based defaults
    raw_st = (species_groups[0].get('sampletype', '') if species_groups else '').strip()
    norm_st = normalize_body_site(raw_st.lower()) if raw_st else 'unknown'
    conf = _SAMPLETYPE_CONF_MAP.get(norm_st, _DEFAULT_CONF)
    return conf, f"default for sample type '{norm_st}'"

def _scale_tass_in_tree(nodes):
    """Recursively scale tass_score and pos_tass_score from 0–1 → 0–100 in
    the organism tree.  Only scales values currently ≤ 1.0 so the function is
    safe to call on already-scaled data."""
    for node in nodes:
        for field in ('tass_score', 'pos_tass_score'):
            v = node.get(field)
            if v is not None:
                fv = float(v)
                if fv <= 1.0:
                    node[field] = round(fv * 100, 4)
        _scale_tass_in_tree(node.get('members', []))

def has_min_reads(strain, min_reads=1):
    try:
        reads = float(strain.get("numreads", 0) or 0)
    except Exception:
        reads = 0
    return reads >= min_reads


def get_direct_qualifying_strains(species_group, args, min_conf, min_reads=1):
    """Return only strain members that pass the confidence threshold directly."""
    qualified = []
    for strain in get_all_strains(species_group):
        if not should_include_strain(strain, args):
            continue
        if not has_min_reads(strain, min_reads):
            continue
        if passes_confidence_threshold(strain, min_conf):
            qualified.append(strain)
    return qualified


def odr_use_subkey(species_groups, no_subkey=False):
    """Species (subkey) layout unless --no_subkey or every strain's subkey == key."""
    if no_subkey:
        return False
    return any(
        str(strain.get('subkey', strain.get('key', ''))) != str(strain.get('key', ''))
        for sg in species_groups
        for strain in get_all_strains(sg)
    )


def subkey_display_rows(sk_grp, args, min_conf, min_reads=1, max_members=None):
    """``(species_visible, visible_strains)`` for one species (subkey) group.

    species_visible: the species row itself passes (category, reads, TASS).
    visible_strains: strains passing on their OWN TASS, excluding the
    species-level record (key == subkey), TASS-descending, capped at max_members.
    """
    sk = str(sk_grp.get('subkey', sk_grp.get('key', 'unknown')))
    species_visible = (
        should_include_strain(sk_grp, args)
        and has_min_reads(sk_grp, min_reads)
        and passes_confidence_threshold(sk_grp, min_conf)
    )
    visible_strains = [
        strain for strain in get_direct_qualifying_strains(sk_grp, args, min_conf, min_reads=min_reads)
        if str(strain.get('key', '')) != sk
    ]
    visible_strains.sort(key=lambda s: s.get('tass_score', 0), reverse=True)
    if max_members is not None and max_members > 0:
        visible_strains = visible_strains[:max_members]
    return species_visible, visible_strains


def odr_listed_rows(species_groups, args, min_conf, use_subkey=True, max_members=None):
    """Every row the ODR main table draws for one sample, in table order:
    a list of ``("species", subkey_group)`` / ``("strain", strain)`` pairs.

    Mirrors create_report.py: the per-sample loop (get_qualifying_strains,
    TASS sort, max_members) and create_combined_sample_table's row emission.
    """
    rows = []
    for sg in species_groups:
        group_strains = get_qualifying_strains(sg, args, min_conf, min_reads=1)
        if not group_strains:
            continue
        group_strains.sort(key=lambda s: s.get('tass_score', 0), reverse=True)
        if max_members is not None and max_members > 0:
            group_strains = group_strains[:max_members]
        if not use_subkey:
            rows.extend(("strain", s) for s in group_strains)
            continue
        sk_groups = {}
        for sk_grp in get_subkey_groups(sg):
            sk_groups[str(sk_grp.get('subkey', sk_grp.get('key', 'unknown')))] = sk_grp
        emitted = set()
        for strain in group_strains:
            sk = str(strain.get('subkey', strain.get('key', 'unknown')))
            if sk in emitted:
                continue
            emitted.add(sk)
            sk_grp = sk_groups.get(sk)
            if sk_grp is None:
                continue
            species_visible, visible = subkey_display_rows(
                sk_grp, args, min_conf, min_reads=1, max_members=max_members)
            if not species_visible and not visible:
                continue
            if len(visible) == 1:
                rows.append(("strain", visible[0]))
            else:
                rows.append(("species", sk_grp))
                rows.extend(("strain", v) for v in visible)
    return rows
