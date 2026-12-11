#!/usr/bin/env python3
"""
tass_profile.py -- EXPERIMENTAL: TASS feature profiles from labelled runs, and weight fitting on them.

!! EXPERIMENTAL !!  The file format, the fitting objective and the suggested weights can all change
between releases. Weights suggested here come from simulated (in-silico) or otherwise labelled data,
so they are only as good as how well that data stands in for your real samples. Check them on
real data before you rely on them, and keep the default thresholds JSON for routine use.

What it does
------------
A *profile* is one TSV row per organism node (strain / species / genus) of one sample, holding
every number TASS is built from (breadth, MinHash, gini, disparity, HMP, plasmid, score-power scale,
the gated and ungated MinHash replay, the adaptive-TASS context), the stored TASS score, coverage
and read counts, ANI neighbours, and a truth label (true / false / background / unknown).
Because the row carries the inputs, the TASS score can be re-computed for ANY weights without
re-running TaxTriage -- that is what `fit` and the Weight Lab do.

    extract   paths.json (+ truth)          -> <sample>.tass_profile.tsv (+ <sample>.tass_ani.tsv)
    fit       profiles                      -> suggested thresholds JSON (--thresholds_json format) + summary
    lab       profiles                      -> tass_weight_lab.html: sliders, expected TP/FP, export

Truth (pick one; a node is true when it, one of its descendants, or -- for strains -- its species
matches; genus nodes are true when any child is):
    --abundance  abundance.tsv          simulated community, accession or taxid + abundance (> 0 = true).
                                        This is what --generate_iss / NanoSim simulate from.
    --truth      truth.tsv              generic: a taxid or accession column, optional 'label' (true/false/
                                        background) or 'abundance' column. A Kraken2 report also works:
                                        species rows with >= --k2-min-reads clade reads are taken as true.
    --spikein-manifest m.tsv            spike-in series (*_spikein_manifest.tsv): the spiked organisms of
                                        this dataset are true; with --background-json (the no-spike control's
                                        paths.json) organisms of the matrix itself are labelled 'background'.
Rows without a label are 'unknown' and are never used for fitting.

Examples
--------
    tass_profile.py extract --json sample_ss_c1000_r1.paths.json --abundance sim/sample_001/abundance.tsv -o profiles/
    tass_profile.py extract --json-dir results/alignment --sim-dir results/simulation -o profiles/   # whole in-silico run
    tass_profile.py fit profiles/*.tass_profile.tsv --sampletype unknown --platform illumina -o suggested.json
    tass_profile.py lab profiles/*.tass_profile.tsv -o tass_weight_lab.html
"""
from __future__ import annotations

import argparse
import csv
import glob
import gzip
import json
import math
import os
import re
import sys
import time
from datetime import datetime, timezone

import numpy as np

FORMAT_VERSION = "tass_profile/0.1-experimental"
W_NAMES = ["breadth_weight", "minhash_weight", "gini_weight", "disparity_weight", "hmp_weight"]
LEVELS = ["key", "subkey", "toplevelkey"]                 # strain, species, genus
LEVEL_LABEL = {"key": "strain", "subkey": "species", "toplevelkey": "genus"}
ROLE_NONE, ROLE_WINNER, ROLE_LOSER, ROLE_SOLO = 0, 1, 2, 3
AD_TERMS = ("complexity", "ani", "sibling", "low_abundance", "rollup")
AD_COMPLEXITY_ONSET, AD_RICHNESS_SAT, AD_LOW_ABUNDANCE, AD_SIBLING_ONSET = 0.45, 12, 0.03, 0.25
HMP_NONE = 1.0 - (1.0 - 0.9986501019683699) ** 2      # TaxTriage's hmp_percentile when the site has no HMP data
HMP_SITES = {"stool", "nasal", "skin", "oral", "vaginal", "throat"}
LABELS = ("true", "false", "background", "unknown")
EXPERIMENTAL_NOTE = ("EXPERIMENTAL (tass_profile): weights and cutoffs fitted on labelled / simulated data; "
                     "check them on real samples before relying on them.")

# columns of a profile TSV, in order. The first block is what the Weight Lab needs to re-score.
COLS = ["sample", "node", "parent", "level", "taxid", "name", "label", "keep", "reads", "k2_reads",
        "b", "mhg", "mhu", "g", "d", "h", "ps", "sps",
        "cx", "ra", "cp", "comp", "spr", "amba", "nch", "act", "low", "sibon", "cxs", "cong",
        "tass", "tass_adaptive", "minhash_reduction", "coverage", "meandepth", "covered_bases", "length",
        "max_ani", "top_competitor", "domain", "truth_source"]


# ── small helpers ─────────────────────────────────────────────────────────────
def _f(rec, key, default=0.0):
    v = rec.get(key, default) if isinstance(rec, dict) else default
    try:
        v = float(v)
    except (TypeError, ValueError):
        return default
    return default if (v is None or math.isnan(v) or math.isinf(v)) else v


def _open(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def _clean_acc(a):
    return str(a).strip().split()[0] if a else ""


def _acc_base(a):
    return re.sub(r"\.\d+$", "", _clean_acc(a))


def _domain(tax):
    t = str(tax or "").lower()
    for k, v in (("viruses", "viral"), ("bacteria", "bacterial"), ("archaea", "archaeal"), ("fungi", "fungal"),
                 ("eukaryota", "parasite")):
        if k in t:
            return v
    return ""


def _complexity(reads):
    v = [max(0.0, float(x)) for x in reads]
    tot = sum(v)
    rel = [x / tot for x in v if tot > 0 and x > 0]
    n = len(rel)
    if n <= 1:
        return 0.0
    even = -sum(r * math.log(r) for r in rel) / math.log(n)
    return float(min(1.0, max(0.0, even * min(1.0, math.log1p(n) / math.log1p(AD_RICHNESS_SAT)))))


def norm_platform(p):
    p = str(p or "").lower()
    return "ont" if any(x in p for x in ("ont", "oxford", "nanopore", "pacbio")) else "illumina"


# ── truth ─────────────────────────────────────────────────────────────────────
class Truth:
    """Sets of true / background accessions and taxids."""

    def __init__(self, source=""):
        self.true_acc, self.true_tax = set(), set()
        self.bg_acc, self.bg_tax = set(), set()
        self.false_acc, self.false_tax = set(), set()
        self.source = source

    def empty(self):
        return not (self.true_acc or self.true_tax)

    def add(self, ident, label="true"):
        ident = str(ident).strip()
        if not ident or ident.lower() in ("nan", "none"):
            return
        is_tax = ident.isdigit()
        tgt = {"true": (self.true_tax, self.true_acc), "background": (self.bg_tax, self.bg_acc),
               "false": (self.false_tax, self.false_acc)}.get(label)
        if not tgt:
            return
        if is_tax:
            tgt[0].add(ident)
        else:
            tgt[1].add(_acc_base(ident))


def truth_from_table(path, k2_min_reads=10):
    """abundance.tsv / truth.tsv / Kraken2 report -> Truth."""
    t = Truth(os.path.basename(str(path)))
    with _open(path) as fh:
        lines = [ln.rstrip("\n") for ln in fh if ln.strip() and not ln.startswith("#")]
    if not lines:
        return t
    first = lines[0].split("\t")
    # Kraken2 report: pct, clade reads, direct reads, rank code, taxid, name
    if len(first) >= 6 and re.match(r"^\s*[\d.]+$", first[0]) and re.match(r"^[URDKPCOFGS]\d*$|^-$", first[3].strip()):
        for ln in lines:
            p = ln.split("\t")
            if len(p) >= 6 and p[3].strip().startswith("S") and _f({"r": p[1]}, "r") >= k2_min_reads:
                t.add(p[4].strip(), "true")
        t.source += f" (kraken2 report, species with >= {k2_min_reads} reads)"
        return t
    header = [c.strip().lower() for c in first]
    has_header = any(h in header for h in ("taxid", "tax_id", "accession", "label", "abundance", "truth"))
    rows = lines[1:] if has_header else lines
    if has_header:
        ci = {h: i for i, h in enumerate(header)}
        id_cols = [ci[c] for c in ("accession", "taxid", "tax_id", "id") if c in ci]
        lab_c = ci.get("label", ci.get("truth"))
        ab_c = ci.get("abundance", ci.get("relative_abundance"))
    else:  # bare: id <tab> [abundance|label]
        id_cols, lab_c, ab_c = [0], None, None
        if len(first) > 1:
            try:
                float(first[1]); ab_c = 1
            except ValueError:
                lab_c = 1
    for ln in rows:
        p = ln.split("\t")
        label = "true"
        if lab_c is not None and lab_c < len(p):
            v = p[lab_c].strip().lower()
            label = "true" if v in ("true", "1", "yes", "tp", "present", "spikein", "t") else \
                "background" if v in ("background", "bg") else "false" if v in ("false", "0", "no", "fp", "absent", "f") else "true"
        elif ab_c is not None and ab_c < len(p):
            label = "true" if _f({"a": p[ab_c]}, "a") > 0 else "false"
        for c in id_cols:
            if c < len(p):
                t.add(p[c], label)
    return t


def truth_from_spikein(manifest, dataset):
    """*_spikein_manifest.tsv row for this dataset -> Truth (spiked organisms true)."""
    t = Truth(f"{os.path.basename(str(manifest))}:{dataset}")
    with _open(manifest) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r.get("dataset_id") != dataset:
                continue
            for d in json.loads(r.get("spike_detail") or "[]"):
                t.add(d.get("accession"), "true")
                t.add(d.get("taxid"), "true")
                for k in (d.get("match_keys") or {}):
                    t.add(k, "true")
            t.spike_parent = r.get("parent_id")
    return t


# ── loading one paths.json into nodes ─────────────────────────────────────────
class Sample:
    def __init__(self, path, name=None):
        d = json.load(_open(path))
        md = d.get("metadata", {}) or {}
        self.path = str(path)
        self.meta = md
        self.name = name or md.get("sample_name") or os.path.basename(str(path)).split(".")[0]
        self.sampletype = str(md.get("sample_type") or "unknown").lower()
        self.platform = norm_platform(md.get("platform"))
        self.weights = md.get("weights", {}) or {}
        self.ungated = bool(md.get("ungated_minhash", False))
        self.adaptive = md.get("adaptive_tass") or None
        self.parent_id = md.get("parent_id") or ""
        self.nodes = []        # dicts
        for top in d.get("organisms", []) or []:
            ti = self._add(top, "toplevelkey", -1)
            for sub in top.get("members") or []:
                si = self._add(sub, "subkey", ti)
                for key in sub.get("members") or []:
                    self._add(key, "key", si)

    def _add(self, rec, level, parent):
        i = len(self.nodes)
        self.nodes.append(dict(rec=rec, level=level, parent=parent, children=[]))
        if parent >= 0:
            self.nodes[parent]["children"].append(i)
        return i

    # every accession / taxid at or under a node
    def leaf_ids(self, i, memo=None):
        memo = {} if memo is None else memo
        if i in memo:
            return memo[i]
        n = self.nodes[i]
        rec = n["rec"]
        acc = {_acc_base(a) for a in (rec.get("accessions") or []) if a}
        tax = {str(rec.get(k)) for k in ("key",) if rec.get(k) is not None} if n["level"] == "key" else set()
        tax.add(str(rec.get(n["level"]) or rec.get("key") or ""))
        for c in n["children"]:
            a2, t2 = self.leaf_ids(c, memo)
            acc |= a2
            tax |= t2
        memo[i] = (acc, tax)
        return memo[i]


def _own_taxid(n):
    rec = n["rec"]
    return str(rec.get(n["level"]) or rec.get("key") or rec.get("subkey") or rec.get("toplevelkey") or "")


def label_nodes(s, truth, background=None):
    """Per node: 'true' / 'false' / 'background' / 'unknown'."""
    n = len(s.nodes)
    if truth is None or truth.empty():
        return ["unknown"] * n
    memo = {}
    direct = [False] * n
    for i, nd in enumerate(s.nodes):
        acc = {_acc_base(a) for a in (nd["rec"].get("accessions") or []) if a}
        direct[i] = (_own_taxid(nd) in truth.true_tax) or bool(acc & truth.true_acc)
    lab = ["false"] * n
    for i, nd in enumerate(s.nodes):
        acc, tax = s.leaf_ids(i, memo)
        if (tax & truth.true_tax) or (acc & truth.true_acc):
            lab[i] = "true"                    # it, or something under it, was there
        elif nd["level"] == "key" and nd["parent"] >= 0 and direct[nd["parent"]]:
            lab[i] = "true"                    # a strain of a true species: which strain is an assignment question
        elif (tax & truth.bg_tax) or (acc & truth.bg_acc):
            lab[i] = "background"
    if background is not None:                 # organisms of the matrix itself (seen in the no-spike control)
        bg_tax = {_own_taxid(nd) for nd in background.nodes}
        for i, nd in enumerate(s.nodes):
            if lab[i] == "false" and _own_taxid(nd) in bg_tax:
                lab[i] = "background"
    return lab


# ── features + TASS replay (same as match_paths.py / optimize_mce.py) ─────────
def features(s):
    N = len(s.nodes)
    X = {k: np.zeros(N) for k in ("b", "g", "d", "h", "ps", "sps", "pre", "gate", "dom", "rns", "rcw")}
    role = np.zeros(N, int)
    for i, nd in enumerate(s.nodes):
        r = nd["rec"]
        X["b"][i] = _f(r, "breadth_log_score"); X["g"][i] = _f(r, "gini_coefficient")
        X["d"][i] = _f(r, "disparity"); X["h"][i] = _f(r, "hmp_percentile")
        X["ps"][i] = _f(r, "plasmid_score"); X["sps"][i] = _f(r, "score_power_scale", 1.0)
        X["pre"][i] = _f(r, "minhash_reduction_pre_gate")
        X["gate"][i] = _f({"g": r.get("minhash_coverage_gate_computed", r.get("minhash_coverage_gate", 1.0))}, "g", 1.0)
        X["dom"][i] = _f(r, "winner_dominance"); X["rns"][i] = _f(r, "rpm_norm_scale", 1.0)
        X["rcw"][i] = _f(r, "rpm_confidence_weight")
        if "winner_dominance" in r:
            role[i] = ROLE_WINNER
        elif "group_size_penalty" in r:
            role[i] = ROLE_LOSER
        elif "solo_exclusivity_boost" in r and _f(r, "rpm_share_in_group") == 1.0:
            role[i] = ROLE_SOLO

    def mh(gate):
        base = X["pre"] * gate
        conf = gate
        gap = np.maximum(0.0, conf - base)
        out = base.copy()
        w = role == ROLE_WINNER
        out[w] = np.minimum(conf[w], base[w] + gap[w] * X["dom"][w])
        l = role == ROLE_LOSER
        out[l] = base[l] * X["rns"][l]
        so = role == ROLE_SOLO
        out[so] = np.minimum(conf[so], base[so] + gap[so] * 0.9 * X["rcw"][so])
        return out
    X["mhg"] = mh(X["gate"])
    X["mhu"] = mh(np.ones(N))
    return X


def adaptive_context(s):
    """Per node context of TaxTriage's adaptive layer: audit block if present, else rebuilt (no ANI)."""
    N = len(s.nodes)
    lvl = np.array([LEVELS.index(n["level"]) for n in s.nodes], int)
    par = np.array([n["parent"] for n in s.nodes], int)
    nr = np.array([max(0.0, _f(n["rec"], "numreads")) for n in s.nodes])
    cx, ra, cp, spr, amb_ani = (np.zeros(N) for _ in range(5))
    nch = np.array([len(n["children"]) if n["level"] != "key" else 1 for n in s.nodes], float)
    comp = np.zeros(N, bool)
    act = np.ones(N, bool)
    max_ani = np.zeros(N)
    top_comp = [""] * N
    keys = np.where(lvl == 0)[0]
    by_sp = {}
    for i in keys:
        by_sp[par[i] if par[i] >= 0 else i] = by_sp.get(par[i] if par[i] >= 0 else i, 0.0) + nr[i]
    c = _complexity(by_sp.values())
    for L in range(3):
        rows = np.where(lvl == L)[0]
        if not len(rows):
            continue
        tot = nr[rows].sum()
        cx[rows] = c
        ra[rows] = nr[rows] / tot if tot > 0 else 0.0
        if L == 2:
            continue
        sp_id = np.where(par[rows] >= 0, par[rows], rows) if L == 0 else rows
        g_id = np.array([par[x] if x >= 0 else -1 for x in sp_id])
        for j, i in enumerate(rows):
            if g_id[j] < 0:
                continue
            sib = (g_id == g_id[j]) & (sp_id != sp_id[j])
            sr = nr[rows][sib].sum()
            spr[i] = sr / (sr + nr[i]) if (sr + nr[i]) > 0 else 0.0
    asrun = s.adaptive or {}
    terms = asrun.get("terms") or list(AD_TERMS)
    for i, n in enumerate(s.nodes):
        a = n["rec"].get("adaptive_tass")
        if not isinstance(a, dict):
            continue
        if a.get("status") != "applied":
            act[i] = False
            continue
        cx[i] = _f(a, "complexity", cx[i]); ra[i] = _f(a, "relative_abundance", ra[i])
        cp[i] = _f(a, "competitor_pressure"); spr[i] = _f(a, "sibling_pressure", spr[i])
        nch[i] = _f(a, "n_children", nch[i]); comp[i] = bool(a.get("competitors"))
        max_ani[i] = _f(a, "max_ani")
        if a.get("competitors"):
            top_comp[i] = str(a["competitors"][0].get("name") or a["competitors"][0].get("key"))
        amb = _f(a, "ambiguity")
        sib_part = 0.3 * spr[i] if "sibling" in terms else 0.0
        amb_ani[i] = max(0.0, (amb - sib_part) / 0.7) if "ani" in terms else 0.0
    if asrun and asrun.get("applied") is False:
        act[:] = False
    return dict(cx=cx, ra=ra, cp=cp, comp=comp, spr=spr, amba=amb_ani, nch=nch, act=act, lvl=lvl, par=par,
                max_ani=max_ani, top_comp=top_comp,
                low=ra < AD_LOW_ABUNDANCE, sibon=spr > AD_SIBLING_ONSET,
                cxs=np.where(cx > AD_COMPLEXITY_ONSET, (cx - AD_COMPLEXITY_ONSET) / (1 - AD_COMPLEXITY_ONSET), 0.0))


def score(P, A, X=None):
    """TASS (0-1) of every row for params P. A: dict of arrays (profile columns). Mirrors match_paths."""
    w = np.array([max(0.0, float(P["w"].get(k, 0.0))) for k in W_NAMES])
    w = w / (w.sum() or 1.0)
    mh = A["mhu"] if P.get("ungated") else A["mhg"]
    h = np.full(len(mh), HMP_NONE) if P.get("no_hmp") else A["h"]
    ad = P.get("adaptive") or {}
    on = bool(ad.get("on"))
    N = len(mh)
    if on:
        st, mp, rel = float(ad.get("strength", 1)), float(ad.get("max_penalty", 0.35)), float(ad.get("minhash_relief", 1))
        T = set(ad.get("terms") or AD_TERMS)
        amb = np.clip(0.7 * A["amba"] * ("ani" in T) + 0.3 * A["spr"] * ("sibling" in T), 0, 1)
        D = np.zeros((N, 3))      # breadth, minhash, gini
        if "complexity" in T:
            D[:, 1] += 0.14 * A["cxs"]; D[:, 2] += 0.08 * A["cxs"]
        if "ani" in T:
            o = A["comp"].astype(float)
            D[:, 1] += 0.40 * amb * o; D[:, 0] -= 0.14 * A["cp"] * o; D[:, 2] += 0.06 * amb * o
        if "sibling" in T:
            o = ((A["lvl"] == 0) & (A["sibon"] > 0)).astype(float)
            D[:, 1] += 0.10 * A["spr"] * o; D[:, 0] -= 0.05 * A["spr"] * o
        if "low_abundance" in T:
            o = (A["low"] > 0).astype(float)
            D[:, 1] += 0.06 * o; D[:, 2] += 0.04 * o
        if "rollup" in T:
            o = ((A["lvl"] != 0) & (A["nch"] >= 2)).astype(float)
            D[:, 0] += 0.08 * o; D[:, 2] += 0.04 * o; D[:, 1] -= 0.05 * o
        act = A["act"] > 0
        D[~act] = 0
        amb = np.where(act, amb, 0.0)
        W = np.tile(w, (N, 1))
        W[:, :3] = np.maximum(0.0, W[:, :3] + st * D)
        tot = W.sum(1, keepdims=True)
        W = np.where(tot > 1e-12, W / np.where(tot > 1e-12, tot, 1), w[None, :])
        s = W[:, 0] * A["b"] + W[:, 1] * mh + W[:, 2] * A["g"] + W[:, 3] * A["d"] + W[:, 4] * h
    else:
        s = w[0] * A["b"] + w[1] * mh + w[2] * A["g"] + w[3] * A["d"] + w[4] * h
    pbw, sp = float(P.get("pbw", 0)), float(P.get("sp", 1))
    if pbw > 0:
        s = s + pbw * A["ps"]
    if sp != 1 and sp > 0:
        s = np.power(np.clip(s, 0, 1), 1 - (1 - sp) * A["sps"])
    s = np.clip(s, 0, 1)
    if on and mp > 0 and st > 0:
        pen = np.clip(1 - mp * st * amb * (1 - rel * np.clip(mh, 0, 1)), 1 - mp, 1)
        s = np.clip(s * pen, 0, 1)
    # monotone roll-up floor: strain -> species -> genus
    for L in (0, 1):
        idx = np.where((A["lvl"] == L) & (A["pidx"] >= 0))[0]
        np.maximum.at(s, A["pidx"][idx], s[idx])
    return s


def params_from_weights(wd, adaptive=None):
    P = dict(w={k: float(wd.get(k, 0.0) or 0.0) for k in W_NAMES}, pbw=float(wd.get("plasmid_bonus_weight", 0) or 0),
             sp=float(wd.get("score_power", 1.0) or 1.0), ungated=bool(wd.get("ungated_minhash", False)))
    if wd.get("disparity_weight") is None and wd.get("disparity_score_weight") is not None:
        P["w"]["disparity_weight"] = float(wd["disparity_score_weight"])
    if adaptive:
        P["adaptive"] = dict(on=True, strength=adaptive.get("strength", 1.0), max_penalty=adaptive.get("max_penalty", 0.35),
                             minhash_relief=adaptive.get("minhash_relief", 1.0),
                             terms=adaptive.get("terms") if isinstance(adaptive.get("terms"), list)
                             else str(adaptive.get("terms") or "all").split(","))
        if P["adaptive"]["terms"] == ["all"]:
            P["adaptive"]["terms"] = list(AD_TERMS)
    return P


# ── extract ───────────────────────────────────────────────────────────────────
def build_rows(s, labels, truth_source="", ani_matrix=None, congener_names=("shigella", "orthopoxvirus")):
    X = features(s)
    C = adaptive_context(s)
    N = len(s.nodes)
    names = []
    for n in s.nodes:
        r = n["rec"]
        names.append(r.get("subkeyname") if n["level"] == "subkey" and r.get("subkeyname") else
                     r.get("toplevelname") if n["level"] == "toplevelkey" and r.get("toplevelname") else r.get("name") or "")
    # genus name of every node, for congener name matching
    gname = []
    for i, n in enumerate(s.nodes):
        j = i
        while s.nodes[j]["parent"] >= 0:
            j = s.nodes[j]["parent"]
        gname.append(names[j].lower())
    rows = []
    for i, n in enumerate(s.nodes):
        r = n["rec"]
        nm = names[i].lower()
        cong = any(p in nm or p in gname[i] for p in congener_names) or \
            (C["comp"][i] and C["cp"][i] >= 0.5) or (C["amba"][i] * 0.7 + 0.3 * C["spr"][i] >= 0.4)
        rows.append({
            "sample": s.name, "node": f"{s.name}:{i}", "parent": f"{s.name}:{n['parent']}" if n["parent"] >= 0 else "",
            "level": LEVEL_LABEL[n["level"]], "taxid": _own_taxid(n), "name": names[i], "label": labels[i],
            "keep": 1, "reads": int(_f(r, "numreads")), "k2_reads": _f(r, "k2_reads", float("nan")),
            "b": X["b"][i], "mhg": X["mhg"][i], "mhu": X["mhu"][i], "g": X["g"][i], "d": X["d"][i], "h": X["h"][i],
            "ps": X["ps"][i], "sps": X["sps"][i],
            "cx": C["cx"][i], "ra": C["ra"][i], "cp": C["cp"][i], "comp": int(C["comp"][i]), "spr": C["spr"][i],
            "amba": C["amba"][i], "nch": int(C["nch"][i]), "act": int(C["act"][i]), "low": int(C["low"][i]),
            "sibon": int(C["sibon"][i]), "cxs": C["cxs"][i], "cong": int(bool(cong)),
            "tass": _f(r, "tass_score", float("nan")), "tass_adaptive": _f(r, "tass_score_adaptive", float("nan")),
            "minhash_reduction": _f(r, "minhash_reduction", float("nan")), "coverage": _f(r, "coverage", float("nan")),
            "meandepth": _f(r, "meandepth", float("nan")), "covered_bases": _f(r, "covered_bases", float("nan")),
            "length": _f(r, "length", float("nan")), "max_ani": C["max_ani"][i], "top_competitor": C["top_comp"][i],
            "domain": _domain(r.get("taxonomy")), "truth_source": truth_source,
        })
    # ANI pairs among detected organisms: from the adaptive audit, plus an organism_ani_matrix.csv if given
    pairs = {}
    for i, n in enumerate(s.nodes):
        a = n["rec"].get("adaptive_tass") or {}
        for c in a.get("competitors") or []:
            pairs[(_own_taxid(n), str(c.get("key")))] = float(c.get("ani") or 0)
    if ani_matrix:
        det = {_own_taxid(n) for n in s.nodes}
        with open(ani_matrix) as fh:
            rd = csv.reader(fh)
            hdr = next(rd)[1:]
            for row in rd:
                a = row[0]
                if a not in det:
                    continue
                for b, v in zip(hdr, row[1:]):
                    if b in det and b != a and v not in ("", "nan"):
                        f = float(v)
                        f = f / 100.0 if f > 1 else f
                        if f >= 0.80:
                            pairs[(a, b)] = max(pairs.get((a, b), 0.0), f)
    return rows, pairs


def replay_check(rows, s):
    """Stored tass_score vs this script's replay with the sample's own weights (should be ~0)."""
    A = arrays(rows)
    P = params_from_weights(s.weights)
    P["ungated"] = s.ungated
    got = 100 * score(P, A)
    ok = ~np.isnan(A["tass"])
    return float(np.max(np.abs(got[ok] - A["tass"][ok]))) if ok.any() else float("nan")


def _fmt(v):
    if isinstance(v, float):
        return "" if math.isnan(v) else f"{v:.6g}"
    return str(v)


def write_profile(path, rows, s, extra_meta=None):
    meta = {"format": FORMAT_VERSION, "experimental": True, "sample": s.name, "sampletype": s.sampletype,
            "platform": s.platform, "parent_id": s.parent_id, "hmp_available": s.sampletype in HMP_SITES,
            "weights": s.weights, "ungated_minhash": s.ungated,
            "adaptive_tass": {k: s.adaptive.get(k) for k in ("strength", "max_penalty", "minhash_relief", "terms", "ani_available")}
            if s.adaptive else None,
            "source_json": os.path.basename(s.path), "made": datetime.now(timezone.utc).isoformat(timespec="seconds")}
    meta.update(extra_meta or {})
    with open(path, "w") as fh:
        fh.write(f"# {EXPERIMENTAL_NOTE}\n")
        fh.write("# meta=" + json.dumps(meta, separators=(",", ":")) + "\n")
        fh.write("\t".join(COLS) + "\n")
        for r in rows:
            fh.write("\t".join(_fmt(r.get(c, "")) for c in COLS) + "\n")


def write_ani(path, pairs, sample):
    with open(path, "w") as fh:
        fh.write(f"# {EXPERIMENTAL_NOTE}\nsample\ttaxid_a\ttaxid_b\tani\n")
        for (a, b), v in sorted(pairs.items()):
            fh.write(f"{sample}\t{a}\t{b}\t{v:.4f}\n")


def _ss_parent(name):
    """dataset id -> simulated parent sample id (strip _insilico_iss/_nanosim/_background and _ss_ suffixes)."""
    m = re.match(r"^(?P<p>.+?)_(?:insilico_(?:iss|nanosim)|background)(?:_ss_.*)?$", name)
    return m.group("p") if m else name


def cmd_extract(a):
    jsons = list(a.json or [])
    if a.json_dir:
        jsons += sorted(p for p in glob.glob(os.path.join(a.json_dir, "*.json")) if not os.path.basename(p).startswith("NO_FILE"))
    if not jsons:
        sys.exit("extract: no --json / --json-dir inputs")
    os.makedirs(a.outdir, exist_ok=True)
    # truth sources
    sim_truth = {}
    if a.sim_dir:   # <sim_dir>/<sample>/<sub>/abundance.tsv  or  <sim_dir>/<sample>.sim_truth.tsv
        for p in glob.glob(os.path.join(a.sim_dir, "*", "*", "abundance.tsv")) + glob.glob(os.path.join(a.sim_dir, "*", "abundance.tsv")):
            parts = p.split(os.sep)
            sid = parts[-3] if parts[-2].startswith("sample_") else parts[-2]
            sim_truth.setdefault(sid, []).append(p)
        for p in glob.glob(os.path.join(a.sim_dir, "*.sim_truth.tsv")):
            sim_truth.setdefault(os.path.basename(p)[:-len(".sim_truth.tsv")], []).append(p)
    manifests = list(a.spikein_manifest or [])
    if a.manifest_dir:
        manifests += glob.glob(os.path.join(a.manifest_dir, "**", "*manifest*.tsv"), recursive=True)
    spike_rows = {}
    for m in manifests:
        try:
            with _open(m) as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    if r.get("dataset_id") and r.get("kind") == "spikein":
                        spike_rows[r["dataset_id"]] = (m, r)
        except Exception:
            continue
    samples = {}
    for j in jsons:
        try:
            samples[j] = Sample(j)
        except Exception as e:
            print(f"[extract] skip {j}: {e}", file=sys.stderr)
    by_name = {s.name: s for s in samples.values()}
    fixed = truth_from_table(a.truth, a.k2_min_reads) if a.truth else (truth_from_table(a.abundance) if a.abundance else None)
    summary = []
    for j, s in samples.items():
        if not s.nodes:
            print(f"[extract] skip {os.path.basename(j)}: no organisms (not a match_paths output?)")
            continue
        truth, bg, src = fixed, None, (fixed.source if fixed else "")
        if truth is None and s.name in spike_rows:
            m, r = spike_rows[s.name]
            truth = truth_from_spikein(m, s.name)
            src = truth.source
            ctrl = next((d for d, (_, rr) in spike_rows.items() if rr.get("parent_id") == r.get("parent_id")
                         and str(rr.get("is_control")) == "1"), None)
            if a.background_json:
                bg = Sample(a.background_json)
            elif ctrl and ctrl in by_name:
                bg = by_name[ctrl]
        if truth is None and sim_truth:
            cands = [k for k in sim_truth if s.name == k or s.name.startswith(k + "_") or _ss_parent(s.name) == k
                     or (s.parent_id and (s.parent_id == k or s.parent_id.startswith(k + "_")))]
            if cands:
                k = max(cands, key=len)
                truth = Truth(f"simulated community of {k}")
                for p in sim_truth[k]:
                    t = truth_from_table(p)
                    truth.true_acc |= t.true_acc; truth.true_tax |= t.true_tax
                src = truth.source
        if a.background_json and bg is None:
            bg = Sample(a.background_json)
        labels = label_nodes(s, truth, bg)
        rows, pairs = build_rows(s, labels, src, a.ani_matrix,
                                 tuple(x.strip().lower() for x in a.congener_names.split(",") if x.strip()))
        err = replay_check(rows, s)
        base = os.path.join(a.outdir, re.sub(r"[^\w.-]+", "_", s.name))
        write_profile(base + ".tass_profile.tsv", rows, s, {"replay_max_abs_diff": None if math.isnan(err) else round(err, 4),
                                                             "truth_source": src or None})
        if pairs:
            write_ani(base + ".tass_ani.tsv", pairs, s.name)
        nt = sum(1 for r in rows if r["label"] == "true" and r["level"] == "species")
        nf = sum(1 for r in rows if r["label"] == "false" and r["level"] == "species")
        summary.append((s.name, len(rows), nt, nf, err, src))
        flag = "" if math.isnan(err) or err < 0.05 else "  <-- replay differs from the stored TASS"
        print(f"[extract] {s.name}: {len(rows)} nodes, species true/false = {nt}/{nf}, replay |diff| = {err:.4f}"
              f"{flag}  truth: {src or 'none (all unknown)'}")
    with open(os.path.join(a.outdir, "tass_profile_summary.tsv"), "w") as fh:
        fh.write(f"# {EXPERIMENTAL_NOTE}\nsample\tnodes\tspecies_true\tspecies_false\treplay_max_abs_diff\ttruth_source\n")
        for r in summary:
            fh.write("\t".join(_fmt(x) for x in r) + "\n")
    print(f"[extract] wrote {len(summary)} profile(s) to {a.outdir}  ({EXPERIMENTAL_NOTE})")


# ── reading profiles back ─────────────────────────────────────────────────────
def read_profiles(paths):
    rows, metas = [], {}
    for p in paths:
        meta = {}
        with _open(p) as fh:
            lines = fh.read().splitlines()
        body = []
        for ln in lines:
            if ln.startswith("# meta="):
                meta = json.loads(ln[len("# meta="):])
            elif ln.startswith("#") or not ln.strip():
                continue
            else:
                body.append(ln)
        if not body:
            continue
        hdr = body[0].split("\t")
        for ln in body[1:]:
            r = dict(zip(hdr, ln.split("\t")))
            r["_file"] = os.path.basename(p)
            rows.append(r)
        if meta.get("sample"):
            metas[meta["sample"]] = meta
    return rows, metas


def arrays(rows):
    num = lambda k, d=0.0: np.array([_f(r, k, d) for r in rows])
    idx = {r["node"]: i for i, r in enumerate(rows)}
    A = {k: num(k) for k in ("b", "mhg", "mhu", "g", "d", "h", "ps", "cx", "ra", "cp", "spr", "amba", "cxs", "reads")}
    A["sps"] = num("sps", 1.0)
    for k in ("comp", "act", "low", "sibon", "nch", "cong", "keep"):
        A[k] = num(k, 1.0 if k in ("act", "keep") else 0.0)
    A["lvl"] = np.array([{"strain": 0, "species": 1, "genus": 2}.get(r.get("level"), 1) for r in rows], int)
    A["pidx"] = np.array([idx.get(r.get("parent"), -1) for r in rows], int)
    A["tass"] = num("tass", float("nan"))
    A["label"] = np.array([r.get("label", "unknown") for r in rows])
    A["sample"] = np.array([r.get("sample", "") for r in rows])
    return A


# ── fit ───────────────────────────────────────────────────────────────────────
def _stick(z):
    z = np.clip(np.asarray(z, float), 0, 1)
    out, rest = [], 1.0
    for v in z:
        out.append(rest * v); rest *= (1 - v)
    out.append(rest)
    return np.array(out)


def cut_table(s100, y):
    """Thresholds between distinct scores, descending; tp/fp retention."""
    o = np.argsort(-s100, kind="mergesort")
    ss, yy = s100[o], y[o]
    n1, n0 = int(yy.sum()), int((1 - yy).sum())
    tp, fp = np.cumsum(yy) / max(n1, 1), np.cumsum(1 - yy) / max(n0, 1)
    last = np.r_[ss[1:] != ss[:-1], True]
    return ss[last], tp[last], fp[last], n1, n0


def pick_cut(s100, y, rule="youden"):
    thr, tp, fp, n1, n0 = cut_table(s100, y)
    if not n1 or not n0:
        return dict(cut=float("nan"), tp=float("nan"), fp=float("nan"), j=float("nan"))
    if rule == "youden":
        k = int(np.argmax(tp - fp))
    elif rule.startswith("tp"):
        lim = {"tp99": 0.99, "tp995": 0.995, "tp95": 0.95}[rule]
        k = int(np.argmax(tp >= lim - 1e-12))
    else:
        lim = {"fp1": 0.01, "fp01": 0.001}[rule]
        idx = np.where(fp <= lim + 1e-12)[0]
        k = int(idx[-1]) if len(idx) else 0
    return dict(cut=float(thr[k]), tp=float(tp[k]), fp=float(fp[k]), j=float(tp[k] - fp[k]))


def auc(s, y):
    from scipy.stats import rankdata
    r = rankdata(s)
    n1, n0 = int(y.sum()), int((1 - y).sum())
    return float((r[y > 0].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)) if n1 and n0 else float("nan")


def cmd_fit(a):
    rows, metas = read_profiles(a.profiles)
    if not rows:
        sys.exit("fit: no profile rows")
    print(f"[fit] {EXPERIMENTAL_NOTE}")
    if a.by_platform:
        plat_of = {smp: norm_platform(m.get("platform")) for smp, m in metas.items()}
        groups = {}
        for r in rows:
            groups.setdefault(plat_of.get(r.get("sample"), "illumina"), []).append(r)
    else:
        groups = {a.platform: rows}
    out = {}
    for plat, rr in sorted(groups.items()):
        print(f"[fit] platform {plat}: {len(rr)} rows")
        ent = fit_one(a, rr, metas, plat)
        if ent:
            out[f"{a.sampletype}|{plat}"] = ent
    if not out:
        sys.exit("fit: nothing could be fitted (need labelled true and false calls)")
    out["_note"] = EXPERIMENTAL_NOTE + " Use with TaxTriage --thresholds_json."
    with open(a.output, "w") as fh:
        json.dump(out, fh, indent=2)
    print(f"[fit] wrote {a.output}  (keys {', '.join(k for k in out if not k.startswith('_'))}; EXPERIMENTAL)")


def fit_one(a, rows, metas, platform):
    A = arrays(rows)
    lvl_fit = {"strain": 0, "species": 1, "genus": 2}[a.level]
    lab = A["label"]
    use = (A["lvl"] == lvl_fit) & np.isin(lab, ["true", "false"] + (["background"] if a.background_as_true else []))
    y = np.isin(lab, ["true"] + (["background"] if a.background_as_true else [])).astype(float)
    if a.min_reads:
        use &= ~((y > 0) & (A["reads"] < a.min_reads))
    rows_i = np.where(use)[0]
    n1, n0 = int(y[rows_i].sum()), int((1 - y[rows_i]).sum())
    if n1 < 3 or n0 < 3:
        print(f"[fit] skip: need labelled true and false calls at {a.level} level (have {n1} true, {n0} false)")
        return None
    print(f"[fit] {len(set(A['sample'][rows_i]))} samples, {n1} true / {n0} false {a.level}-level calls")
    no_hmp = a.sampletype == "unknown" or a.no_hmp
    free = [k for k in W_NAMES if not (no_hmp and k == "hmp_weight")]
    rng = np.random.default_rng(a.seed)
    yy = y[rows_i]
    pos, neg = np.where(yy > 0)[0], np.where(yy <= 0)[0]
    cong = (A["cong"][rows_i] > 0) & (yy <= 0)
    m, tau = 0.15, 0.03

    def unpack(x):
        w = _stick(x[:len(free) - 1])
        wd = {k: 0.0 for k in W_NAMES}
        wd.update(dict(zip(free, w)))
        P = dict(w=wd, pbw=0.0, sp=float(x[len(free) - 1]), ungated=a.ungated, no_hmp=no_hmp)
        if a.adaptive:
            P["adaptive"] = dict(on=True, strength=float(x[len(free)]), max_penalty=float(x[len(free) + 1]),
                                 minhash_relief=float(x[len(free) + 2]), terms=list(AD_TERMS))
        return P

    def loss(x):
        s = score(unpack(x), A)[rows_i]
        st, sf = s[pos], s[neg]
        k = max(5, int(0.3 * len(sf)))
        hf = np.sort(sf)[-k:]
        kt = max(5, int(0.3 * len(st)))
        ht = np.sort(st)[:kt]
        l1 = np.mean(np.logaddexp(0, (hf[:, None] - st[None, :] + m) / tau))
        l2 = np.mean(np.logaddexp(0, (sf[:, None] - ht[None, :] + m) / tau))
        l3 = 0.0
        if a.congener_weight > 0 and cong.any():
            l3 = a.congener_weight * np.mean(np.logaddexp(0, (s[cong][:, None] - st[None, :] + m) / tau))
        return 0.5 * tau * (l1 + l2 + l3)

    bounds = [(0, 1)] * (len(free) - 1) + [(0.3, 1.0)] + ([(0, 1), (0, 0.9), (0, 1)] if a.adaptive else [])
    t0 = time.time()
    try:
        from scipy.optimize import differential_evolution
        res = differential_evolution(loss, bounds, maxiter=a.maxiter, popsize=a.popsize, seed=a.seed, polish=True, tol=1e-8)
        xbest = res.x
    except ImportError:   # no scipy: random search
        xbest, lb = None, float("inf")
        for _ in range(2000):
            x = np.array([rng.uniform(lo, hi) for lo, hi in bounds])
            l = loss(x)
            if l < lb:
                xbest, lb = x, l
    P = unpack(xbest)
    s = score(P, A)
    out_groups = {}
    for L, gran in enumerate(LEVELS):
        ii = np.where((A["lvl"] == L) & np.isin(lab, ["true", "false"] + (["background"] if a.background_as_true else [])))[0]
        if not len(ii) or y[ii].sum() == 0 or (1 - y[ii]).sum() == 0:
            continue
        c = pick_cut(100 * s[ii], y[ii], a.rule)
        cut = min(a.clamp[1], max(a.clamp[0], math.ceil(c["cut"] * 100) / 100)) if a.clamp else c["cut"]
        if a.clamp and abs(cut - c["cut"]) > 0.5:
            print(f"[fit] WARNING: {gran} cutoff {c['cut']:.2f} clamped to {cut:.2f}; TP/FP at the written cutoff differ from those printed")
        out_groups[gran] = {"best_threshold": round(cut, 4), "best_threshold_raw": round(c["cut"], 4),
                            "best_TP_retained": round(100 * c["tp"], 4), "best_FP_retained": round(100 * c["fp"], 4),
                            "best_J": round(100 * c["j"], 4), "rule": a.rule, "n_true": int(y[ii].sum()), "n_false": int((1 - y[ii]).sum())}
    # as-run weights of the first profile, for comparison
    base = None
    for mta in metas.values():
        if mta.get("weights"):
            base = params_from_weights(mta["weights"]); base["ungated"] = bool(mta.get("ungated_minhash")); base["no_hmp"] = no_hmp
            break
    cur = pick_cut(100 * s[rows_i], yy, "youden")
    print(f"[fit] done in {time.time() - t0:.1f}s: J={cur['j']:.3f} (TP {100 * cur['tp']:.1f}%, FP {100 * cur['fp']:.1f}%) "
          f"AUC={auc(s[rows_i], yy):.4f} cut={cur['cut']:.2f}  weights="
          + " ".join(f"{k.split('_')[0]}={P['w'][k]:.3f}" for k in W_NAMES) + f" power={P['sp']:.3f}"
          + (f" strength={P['adaptive']['strength']:.3f} max_penalty={P['adaptive']['max_penalty']:.3f} "
             f"mh_relief={P['adaptive']['minhash_relief']:.3f}" if a.adaptive else ""))
    if base:
        sb = score(base, A)
        cb = pick_cut(100 * sb[rows_i], yy, "youden")
        print(f"[fit] as-run weights for comparison: J={cb['j']:.3f} (TP {100 * cb['tp']:.1f}%, FP {100 * cb['fp']:.1f}%) AUC={auc(sb[rows_i], yy):.4f}")
    bw = {k: round(P["w"][k], 6) for k in W_NAMES}
    bw.update(plasmid_bonus_weight=0.0, abundance_confidence_weight=0.0, score_power=round(P["sp"], 6), ungated_minhash=bool(a.ungated))
    ent = {"sampletype": a.sampletype, "platform": platform, "best_weights": bw, "groups": out_groups,
           "source": {"tool": "tass_profile.py fit", "experimental": True, "profiles": len(set(A["sample"])),
                      "n_true": n1, "n_false": n0, "level": a.level, "rule": a.rule,
                      "made": datetime.now(timezone.utc).isoformat(timespec="seconds")}}
    if a.adaptive:
        ent["adaptive"] = {"best_weights": dict(bw), "groups": out_groups,
                           "adaptive_tass": {k: round(float(P["adaptive"][k]), 6) for k in ("strength", "max_penalty", "minhash_relief")}
                           | {"terms": ",".join(AD_TERMS), "base": "sampletype", "cutoffs_apply_to": "tass_score_adaptive"}}
    return ent


# ── lab ───────────────────────────────────────────────────────────────────────
def cmd_lab(a):
    here = os.path.dirname(os.path.abspath(__file__))
    tpl = a.template or os.path.join(here, "..", "assets", "tass_weight_lab.html")
    html = open(tpl).read()
    data = []
    for p in a.profiles:
        with _open(p) as fh:
            data.append({"name": os.path.basename(p), "text": fh.read()})
    payload = json.dumps({"profiles": data, "suggested": json.load(open(a.suggested)) if a.suggested else None,
                          "made": datetime.now(timezone.utc).isoformat(timespec="seconds")}, separators=(",", ":"))
    html = html.replace("/*__EMBEDDED_DATA__*/null", payload.replace("</", "<\\/"))
    d3 = a.d3 or os.path.join(here, "..", "assets", "offline_report_libs", "d3.min.js")
    if os.path.exists(d3) and not a.cdn:
        html = html.replace('<script src="https://cdn.jsdelivr.net/npm/d3@7"></script>', "<script>" + open(d3).read() + "</script>")
    with open(a.output, "w") as fh:
        fh.write(html)
    print(f"[lab] wrote {a.output} with {len(data)} profile(s) (EXPERIMENTAL)")


def main(argv=None):
    p = argparse.ArgumentParser(description="EXPERIMENTAL: TASS feature profiles from labelled runs and weight fitting on them.",
                                formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__.split("Examples")[1] if "Examples" in __doc__ else "")
    sub = p.add_subparsers(dest="cmd", required=True)
    e = sub.add_parser("extract", help="paths.json (+ truth) -> profile TSV(s)")
    e.add_argument("--json", nargs="*", help="match_paths output(s): *.paths.json / confidences.v2.json / *.insilico.json")
    e.add_argument("--json-dir", help="folder of *.paths.json (e.g. results/alignment)")
    e.add_argument("--abundance", help="simulated community (accession or taxid <tab> abundance) for every --json")
    e.add_argument("--truth", help="truth table (taxid/accession [+ label|abundance]) or a Kraken2 report")
    e.add_argument("--k2-min-reads", type=int, default=10, help="Kraken2 report as truth: species with >= this many clade reads")
    e.add_argument("--sim-dir", help="in-silico simulation folder (results/simulation): <sample>/sample_*/abundance.tsv "
                                     "or <sample>.sim_truth.tsv, matched to datasets by name / parent_id")
    e.add_argument("--spikein-manifest", nargs="*", help="*_spikein_manifest.tsv file(s)")
    e.add_argument("--manifest-dir", help="folder searched for *manifest*.tsv")
    e.add_argument("--background-json", help="no-spike control paths.json: its organisms are labelled 'background'")
    e.add_argument("--ani-matrix", help="organism_ani_matrix.csv (match_paths search_results) for the ANI pairs file")
    e.add_argument("--congener-names", default="Shigella,Orthopoxvirus")
    e.add_argument("-o", "--outdir", default="tass_profiles")
    f = sub.add_parser("fit", help="profiles -> suggested thresholds JSON")
    f.add_argument("profiles", nargs="+")
    f.add_argument("-o", "--output", default="tass_profile_suggested.json")
    f.add_argument("--sampletype", default="unknown", help="key to write (unknown = no HMP, hmp_weight fixed at 0)")
    f.add_argument("--platform", default="illumina")
    f.add_argument("--by-platform", action="store_true", help="one fit per platform found in the profiles (keys <sampletype>|illumina, |ont)")
    f.add_argument("--level", default="species", choices=["strain", "species", "genus"])
    f.add_argument("--rule", default="youden", choices=["youden", "tp99", "tp995", "tp95", "fp1", "fp01"])
    f.add_argument("--no-hmp", action="store_true", help="score as if the sample type had no HMP data")
    f.add_argument("--ungated", action="store_true", help="fit on ungated MinHash (pass --ungated_minhash to TaxTriage)")
    f.add_argument("--adaptive", action="store_true", help="also fit --adaptive_tass strength / max_penalty / minhash_relief")
    f.add_argument("--congener-weight", type=float, default=3.0)
    f.add_argument("--background-as-true", action="store_true", help="count 'background' organisms as true calls")
    f.add_argument("--min-reads", type=float, default=0, help="drop true calls with fewer reads than this")
    f.add_argument("--clamp", type=float, nargs=2, default=None, metavar=("LO", "HI"),
                   help="clamp written cutoffs to [LO, HI] (the shipped JSON uses 20 75); off by default, since a clamp "
                        "moves the cutoff away from the one the numbers above were computed at")
    f.add_argument("--maxiter", type=int, default=60)
    f.add_argument("--popsize", type=int, default=10)
    f.add_argument("--seed", type=int, default=0)
    lb = sub.add_parser("lab", help="profiles -> interactive TASS Weight Lab (HTML)")
    lb.add_argument("profiles", nargs="*")
    lb.add_argument("-o", "--output", default="tass_weight_lab.html")
    lb.add_argument("--suggested", help="thresholds JSON from 'fit' to offer as a preset")
    lb.add_argument("--template", help="default: assets/tass_weight_lab.html next to this script")
    lb.add_argument("--d3", help="d3.min.js to inline (default: assets/offline_report_libs/d3.min.js)")
    lb.add_argument("--cdn", action="store_true", help="load d3 from the CDN instead of inlining it")
    a = p.parse_args(argv)
    {"extract": cmd_extract, "fit": cmd_fit, "lab": cmd_lab}[a.cmd](a)


if __name__ == "__main__":
    main()
