#!/usr/bin/env python3
"""Potential hosts (host.dmp) and pictures (images.dmp) of each reported taxid.

host.dmp comes only with NCBI's new_taxdump archive. match_paths.py stores what the
files hold on the nodes of its JSON:
    hosts   ["human", "vertebrates"]            as NCBI lists them ("theoretical host")
    images  [{url, name, license, attribution, source, taxid}]
Display only: nothing here changes a name, a key or a score.

host.dmp already repeats a species' hosts on the taxids below it, so hosts are never
taken from a parent. It covers mostly viruses: no entry means "not listed", not "no host".
images.dmp has one entry per species, so a strain without a picture gets the one of its
species, and `taxid` says whose picture it is.
"""
import os

from organism_names import walk


def _rows(path):
    """Fields of each '\\t|\\t'-delimited line; nothing when the file is not there."""
    if not os.path.isfile(path):
        return
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\n")
            yield [x.strip() for x in (line[:-1] if line.endswith("|") else line).split("\t|")]


def lookup_hosts(taxdump, taxids):
    """{taxid: [hosts]}; {} without host.dmp."""
    want, out = {str(t) for t in taxids}, {}
    for p in _rows(os.path.join(str(taxdump or ""), "host.dmp")) if taxdump else ():
        if len(p) >= 2 and p[0] in want:
            # "human  stool" is written with two spaces
            out[p[0]] = list(dict.fromkeys(" ".join(h.split()) for h in p[1].split(",") if h.strip()))
    return out


def lookup_images(taxdump, taxids):
    """{taxid: [image]}; {} without images.dmp."""
    want, out = {str(t) for t in taxids}, {}
    for p in _rows(os.path.join(str(taxdump or ""), "images.dmp")) if taxdump else ():
        if len(p) < 8 or not p[2].startswith(("http://", "https://")):
            continue
        for tid in want.intersection(p[7].split()):
            out.setdefault(tid, []).append({
                "url": p[2].replace("http://www.ncbi.nlm.nih.gov/", "https://www.ncbi.nlm.nih.gov/"),
                "name": p[1].split("image:", 1)[-1], "license": p[3], "attribution": p[4],
                "source": p[5], "taxid": tid,
            })
    return out


def annotate_taxon_info(organisms, taxdump):
    """Set `hosts` / `images` on every node of the organism tree that has them.
    Returns (nodes with hosts, nodes with images)."""
    nodes = list(walk(organisms))
    keys = {str(n.get("key", "")) for n in nodes}
    hosts = lookup_hosts(taxdump, keys)
    images = lookup_images(taxdump, keys | {str(n.get("subkey", "")) for n in nodes})
    n_hosts = n_images = 0
    for n in nodes:
        key = str(n.get("key", ""))
        if hosts.get(key):
            n["hosts"] = hosts[key]
            n_hosts += 1
        img = images.get(key)
        if not img and not n.get("members"):  # a strain, not a species / genus total
            img = images.get(str(n.get("subkey", "")))
        if img:
            n["images"] = img
            n_images += 1
    return n_hosts, n_images
