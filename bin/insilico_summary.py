#!/usr/bin/env python3
"""
insilico_summary.py -- summary report of the in-silico (simulated / spiked / subsampled) datasets of a run.

Written for `--mode insilico` (and `--insilico_summary`): the run stops after simulation, so this is the
record of what was made. One self-contained HTML page (no internet needed) plus the same content as
Markdown, and a samplesheet that feeds the simulated reads back into TaxTriage.

Inputs (all optional except --datasets):
    --datasets   insilico_datasets.tsv: dataset_id, parent_id, platform, layout, read_count, files (';'-separated names)
    --truth      <parent>.sim_truth.tsv files: the simulated community (accession <tab> abundance)
    --manifests  *_subsample_manifest.tsv / *_spikein_manifest.tsv / background manifests
    --maps       merged accession maps (Acc, Assembly, Organism_Name, Description, Mapped_Value) for names / taxids
    --reads      the dataset FASTQs (sizes, and read counts for files up to --count-max-mb)
    --params     JSON of the simulation settings
Outputs: <prefix>.html, <prefix>.md, <prefix>.communities.tsv, insilico_samplesheet.csv
"""
import argparse
import csv
import glob
import gzip
import html
import json
import os
import re
import sys
from collections import defaultdict
from datetime import datetime, timezone


def _num(v, d=None):
    try:
        f = float(v)
        return f if f == f else d
    except (TypeError, ValueError):
        return d


def _acc(a):
    return re.sub(r"\.\d+$", "", str(a).strip().split()[0]) if a else ""


def read_tsv(path):
    with open(path, newline="") as fh:
        rows = [r for r in csv.reader(fh, delimiter="\t") if r and not r[0].startswith("#")]
    return rows


def load_maps(paths):
    names, taxids = {}, {}
    for p in paths:
        for r in read_tsv(p):
            if len(r) < 3 or r[0] in ("Acc", "accession"):
                continue
            names[_acc(r[0])] = r[2]
            if len(r) >= 5:
                taxids[_acc(r[0])] = r[4]
    return names, taxids


def load_truth(paths):
    """parent -> [(accession, abundance)]"""
    out = {}
    for p in paths:
        base = os.path.basename(p)
        if not base.endswith(".sim_truth.tsv"):
            continue
        parent = base[:-len(".sim_truth.tsv")]
        acc = defaultdict(float)
        for r in read_tsv(p):
            if len(r) >= 2 and _num(r[1]) is not None:
                acc[r[0].strip()] += _num(r[1])
        out[parent] = sorted(acc.items(), key=lambda x: -x[1])
    return out


def load_manifests(paths):
    rows = []
    for p in paths:
        if os.path.basename(p).startswith("NO_FILE"):
            continue
        try:
            with open(p, newline="") as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    if r.get("dataset_id"):
                        r["_file"] = os.path.basename(p)
                        rows.append(r)
        except Exception as e:  # noqa: BLE001
            print(f"[insilico_summary] skip manifest {p}: {e}", file=sys.stderr)
    return rows


def count_reads(path, max_mb):
    size = os.path.getsize(path)
    if size > max_mb * 1024 * 1024:
        return None
    op = gzip.open if path.endswith(".gz") else open
    n = 0
    with op(path, "rb") as fh:
        for n, _ in enumerate(fh, 1):
            pass
    return n // 4


def human(nbytes):
    if nbytes is None:
        return "–"
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if nbytes < 1024 or unit == "TB":
            return f"{nbytes:.0f} {unit}" if unit == "B" else f"{nbytes:.1f} {unit}"
        nbytes /= 1024


def kind_of(ds, man=None):
    man = man or {}
    if man.get("kind") == "spikein":
        k = "spike-in"
    elif "_insilico_iss" in ds:
        k = "ISS (Illumina)"
    elif "_insilico_nanosim" in ds:
        k = "NanoSim (ONT)"
    elif "_background" in ds:
        k = "background"
    else:
        k = "simulated"
    if "_ss_" in ds and k != "spike-in":
        k += " · subsample"
    return k


def svg_bars(items, width=560, bar=16, max_items=30):
    """Horizontal bars: [(label, value_fraction)] -> inline SVG (no external libraries)."""
    items = items[:max_items]
    if not items:
        return ""
    vmax = max(v for _, v in items) or 1.0
    lw, h = 260, bar + 6
    out = [f'<svg viewBox="0 0 {width} {len(items) * h + 6}" role="img" aria-label="community composition">']
    for i, (lab, v) in enumerate(items):
        y = i * h + 3
        w = max(1.0, (width - lw - 70) * v / vmax)
        out.append(f'<text x="{lw - 8}" y="{y + bar - 4}" text-anchor="end" class="lab">{html.escape(lab[:42])}</text>')
        out.append(f'<rect x="{lw}" y="{y}" width="{w:.1f}" height="{bar}" rx="3" class="bar"><title>{html.escape(lab)}: {100 * v:.2f}%</title></rect>')
        out.append(f'<text x="{lw + w + 6:.1f}" y="{y + bar - 4}" class="val">{100 * v:.2f}%</text>')
    out.append("</svg>")
    return "".join(out)


def table(headers, rows, num=()):
    th = "".join(f'<th class="{"n" if i in num else ""}">{html.escape(h)}</th>' for i, h in enumerate(headers))
    body = "".join("<tr>" + "".join(f'<td class="{"n" if i in num else ""}">{c}</td>' for i, c in enumerate(r)) + "</tr>" for r in rows)
    return f'<div class="tw"><table><thead><tr>{th}</tr></thead><tbody>{body}</tbody></table></div>'


def md_table(headers, rows):
    strip = lambda s: re.sub(r"<[^>]+>", "", re.sub(r"<br\s*/?>", ", ", str(s))).replace("|", "\\|")
    return "\n".join(["| " + " | ".join(headers) + " |", "|" + "---|" * len(headers)] +
                     ["| " + " | ".join(strip(c) for c in r) + " |" for r in rows])


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--datasets", required=True)
    ap.add_argument("--truth", nargs="*", default=[])
    ap.add_argument("--manifests", nargs="*", default=[])
    ap.add_argument("--maps", nargs="*", default=[])
    ap.add_argument("--reads", nargs="*", default=[], help="dataset FASTQs (or a folder searched recursively)")
    ap.add_argument("--params", default=None)
    ap.add_argument("--outdir-hint", default="results", help="the run's --outdir, used in the samplesheet paths")
    ap.add_argument("--count-max-mb", type=float, default=200, help="count reads in files up to this size")
    ap.add_argument("--max-rows", type=int, default=100, help="organisms listed per community (the rest are summed)")
    ap.add_argument("-o", "--prefix", default="insilico_summary")
    a = ap.parse_args(argv)

    hdr = ["dataset_id", "parent_id", "platform", "layout", "read_count", "files"]
    datasets, seen = [], set()
    for r in read_tsv(a.datasets):
        if r[0] == "dataset_id":      # header (collectFile seed), wherever it ended up
            hdr = r
            continue
        d = dict(zip(hdr, r))
        if d["dataset_id"] not in seen:
            seen.add(d["dataset_id"])
            datasets.append(d)
    datasets.sort(key=lambda d: (d.get("parent_id", ""), d.get("dataset_id", "")))
    exists = lambda ps: [p for p in ps if os.path.isfile(p) and not os.path.basename(p).startswith("NO_FILE")]
    a.truth, a.manifests, a.maps = exists(a.truth), exists(a.manifests), exists(a.maps)
    names, taxids = load_maps(a.maps)
    truth = load_truth(a.truth)
    manifests = load_manifests(a.manifests)
    man_by_ds = {m["dataset_id"]: m for m in manifests}
    params = {}
    if a.params and os.path.exists(a.params) and not os.path.basename(a.params).startswith("NO_FILE"):
        try:
            params = json.load(open(a.params))
        except Exception:  # noqa: BLE001
            params = {}
    # read files by basename
    files = {}
    for r in a.reads:
        if os.path.isdir(r):
            for p in glob.glob(os.path.join(r, "**", "*"), recursive=True):
                if os.path.isfile(p):
                    files.setdefault(os.path.basename(p), p)
        elif os.path.exists(r) and not os.path.basename(r).startswith("NO_FILE"):
            files.setdefault(os.path.basename(r), r)

    # ── datasets ────────────────────────────────────────────────────────────
    ds_table, md_ds, sheet = [], [], []
    total_reads = 0
    for d in datasets:
        ds = d.get("dataset_id", "")
        fnames = [f for f in (d.get("files") or "").split(";") if f]
        sizes, counts = [], []
        for f in fnames:
            p = files.get(f)
            sizes.append(os.path.getsize(p) if p else None)
            counts.append(count_reads(p, a.count_max_mb) if p else None)
        man = man_by_ds.get(ds, {})
        target = man.get("target_count") or d.get("read_count") or ""
        actual = man.get("actual_count") or ""
        counted = counts[0] if counts and counts[0] is not None else None
        if counted is not None:
            total_reads += counted * (2 if len(fnames) == 2 else 1)
        parent = d.get("parent_id", "")
        def _short(f):  # the dataset id is already in the first column: show only what the name adds
            for pre in (ds, parent):
                if pre and f.startswith(pre) and len(f) > len(pre):
                    return "…" + f[len(pre):]
            return f
        files_cell = "<br>".join(f"<code title='{html.escape(f)}'>{html.escape(_short(f))}</code> <span class='muted'>{human(s)}</span>"
                                 for f, s in zip(fnames, sizes))
        row = [f"<code>{html.escape(ds)}</code>", html.escape(d.get("parent_id", "")), kind_of(ds, man), html.escape(d.get("platform", "")),
               html.escape(d.get("layout", "")), html.escape(str(target)), html.escape(str(actual)),
               (f"{counted:,} pairs" if len(fnames) == 2 else f"{counted:,}") if counted is not None else "–", files_cell]
        ds_table.append(row)
        # samplesheet: where the run publishes the FASTQs (see conf/modules.config)
        if "_ss_" in ds:
            # subsample / background / spike-in datasets: published under the master's id, only with
            # --sim_keep_subsampled_fastq (on in --mode insilico)
            master = ds.split("_ss_")[0]
            sub = "spikein" if man.get("kind") == "spikein" else "subsample"
            base = f"{a.outdir_hint}/simulation/{master}/{sub}/fastq/datasets"
        elif "_insilico_nanosim" in ds:
            base = f"{a.outdir_hint}/simulation/{parent}/nanosim"
        else:
            base = f"{a.outdir_hint}/simulation/{parent}/iss"
        plat = (d.get("platform") or "ILLUMINA").upper()
        sheet.append([ds, f"{base}/{fnames[0]}" if fnames else "", f"{base}/{fnames[1]}" if len(fnames) > 1 else "", plat, "unknown"])

    # ── communities ─────────────────────────────────────────────────────────
    # Grouped by organism (a genome is often several accessions: chromosomes, plasmids, contigs);
    # the full accession-level table goes to <prefix>.communities.tsv.
    comm_html, comm_md, comm_rows = [], [], []
    nreads = _num(params.get("sim_nreads"), None)
    for parent, items in sorted(truth.items()):
        tot = sum(v for _, v in items) or 1.0
        orgs = {}
        for acc, ab in items:
            nm = names.get(_acc(acc), "")
            tx = taxids.get(_acc(acc), "")
            comm_rows.append([parent, acc, tx, nm, f"{ab / tot:.8g}"])
            key = tx or nm or acc
            o = orgs.setdefault(key, {"name": nm or acc, "taxid": tx, "accs": [], "frac": 0.0})
            o["accs"].append(acc)
            o["frac"] += ab / tot
        olist = sorted(orgs.values(), key=lambda o: -o["frac"])
        shown, rest = olist[:a.max_rows], olist[a.max_rows:]
        rows = []
        for o in shown:
            accs = ", ".join(o["accs"][:3]) + (f" +{len(o['accs']) - 3}" if len(o["accs"]) > 3 else "")
            rows.append([html.escape(o["name"]), html.escape(o["taxid"]), str(len(o["accs"])), f"<code>{html.escape(accs)}</code>",
                         f"{100 * o['frac']:.3f}%", f"{o['frac'] * nreads:,.0f}" if nreads else "–"])
        if rest:
            rf = sum(o["frac"] for o in rest)
            rows.append([f"<i>{len(rest):,} more organisms</i>", "", str(sum(len(o["accs"]) for o in rest)), "",
                         f"{100 * rf:.3f}%", f"{rf * nreads:,.0f}" if nreads else "–"])
        hdrs = ["Organism", "TaxID", "References", "Accessions", "Share of reads", "Expected reads (of --sim_nreads)"]
        comm_html.append(f"<h3>{html.escape(parent)} <span class='muted'>· {len(olist):,} organisms, {len(items):,} references</span></h3>"
                         f"{svg_bars([(o['name'], o['frac']) for o in olist], max_items=25)}"
                         + table(hdrs, rows, num=(2, 4, 5)))
        comm_md.append(f"### {parent} ({len(olist):,} organisms, {len(items):,} references)\n\n" + md_table(hdrs, rows) + "\n")
    if comm_rows:
        with open(a.prefix + ".communities.tsv", "w") as fh:
            fh.write("parent_id\taccession\ttaxid\torganism\tfraction\n")
            fh.writelines("\t".join(r) + "\n" for r in comm_rows)

    # ── series (subsample / spike-in) ───────────────────────────────────────
    series_html, series_md = [], []
    by_parent = defaultdict(list)
    for m in manifests:
        by_parent[(m.get("parent_id") or m["dataset_id"].split("_ss_")[0], m.get("kind") or "subsample")].append(m)
    for (parent, kind), ms in sorted(by_parent.items()):
        ms.sort(key=lambda m: (_num(m.get("target_count") or m.get("level_count"), 0), m.get("replicate", "")))
        rows = []
        for m in ms:
            spiked = ""
            if m.get("spike_detail"):
                try:
                    det = json.loads(m["spike_detail"])
                    spiked = "; ".join(f"{html.escape(str(x.get('name') or x.get('accession')))}: {x.get('spiked', x.get('requested'))}" for x in det)
                except Exception:  # noqa: BLE001
                    spiked = html.escape(m["spike_detail"][:80])
            rows.append([f"<code>{html.escape(m['dataset_id'])}</code>", html.escape(str(m.get("mode", ""))),
                         html.escape(str(m.get("target_count", m.get("level_count", "")))), html.escape(str(m.get("actual_count", ""))),
                         html.escape(str(m.get("replicate", ""))), spiked or "–"])
        series_html.append(f"<h3>{html.escape(parent)} <span class='muted'>· {html.escape(kind)} series, {len(ms)} datasets</span></h3>"
                           + table(["Dataset", "Mode", "Target", "Actual", "Replicate", "Spiked organisms (reads)"], rows, num=(2, 3, 4)))
        series_md.append(f"### {parent} ({kind}, {len(ms)} datasets)\n\n" + md_table(
            ["Dataset", "Mode", "Target", "Actual", "Replicate", "Spiked"], rows) + "\n")

    # ── settings ────────────────────────────────────────────────────────────
    set_rows = [[html.escape(k), html.escape(json.dumps(v) if isinstance(v, (dict, list)) else str(v))] for k, v in sorted(params.items())]
    parents = sorted({d.get("parent_id", "") for d in datasets if d.get("parent_id")})
    made = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    tiles = [("Source samples", len(parents) or len(truth)), ("Datasets", len(datasets)),
             ("Simulated communities", len(truth)), ("Reads counted (all mates)", f"{total_reads:,}" if total_reads else "–")]

    with open("insilico_samplesheet.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["sample", "fastq_1", "fastq_2", "platform", "type"])
        w.writerows(sheet)

    next_steps = (f"The simulated reads are under <code>{html.escape(a.outdir_hint)}/simulation/</code>. "
                  "<code>insilico_samplesheet.csv</code> (next to this page) lists them as a samplesheet, with the paths "
                  "this run publishes them to. Set the <code>type</code> column, then run TaxTriage on them, e.g. "
                  "<code>nextflow run jhuapl-bio/taxtriage --mode default --input insilico_samplesheet.csv --outdir results_sim</code>. "
                  "Add <code>--tass_profile</code> to that run and use the simulated communities above as the truth to check "
                  "TASS weights (see docs/tass-weights-howto.md).")
    css = """
:root{--bg:#f7f7f5;--s1:#fff;--s2:#f1f1ee;--t:#1f2328;--t2:#4b5258;--m:#7b8288;--h:#dcdcd6;--a:#2a78d6}
@media (prefers-color-scheme: dark){:root{--bg:#16181b;--s1:#1e2125;--s2:#262a2f;--t:#e8eaed;--t2:#b9bec4;--m:#8d949b;--h:#363b41;--a:#5d9ee8}}
*{box-sizing:border-box}body{margin:0;font:14px/1.5 system-ui,-apple-system,"Segoe UI",sans-serif;background:var(--bg);color:var(--t)}
main{max-width:1200px;margin:0 auto;padding:22px 24px 48px}h1{font-size:22px;margin:0 0 4px}h2{font-size:17px;margin:28px 0 8px}h3{font-size:14.5px;margin:18px 0 6px}
.muted{color:var(--m)}.tiles{display:grid;grid-template-columns:repeat(auto-fill,minmax(170px,1fr));gap:10px;margin:14px 0}
.tile{background:var(--s1);border:1px solid var(--h);border-radius:8px;padding:10px 12px}.tile .l{font-size:12px;color:var(--m)}.tile .v{font-size:22px;font-weight:600}
.tw{max-height:460px;overflow:auto;border:1px solid var(--h);border-radius:8px;background:var(--s1);margin:6px 0 12px}
table{border-collapse:collapse;width:100%;font-size:12.5px}th,td{padding:5px 8px;border-bottom:1px solid var(--h);text-align:left;vertical-align:top}
th{position:sticky;top:0;background:var(--s2)}td.n,th.n{text-align:right;font-variant-numeric:tabular-nums}
code{font-size:12px;background:var(--s2);padding:0 4px;border-radius:4px}.note{background:var(--s1);border:1px solid var(--h);border-left:4px solid var(--a);border-radius:8px;padding:10px 14px}
svg{width:100%;max-width:760px;height:auto;display:block;margin:6px 0}svg .bar{fill:var(--a)}svg .lab,svg .val{fill:var(--t2);font-size:11px}
nav a{margin-right:14px}"""
    page = f"""<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>TaxTriage in-silico datasets</title><style>{css}</style></head><body><main>
<h1>In-silico datasets</h1><div class="muted">TaxTriage · made {made}</div>
<nav class="muted" style="margin-top:8px"><a href="#datasets">Datasets</a><a href="#communities">Simulated communities</a><a href="#series">Series</a><a href="#settings">Settings</a><a href="#next">Next steps</a></nav>
<div class="tiles">{''.join(f'<div class="tile"><div class="l">{k}</div><div class="v">{v}</div></div>' for k, v in tiles)}</div>
<h2 id="datasets">Datasets</h2><p class="muted">Every dataset this run made. "Target" and "Actual" come from the subsample / spike-in manifests;
"Reads" is counted from the FASTQ (read pairs for paired data; files over {a.count_max_mb:.0f} MB are not counted).</p>
{table(["Dataset", "Source sample", "Kind", "Platform", "Layout", "Target", "Actual", "Reads", "Files"], ds_table, num=(5, 6, 7)) if ds_table else '<p>No datasets.</p>'}
<h2 id="communities">Simulated communities</h2><p class="muted">What each source sample's reads were simulated from: the truth for any run on these reads.</p>
{''.join(comm_html) or '<p class="muted">No simulated community (spike-in or background series only).</p>'}
<h2 id="series">Subsample and spike-in series</h2>{''.join(series_html) or '<p class="muted">No series (no --sim_subsample / --spikein_sheet / --background_reads).</p>'}
<h2 id="settings">Settings</h2>{table(["Parameter", "Value"], set_rows) if set_rows else '<p class="muted">Not recorded.</p>'}
<h2 id="next">Next steps</h2><div class="note">{next_steps}</div>
</main></body></html>"""
    with open(a.prefix + ".html", "w") as fh:
        fh.write(page)
    md = [f"# In-silico datasets\n\nTaxTriage · made {made}\n",
          "| " + " | ".join(k for k, _ in tiles) + " |\n|" + "---|" * len(tiles) + "\n| " + " | ".join(str(v) for _, v in tiles) + " |\n",
          "## Datasets\n", md_table(["Dataset", "Source sample", "Kind", "Platform", "Layout", "Target", "Actual", "Reads", "Files"], ds_table) + "\n",
          "## Simulated communities\n", "\n".join(comm_md) or "None.\n",
          "## Subsample and spike-in series\n", "\n".join(series_md) or "None.\n",
          "## Settings\n", md_table(["Parameter", "Value"], set_rows) + "\n" if set_rows else "Not recorded.\n",
          "## Next steps\n", re.sub(r"<[^>]+>", "`", next_steps).replace("``", "`") + "\n"]
    with open(a.prefix + ".md", "w") as fh:
        fh.write("\n".join(md))
    print(f"[insilico_summary] {len(datasets)} datasets, {len(truth)} communities, {len(manifests)} manifest rows -> "
          f"{a.prefix}.html, {a.prefix}.md, insilico_samplesheet.csv")


if __name__ == "__main__":
    main()
