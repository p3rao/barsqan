"""
Step 5 (optional): deconvolve row/column/plate pools into 96-well plate maps.

Pooling design: every well of every plate is pooled three ways -- into its
plate pool (P1..Pn), its row pool (R1..R8, one per row across all plates)
and its column pool (C1..C12, one per column across all plates). A barcode
found in plate pool p, row pool r and column pool c is placed in well
(p, row r, col c).

Input is `barcode_x_sample_freq.csv` from the `map` step. Sample names are
parsed with --pool-regex (default: "<prefix>-<R|C|P><number>", e.g.
"A-4-R3", "Aplus1-C12", "Aplus1-P2"); every prefix that has all three pool
kinds gets its own set of plate maps in <outdir>/<prefix>/.

Presence cutoff ("well-equivalents")
------------------------------------
A pool's expected frequency for a barcode carried by a single well is
1 / (wells in that pool): 1/(12*n_plates) for a row pool, 1/(8*n_plates)
for a column pool, 1/96 for a plate pool. Frequencies are therefore
compared in well-equivalents, WE = freq * wells_in_pool, so one cutoff
works for all three pool kinds: real single-well barcodes sit near WE = 1
and carry-over / index-hopping / sequencing-error noise sits one to two
orders of magnitude lower. A barcode is called present in a pool only if
WE >= --min-well-equiv. With "auto" (default) the cutoff is the density
minimum (Gaussian KDE of log10 WE, all pools of the prefix together)
between 0.03 and 0.3 WE, i.e. the trough between the noise and the
real-barcode modes.

Placement (same rules as the original make_plate_maps.py)
--------------------------------------------------------
After the cutoff each barcode may have zero, one or several Plate / Row /
Col pools. Barcodes missing an entire group are dropped. Every
(plate, row, col) combination of the remaining barcodes is a candidate
placement with well_freq = plate_freq * row_freq * col_freq; barcodes with
more than one value in any group are flagged ambiguous. The per-plate CSV
maps only keep clean 1 barcode : 1 well assignments (barcodes placed in
more than one well, and wells holding more than one barcode, are left
blank and listed in excluded_from_map.csv).

Outputs per prefix (in <outdir>/<prefix>/):
  plate_<N>_map.csv, plate_<N>_map_heatmap.png, plate_<N>_map_bars.png,
  well_assignments.csv, dropped_barcodes.csv, ambiguous_barcodes.csv,
  excluded_from_map.csv, pool_presence.csv (WE per barcode x pool, with
  the presence call), and cutoff_summary.txt (cutoff and per-pool counts).
"""
from __future__ import annotations

import csv
import math
import os
import re
import sys
from collections import defaultdict
from itertools import product
from typing import Dict, List, Optional, Tuple

ROWS = list("ABCDEFGH")
NROWS, NCOLS = 8, 12
DEFAULT_POOL_REGEX = r"^(?P<prefix>.+)-(?P<kind>[RCP])(?P<num>\d+)$"
KIND_NAME = {"P": "plate", "R": "row", "C": "col"}
AUTO_WINDOW = (math.log10(0.03), math.log10(0.3))
AUTO_FALLBACK = 0.1


# ----------------------------------------------------------------- input
def read_freq_matrix(path: str) -> Tuple[List[str], List[str], Dict[str, Dict[str, float]]]:
    """Return (barcodes, samples, {sample: {barcode: freq}}) from barcode_x_sample_freq.csv."""
    with open(path, newline="") as f:
        reader = csv.reader(f)
        header = next(reader)
        samples = header[1:]
        barcodes: List[str] = []
        freqs: Dict[str, Dict[str, float]] = {s: {} for s in samples}
        for row in reader:
            bc = row[0]
            barcodes.append(bc)
            for s, v in zip(samples, row[1:]):
                if v not in ("", "0", "0.0", "0.000000"):
                    freqs[s][bc] = float(v)
    return barcodes, samples, freqs


def group_pools(samples: List[str], pool_regex: str) -> Dict[str, Dict[str, Dict[int, str]]]:
    """{prefix: {"plate"|"row"|"col": {pool_number: sample_name}}}"""
    rx = re.compile(pool_regex)
    groups: Dict[str, Dict[str, Dict[int, str]]] = defaultdict(lambda: {"plate": {}, "row": {}, "col": {}})
    for s in samples:
        m = rx.match(s)
        if not m:
            continue
        kind = KIND_NAME[m.group("kind").upper()]
        groups[m.group("prefix")][kind][int(m.group("num"))] = s
    return dict(groups)


def wells_per_pool(kind: str, n_plates: int) -> int:
    return {"plate": NROWS * NCOLS, "row": NCOLS * n_plates, "col": NROWS * n_plates}[kind]


# ---------------------------------------------------------------- cutoff
def auto_cutoff(log_we: List[float], bandwidth: float = 0.12) -> Tuple[float, str]:
    """Density trough of log10(well-equivalents) inside AUTO_WINDOW.

    Returns (cutoff_in_WE, note)."""
    if len(log_we) < 10:
        return AUTO_FALLBACK, f"too few values ({len(log_we)}); fallback {AUTO_FALLBACK}"
    lo, hi = AUTO_WINDOW
    grid = [lo + i * (hi - lo) / 200 for i in range(201)]
    norm = 1.0 / (len(log_we) * bandwidth * math.sqrt(2 * math.pi))

    def density(x):
        return norm * sum(math.exp(-0.5 * ((x - v) / bandwidth) ** 2) for v in log_we)

    dens = [density(x) for x in grid]
    i_min = min(range(len(grid)), key=lambda i: dens[i])
    peak_real = density(0.0)
    note = (f"KDE trough at log10(WE)={grid[i_min]:.2f}; density there is "
            f"{dens[i_min] / peak_real:.1%} of the density at WE=1" if peak_real > 0 else "")
    if i_min in (0, len(grid) - 1):
        note += " (trough at search-window edge: no clear gap between noise and real barcodes)"
    return 10 ** grid[i_min], note


# ------------------------------------------------------------- placement
def place_barcodes(present: Dict[str, Dict[str, Dict[int, float]]]):
    """Port of make_plate_maps.py placement logic.

    present: {barcode: {"plate": {n: freq}, "row": {n: freq}, "col": {n: freq}}}
    Returns (records, dropped, ambiguous).
    """
    records, dropped, ambiguous = [], [], []
    for bc in sorted(present):
        g = present[bc]
        plates = sorted(g["plate"].items())
        rows_ = sorted(g["row"].items())
        cols_ = sorted(g["col"].items())
        missing = [name for name, v in (("Plate", plates), ("Row", rows_), ("Col", cols_)) if not v]
        if missing:
            dropped.append({"barcode": bc, "missing_group": ",".join(missing)})
            continue
        is_amb = len(plates) > 1 or len(rows_) > 1 or len(cols_) > 1
        if is_amb:
            ambiguous.append({"barcode": bc, "n_plate_values": len(plates),
                              "n_row_values": len(rows_), "n_col_values": len(cols_)})
        for (p, pv), (r, rv), (c, cv) in product(plates, rows_, cols_):
            if not (1 <= r <= NROWS and 1 <= c <= NCOLS):
                dropped.append({"barcode": bc,
                                "missing_group": f"row/col out of range (Row-{r}, Col-{c})"})
                continue
            records.append({"barcode": bc, "plate": p, "row": ROWS[r - 1], "col": c,
                            "well": f"{ROWS[r - 1]}{c}", "plate_freq": pv, "row_freq": rv,
                            "col_freq": cv, "well_freq": pv * rv * cv, "ambiguous": is_amb})
    return records, dropped, ambiguous


def exclusions(records):
    """Rows to keep out of the clean CSV maps, with the reason."""
    bc_wells = defaultdict(set)
    well_bcs = defaultdict(set)
    for r in records:
        bc_wells[r["barcode"]].add((r["plate"], r["well"]))
        well_bcs[(r["plate"], r["row"], r["col"])].add(r["barcode"])
    dup = {bc for bc, w in bc_wells.items() if len(w) > 1}
    multi = {k for k, b in well_bcs.items() if len(b) > 1}
    reasons = []
    for r in records:
        d = r["barcode"] in dup
        m = (r["plate"], r["row"], r["col"]) in multi
        reasons.append("duplicate_barcode_and_multi_barcode_well" if d and m else
                       "duplicate_barcode_across_wells" if d else
                       "multi_barcode_well" if m else None)
    return reasons, len(dup), len(multi)


# --------------------------------------------------------------- writers
def _write_rows(path, rows, fields):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)


ASSIGN_FIELDS = ["barcode", "plate", "row", "col", "well", "plate_freq", "row_freq",
                 "col_freq", "well_freq", "ambiguous"]


def _plate_grid(records, plate) -> List[List[Optional[float]]]:
    grid = [[None] * NCOLS for _ in ROWS]
    for r in records:
        if r["plate"] == plate:
            grid[ROWS.index(r["row"])][r["col"] - 1] = r["well_freq"]
    return grid


def _write_grid_csv(path, grid):
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow([""] + [str(c) for c in range(1, NCOLS + 1)])
        for letter, vals in zip(ROWS, grid):
            w.writerow([letter] + ["" if v is None else repr(v) for v in vals])


# ----------------------------------------------------------------- plots
def kink_transform(ratios, break_ratio):
    """Linear up to break_ratio, sqrt-compressed above (visual axis 'kink')."""
    return [x if x <= break_ratio else break_ratio + math.sqrt(x - break_ratio) for x in ratios]


def _percentile(values, q):
    v = sorted(values)
    if not v:
        return 0.0
    k = (len(v) - 1) * q / 100.0
    lo, hi = math.floor(k), math.ceil(k)
    return v[lo] + (v[hi] - v[lo]) * (k - lo)


def _color_map(ambiguous_barcodes):
    import matplotlib
    palette = []
    for name in ("tab20", "tab20b", "tab20c", "Set1", "Dark2"):
        cmap = matplotlib.colormaps[name]
        palette += [matplotlib.colors.to_hex(cmap(i)) for i in range(cmap.N)]
    return {bc: palette[i % len(palette)] for i, bc in enumerate(sorted(ambiguous_barcodes))}


def plot_heatmap(grid, title, out_path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    z = np.array([[np.nan if v is None else v for v in row] for row in grid], dtype=float)
    fig, ax = plt.subplots(figsize=(8, 5.5))
    im = ax.imshow(np.ma.masked_invalid(z), cmap="viridis", aspect="auto")
    ax.set_xticks(range(NCOLS), [str(c) for c in range(1, NCOLS + 1)])
    ax.set_yticks(range(NROWS), ROWS)
    ax.set_xlabel("Column")
    ax.set_ylabel("Row")
    ax.set_title(title, fontsize=10)
    fig.colorbar(im, ax=ax, label="Summed barcode freq")
    fig.tight_layout()
    fig.savefig(out_path, dpi=200)
    plt.close(fig)


def plot_bar_grid(plate_records, title, colors, gray, min_freq, break_ratio, max_t, out_path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    wells = defaultdict(list)
    for r in plate_records:
        wells[(r["row"], r["col"])].append(r)
    fig, axes = plt.subplots(NROWS, NCOLS, figsize=(16, 10.5), sharey=True,
                             gridspec_kw=dict(wspace=0.04, hspace=0.08))
    for ri, letter in enumerate(ROWS):
        for ci in range(NCOLS):
            ax = axes[ri][ci]
            ax.set_xticks([])
            ax.set_yticks([])
            ax.set_ylim(0, max_t * 1.35)
            ax.axhline(break_ratio, ls=":", color="gray", lw=0.8)
            if ri == 0:
                ax.set_title(str(ci + 1), fontsize=11)
            if ci == 0:
                ax.set_ylabel(letter, rotation=0, fontsize=13, labelpad=12, va="center")
            sub = sorted(wells.get((letter, ci + 1), []), key=lambda r: r["barcode"])
            if not sub:
                continue
            ys = kink_transform([r["well_freq"] / min_freq for r in sub], break_ratio)
            cs = [colors.get(r["barcode"], gray) for r in sub]
            xs = list(range(len(sub)))
            ax.bar(xs, ys, color=cs, edgecolor="black", linewidth=1.0, width=0.8)
            ax.set_xlim(-0.6, max(len(sub), 1) - 0.4)
            for x, y, c, r in zip(xs, ys, cs, sub):
                ax.text(x, y, f"{r['well_freq']:.2g}", ha="center", va="bottom", fontsize=5,
                        color=c, clip_on=False)
    fig.suptitle(title, fontsize=10)
    fig.savefig(out_path, dpi=200, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------- driver
def build_plate_maps(
    freq_csv: str,
    outdir: str,
    min_well_equiv="auto",
    pool_regex: str = DEFAULT_POOL_REGEX,
    n_plates: Optional[int] = None,
    plot: bool = True,
    log=lambda msg: print(msg, file=sys.stderr),
) -> Dict[str, dict]:
    """Build plate maps for every complete pool set in freq_csv. Returns per-prefix summaries."""
    _barcodes, samples, freqs = read_freq_matrix(freq_csv)
    groups = group_pools(samples, pool_regex)
    summaries = {}

    for prefix, pools in sorted(groups.items()):
        missing = [k for k in ("plate", "row", "col") if not pools[k]]
        if missing:
            log(f"[plate-map] {prefix}: no {'/'.join(missing)} pools among the samples, skipping")
            continue
        np_ = n_plates or max(pools["plate"])
        absent_rows = [n for n in range(1, NROWS + 1) if n not in pools["row"]]
        absent_cols = [n for n in range(1, NCOLS + 1) if n not in pools["col"]]
        absent_plates = [n for n in range(1, np_ + 1) if n not in pools["plate"]]

        # well-equivalents per (barcode, pool)
        we = []  # (barcode, kind, num, freq, WE)
        for kind in ("plate", "row", "col"):
            n_wells = wells_per_pool(kind, np_)
            for num, s in pools[kind].items():
                for bc, fq in freqs[s].items():
                    we.append((bc, kind, num, fq, fq * n_wells))

        if min_well_equiv == "auto":
            cutoff, note = auto_cutoff([math.log10(x[4]) for x in we if x[4] > 0])
            how = f"auto: {note}"
        else:
            cutoff, how = float(min_well_equiv), "user-supplied"

        out = os.path.join(outdir, prefix)
        os.makedirs(out, exist_ok=True)

        present: Dict[str, Dict[str, Dict[int, float]]] = defaultdict(
            lambda: {"plate": {}, "row": {}, "col": {}})
        per_pool = defaultdict(lambda: [0, 0])  # (kind,num) -> [kept, below]
        with open(os.path.join(out, "pool_presence.csv"), "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["barcode", "pool_kind", "pool", "sample", "freq", "well_equiv", "present"])
            for bc, kind, num, fq, x in sorted(we, key=lambda t: (t[0], t[1], t[2])):
                keep = x >= cutoff
                per_pool[(kind, num)][0 if keep else 1] += 1
                if keep:
                    present[bc][kind][num] = fq
                w.writerow([bc, kind, num, pools[kind][num], f"{fq:.6g}", f"{x:.4g}", keep])

        records, dropped, ambiguous = place_barcodes(present)
        reasons, n_dup, n_multi = exclusions(records)
        clean = [r for r, why in zip(records, reasons) if why is None]
        excluded = [dict(r, exclusion_reason=why) for r, why in zip(records, reasons) if why]

        _write_rows(os.path.join(out, "well_assignments.csv"), records, ASSIGN_FIELDS)
        _write_rows(os.path.join(out, "dropped_barcodes.csv"), dropped, ["barcode", "missing_group"])
        _write_rows(os.path.join(out, "ambiguous_barcodes.csv"), ambiguous,
                    ["barcode", "n_plate_values", "n_row_values", "n_col_values"])
        _write_rows(os.path.join(out, "excluded_from_map.csv"), excluded,
                    ASSIGN_FIELDS + ["exclusion_reason"])

        plates = sorted({r["plate"] for r in records})
        clean_wells = {p: sum(1 for r in clean if r["plate"] == p) for p in plates}
        for p in plates:
            _write_grid_csv(os.path.join(out, f"plate_{p}_map.csv"), _plate_grid(clean, p))

        plotted = False
        if plot and records:
            try:
                import matplotlib  # noqa: F401
                plotted = True
            except ImportError:
                log("[plate-map] matplotlib not installed; skipping PNGs")
        if plotted:
            amb_bcs = {r["barcode"] for r in records if r["ambiguous"]}
            colors = _color_map(amb_bcs)
            wf = [r["well_freq"] for r in records if r["well_freq"] > 0]
            min_freq = min(wf)
            ratios = [x / min_freq for x in wf]
            break_ratio = _percentile(ratios, 85)
            max_t = kink_transform([max(ratios)], break_ratio)[0]
            for p in plates:
                plot_heatmap(_plate_grid(clean, p),
                             f"{prefix} plate {p} - well frequency (clean 1 barcode : 1 well only)",
                             os.path.join(out, f"plate_{p}_map_heatmap.png"))
                plot_bar_grid(
                    [r for r in records if r["plate"] == p],
                    f"{prefix} plate {p} - per-well barcode frequency (gray = unambiguous barcode; "
                    f"colored = ambiguous, same color = same barcode across wells/plates)\n"
                    f"bar height = well freq / smallest well freq; dotted line = {break_ratio:.1f}x, "
                    f"sqrt-compressed above; labels = well freq; presence cutoff {cutoff:.3g} well-equivalents",
                    colors, "#9e9e9e", min_freq, break_ratio, max_t,
                    os.path.join(out, f"plate_{p}_map_bars.png"))

        n_bc_placed = len({r["barcode"] for r in records})
        lines = [
            f"prefix\t{prefix}",
            f"freq_csv\t{os.path.abspath(freq_csv)}",
            f"n_plates\t{np_}",
            f"wells_per_pool\tplate={wells_per_pool('plate', np_)} row={wells_per_pool('row', np_)} "
            f"col={wells_per_pool('col', np_)}",
            f"min_well_equiv\t{cutoff:.4g}  ({how})",
            f"absent_pools\trows={absent_rows} cols={absent_cols} plates={absent_plates}",
            f"barcodes_placed\t{n_bc_placed}",
            f"barcodes_ambiguous\t{len(ambiguous)}",
            f"barcodes_dropped\t{len(dropped)}",
            f"placements\t{len(records)}",
            f"clean_1to1_wells\t{len(clean)}  " + " ".join(f"plate{p}={clean_wells[p]}" for p in plates),
            f"duplicate_barcodes\t{n_dup}",
            f"multi_barcode_wells\t{n_multi}",
            "",
            "pool_kind\tpool\tsample\tbarcodes_present\tbarcodes_below_cutoff",
        ]
        for kind in ("plate", "row", "col"):
            for num in sorted(pools[kind]):
                k, b = per_pool[(kind, num)]
                lines.append(f"{kind}\t{num}\t{pools[kind][num]}\t{k}\t{b}")
        with open(os.path.join(out, "cutoff_summary.txt"), "w") as f:
            f.write("\n".join(lines) + "\n")

        log(f"[plate-map] {prefix}: cutoff {cutoff:.3g} well-equivalents ({how})")
        if absent_rows or absent_cols or absent_plates:
            log(f"[plate-map] {prefix}: WARNING pools absent from input: rows={absent_rows} "
                f"cols={absent_cols} plates={absent_plates}; barcodes from those wells will be "
                f"dropped (missing group)")
        log(f"[plate-map] {prefix}: {n_bc_placed} barcodes placed ({len(ambiguous)} ambiguous), "
            f"{len(dropped)} dropped, {len(clean)} clean 1:1 wells -> {out}")
        summaries[prefix] = dict(cutoff=cutoff, placed=n_bc_placed, ambiguous=len(ambiguous),
                                 dropped=len(dropped), clean=len(clean), outdir=out)
    if not summaries:
        log("[plate-map] no complete plate/row/col pool sets found in "
            f"{freq_csv} (pool regex {pool_regex!r})")
    return summaries
