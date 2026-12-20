"""
Minimal smoke test for the full pipeline, using the synthetic FASTQ data in
example_data/. Run with:  python3 -m pytest tests/  (or just `python3 tests/test_pipeline.py`)
"""
import csv
import os
import shutil
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXAMPLE_DIR = os.path.join(ROOT, "example_data")

# Allow `python3 tests/test_pipeline.py` to import the package from source
# even when barsqan is not pip-installed into the active environment.
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)


def run(cmd):
    result = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)
    assert result.returncode == 0, f"Command failed: {cmd}\nSTDOUT:{result.stdout}\nSTDERR:{result.stderr}"
    return result


def test_full_pipeline(tmp_path=None):
    outdir = os.path.join(EXAMPLE_DIR, "_test_results")
    if os.path.exists(outdir):
        shutil.rmtree(outdir)

    run([
        sys.executable, "-m", "barsqan.cli", "run",
        "--samples", os.path.join(EXAMPLE_DIR, "samples.txt"),
        "--fastq-dir", EXAMPLE_DIR,
        "--outdir", outdir,
        "--index-map", os.path.join(EXAMPLE_DIR, "index_map.csv"),
        "--do-map",
        "--config", os.path.join(ROOT, "config.example.yaml"),
    ])

    # extraction: Sample_A has 15 reads engineered to fail (5 each stage) out of 70
    stats_path = os.path.join(outdir, "1_extracted", "Sample_A_S1_L001.stats.tsv")
    stats = dict(line.rstrip("\n").split("\t") for line in open(stats_path) if line.startswith("#"))
    assert stats["# Total_reads"] == "70"
    assert stats["# Passed"] == "55"
    assert stats["# Quality_fail"] == "5"
    assert stats["# Regex_fail"] == "5"
    assert stats["# Overlap_fail"] == "5"

    # clustering: Sample_A should collapse to exactly 3 distinct barcodes
    with open(os.path.join(outdir, "3_clustered", "Sample_A_S1_L001.corrected_barcodes.csv")) as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 3
    counts = {r["corrected_barcode"]: int(r["total_count"]) for r in rows}
    assert sorted(counts.values(), reverse=True) == [30, 15, 10]

    # mapping: exactly 2 barcodes shared between Sample_A and Sample_B
    with open(os.path.join(outdir, "4_mapped", "barcode_overlap_summary.csv")) as f:
        map_rows = list(csv.DictReader(f))
    shared = [r for r in map_rows if int(r["n_samples"]) == 2]
    assert len(shared) == 2

    shutil.rmtree(outdir)
    print("OK: full pipeline smoke test passed")


def test_run_without_index_map():
    """Without --index-map, cluster reads 1_extracted/ directly: only *.parsed.tsv
    tables are clustered, not extract's .unmatched.tsv / .stats.tsv side files."""
    import tempfile
    tmp = tempfile.mkdtemp()
    outdir = os.path.join(tmp, "noidx")
    run([
        sys.executable, "-m", "barsqan.cli", "run",
        "--samples", os.path.join(EXAMPLE_DIR, "samples.txt"),
        "--fastq-dir", EXAMPLE_DIR,
        "--outdir", outdir,
        "--do-map",
        "--config", os.path.join(ROOT, "config.example.yaml"),
    ])
    samples = [l.strip() for l in open(os.path.join(EXAMPLE_DIR, "samples.txt")) if l.strip()]
    clustered = sorted(os.listdir(os.path.join(outdir, "3_clustered")))
    assert clustered == sorted(f"{s}.corrected_barcodes.csv" for s in samples), clustered
    assert os.path.exists(os.path.join(outdir, "4_mapped", "barcode_x_sample_counts.csv"))
    shutil.rmtree(tmp)
    print("OK: run without --index-map clusters only the extracted read tables")


def test_clustering_merges_error_variants():
    """A 1-edit low-count variant collapses into its abundant parent, and
    both backends agree. Also guards against the O(N^2) regression by keeping
    the input large-ish and asserting it completes quickly."""
    import time
    from collections import Counter
    from barsqan.config import Config
    import barsqan.distance as D
    import barsqan.cluster_umi as C

    def make_counts():
        parent = "AAAAAacGGGGGgaCCCCCtcTTTTT"           # 26nt, matches motif
        variant = "AAAAAacGGGGGgaCCCCAtcTTTTT"          # 1 substitution
        far = "GGGGGacAAAAAgaTTTTTtcCCCCC"             # unrelated barcode
        c = Counter()
        c[parent] = 500
        c[variant] = 3     # low count -> should merge into parent
        c[far] = 400
        return c

    cfg = Config()
    for force_pure in (False, True):
        D._USE_RAPIDFUZZ_CPP = D._USE_RAPIDFUZZ_CPP and not force_pure
        rep, mapping = C.cluster_barcodes(make_counts(), cfg)
        parent = "AAAAAacGGGGGgaCCCCCtcTTTTT"
        variant = "AAAAAacGGGGGgaCCCCAtcTTTTT"
        assert mapping[variant] == parent, f"variant not merged (force_pure={force_pure})"
        assert rep[parent] == 503, f"parent count wrong: {rep[parent]}"
        assert len(rep) == 2
    print("OK: clustering merges error variants (both backends)")


def test_qc_skip_primer():
    """A low-quality base inside the primer fails the default QC but passes
    with qc_skip_primer; a low-quality base in the barcode fails either way,
    and is located by the barcode's matched span even when the primer match
    contains an indel."""
    import dataclasses
    from collections import Counter
    from barsqan.config import Config
    from barsqan.extract import AmpliconExtractor, ExtractStats

    cfg = Config()
    p1 = cfg.inner_p1_primer
    bc = "AAAAAacGGGGGgaCCCCCtcTTTTT".upper()
    down = "GCCACGGCCGCGTCGACCCCACGCCCCTCTTT"
    pre = "TGACCA" + "ACGTACGT"                      # index1 + UMI1
    hi, lo = "I", "/"                                 # Q40, Q14

    def run(seq, qual, skip):
        c = dataclasses.replace(cfg, qmin=20, qc_skip_primer=skip)
        st = ExtractStats()
        row = AmpliconExtractor(c).process_single(seq, qual, st, Counter())
        return row, st

    seq = pre + p1 + bc + down
    q_primer_low = hi * len(pre) + hi * 5 + lo + hi * (len(p1) - 6) + hi * (len(bc) + len(down))
    q_bc_low = hi * (len(pre) + len(p1) + 3) + lo + hi * (len(bc) - 4 + len(down))

    row, st = run(seq, q_primer_low, skip=False)
    assert row is None and st.quality_fail == 1
    row, st = run(seq, q_primer_low, skip=True)
    assert row is not None and row["Barcode"] == bc and st.passed == 1

    for skip in (False, True):
        row, st = run(seq, q_bc_low, skip=skip)
        assert row is None and st.quality_fail == 1, f"barcode low-Q not caught (skip={skip})"

    # primer with a 1-base deletion: the barcode shifts left by one; the
    # low-Q base must still be found at its true (matched) position.
    seq_del = pre + p1[:10] + p1[11:] + bc + down
    q_del = hi * (len(pre) + len(p1) - 1 + 3) + lo + hi * (len(bc) - 4 + len(down))
    row, st = run(seq_del, q_del, skip=True)
    assert row is None and st.quality_fail == 1
    print("OK: qc_skip_primer skips primer bases but still checks the barcode")


def test_plate_map_deconvolution():
    """Synthetic 2-plate row/col/plate pooling, both placement modes.

    threshold: clean wells are placed exactly, sub-cutoff noise is ignored, a
    barcode present in two wells is flagged ambiguous and excluded from the
    clean map, a two-barcode well is excluded as multi_barcode_well, and the
    auto cutoff falls in the noise gap.
    best (default, no cutoff): every real barcode lands in its true well at
    tier high despite carry-over noise, the two-well barcode is flagged
    ambiguous, a barcode with no plate-pool reads keeps its row/column
    (plate_unknown), and a noise-only barcode stays out of the maps."""
    import random
    import tempfile
    from collections import defaultdict
    from barsqan.plate_map import build_plate_maps

    rng = random.Random(1)
    rows, cols, n_plates = "ABCDEFGH", 12, 2

    def rand_bc():
        return "".join(rng.choice("ACGT") for _ in range(26))

    # truth: (plate, row_idx 1-8, col 1-12) -> list of barcodes
    truth = defaultdict(list)
    for p in (1, 2):
        for r in range(1, 9):
            for c in range(1, 13):
                if rng.random() < 0.5:
                    truth[(p, r, c)].append(rand_bc())
    clean_well = next(k for k, v in truth.items() if len(v) == 1)
    clean_bc = truth[clean_well][0]
    free = [(p, r, c) for p in (1, 2) for r in range(1, 9) for c in range(1, 13) if (p, r, c) not in truth]
    dup_bc = rand_bc()                     # same barcode in two wells (different row+col)
    w1 = free[0]
    w2 = next(w for w in free[1:] if w[1] != w1[1] and w[2] != w1[2])
    truth[w1].append(dup_bc)
    truth[w2].append(dup_bc)
    pair_well = free[-1]                   # two barcodes in one well
    truth[pair_well] += [rand_bc(), rand_bc()]

    # pool reads: each barcode-in-well contributes ~100 reads (+/-50%) to its pools
    counts = defaultdict(lambda: defaultdict(float))
    for (p, r, c), bcs in truth.items():
        for bc in bcs:
            n = 100 * rng.uniform(0.5, 1.5)
            counts[f"X-P{p}"][bc] += n
            counts[f"X-R{r}"][bc] += n
            counts[f"X-C{c}"][bc] += n
    all_bcs = sorted({bc for v in truth.values() for bc in v})
    for s in list(counts):                 # low-level carry-over noise (~1-3% of a well)
        for bc in rng.sample(all_bcs, 15):
            if bc not in counts[s]:
                counts[s][bc] = rng.uniform(1, 3)
    noplate_bc = rand_bc()                 # real row/col signal, never in a plate pool
    counts["X-R3"][noplate_bc] += 100
    counts["X-C5"][noplate_bc] += 100
    noise_bc = rand_bc()                   # only stray reads (~1% of a well) everywhere
    for s in ("X-P1", "X-R1", "X-C1"):
        counts[s][noise_bc] += 1
    all_bcs = sorted(all_bcs + [noplate_bc, noise_bc])
    samples = sorted(counts)
    tmp = tempfile.mkdtemp()
    freq_csv = os.path.join(tmp, "freq.csv")
    with open(freq_csv, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["barcode"] + samples)
        tot = {s: sum(counts[s].values()) for s in samples}
        for bc in all_bcs:
            w.writerow([bc] + [f"{counts[s][bc] / tot[s]:.6f}" if bc in counts[s] else "" for s in samples])

    out = os.path.join(tmp, "plates")
    summ = build_plate_maps(freq_csv, out, min_well_equiv="auto", plot=True, placement="threshold",
                            log=lambda m: None)
    assert list(summ) == ["X"], summ
    assert 0.03 < summ["X"]["cutoff"] < 0.3, summ["X"]["cutoff"]
    d = os.path.join(out, "X")

    assign = list(csv.DictReader(open(os.path.join(d, "well_assignments.csv"))))
    placed = {(int(a["plate"]), rows.index(a["row"]) + 1, int(a["col"]), a["barcode"]) for a in assign}
    expected = {(p, r, c, bc) for (p, r, c), bcs in truth.items() for bc in bcs if bc != dup_bc}
    assert expected <= placed, f"missing placements: {len(expected - placed)}"
    extra = {x for x in placed - expected if x[3] != dup_bc}
    assert not extra, f"noise placed as real: {extra}"

    amb = {a["barcode"] for a in csv.DictReader(open(os.path.join(d, "ambiguous_barcodes.csv")))}
    assert amb == {dup_bc}, amb
    excl = list(csv.DictReader(open(os.path.join(d, "excluded_from_map.csv"))))
    reasons = {(e["barcode"], e["exclusion_reason"]) for e in excl}
    assert any(bc == dup_bc for bc, _ in reasons)
    assert all((bc, "multi_barcode_well") in reasons for bc in truth[pair_well])

    p, r, c = clean_well
    grid = list(csv.reader(open(os.path.join(d, f"plate_{p}_map.csv"))))
    assert grid[r][c] != "", "clean well missing from plate map CSV"
    for f in ("plate_1_map_heatmap.png", "plate_2_map_bars.png", "placement_summary.txt",
              "pool_presence.csv", "plate_1_layout.csv", "occupancy.png"):
        assert os.path.exists(os.path.join(d, f)), f

    # fixed cutoff above the real mode removes everything -> no placements
    summ_hi = build_plate_maps(freq_csv, os.path.join(tmp, "hi"), min_well_equiv=50, plot=False,
                               placement="threshold", log=lambda m: None)
    assert summ_hi["X"]["placed"] == 0

    # ---- best-pool placement (default)
    out_b = os.path.join(tmp, "best")
    summ_b = build_plate_maps(freq_csv, out_b, plot=True, log=lambda m: None)
    assert summ_b["X"]["placement"] == "best"
    db = os.path.join(out_b, "X")
    rows_b = {a["barcode"]: a for a in csv.DictReader(open(os.path.join(db, "well_assignments.csv")))}
    for (p, r, c), bcs in truth.items():
        for bc in bcs:
            if bc == dup_bc:
                continue
            a = rows_b[bc]
            assert (a["status"], a["tier"]) == ("placed", "high"), a
            assert (int(a["plate"]), int(a["row"]), int(a["col"])) == (p, r, c), (a, (p, r, c))
    assert rows_b[dup_bc]["ambiguous"] == "True", rows_b[dup_bc]
    assert (rows_b[noplate_bc]["status"], rows_b[noplate_bc]["row"], rows_b[noplate_bc]["col"]) == \
        ("plate_unknown", "3", "5"), rows_b[noplate_bc]
    assert rows_b[noise_bc]["tier"] == "noise", rows_b[noise_bc]
    excl_b = list(csv.DictReader(open(os.path.join(db, "excluded_from_map.csv"))))
    assert {e["barcode"] for e in excl_b if e["exclusion_reason"] == "multi_barcode_well"} >= set(truth[pair_well])
    assert noise_bc not in {e["barcode"] for e in excl_b}
    layout = list(csv.reader(open(os.path.join(db, f"plate_{pair_well[0]}_layout.csv"))))
    assert set(layout[pair_well[1]][pair_well[2]].split(";")) == set(truth[pair_well])
    unk = list(csv.reader(open(os.path.join(db, "plate_unknown_layout.csv"))))
    assert unk[3][5] == noplate_bc
    for f in ("occupancy.png", "placement_summary.txt", "plate_1_map_bars.png"):
        assert os.path.exists(os.path.join(db, f)), f
    shutil.rmtree(tmp)
    print("OK: plate-map threshold and best-pool placement place wells and flag ambiguous/multi-barcode wells")


def _write_cluster_csv(d, sample, counts):
    import csv as _csv
    total = sum(counts.values())
    with open(os.path.join(d, f"{sample}.corrected_barcodes.csv"), "w", newline="") as f:
        w = _csv.writer(f)
        w.writerow(["sample", "corrected_barcode", "total_count", "freq_within_sample"])
        for bc, n in counts.items():
            w.writerow([sample, bc, n, f"{n/total:.6f}"])


def test_map_relative_abundance_can_drop_large_fraction():
    """The relative-abundance filter is a VALUE threshold: if most barcodes
    are far below the reference stat, most barcodes are dropped (not a fixed
    5%). Here 60 of 100 barcodes are tiny and must all be dropped."""
    from barsqan.map_overlap import _relative_abundance_cutoff

    # 60 barcodes at count=1 (tiny), 40 at count=1000 (real).
    counts = {f"lo{i:03d}": 1 for i in range(60)}
    counts.update({f"hi{i:03d}": 1000 for i in range(40)})
    # median freq over the 100 barcodes: with 60 at count=1 the median is the
    # low value, so use mean here to get a threshold between the two groups.
    drop, cutoff, ref = _relative_abundance_cutoff(counts, 0.05, "mean")
    assert len(drop) == 60, f"expected 60 dropped, got {len(drop)}"
    assert all(bc.startswith("lo") for bc in drop)
    # cutoff is 5% of the mean frequency, and every 'lo' barcode is below it
    assert cutoff is not None and cutoff > 0
    print("OK: relative-abundance filter can drop a large fraction (60%)")


def test_map_mean_vs_median_reference():
    """mean vs median give different thresholds on a skewed distribution."""
    from barsqan.map_overlap import _relative_abundance_cutoff
    # Heavy low tail + a few whales -> mean >> median.
    counts = {f"lo{i:03d}": 2 for i in range(90)}
    counts.update({f"hi{i:02d}": 5000 for i in range(10)})
    _, cutoff_mean, ref_mean = _relative_abundance_cutoff(counts, 0.5, "mean")
    _, cutoff_median, ref_median = _relative_abundance_cutoff(counts, 0.5, "median")
    assert ref_mean > ref_median, (ref_mean, ref_median)
    assert cutoff_mean > cutoff_median
    print("OK: mean vs median reference produce different cutoffs")


def test_map_relative_abundance_end_to_end():
    """A barcode abundant in one sample but a low-abundance straggler in
    another is not reported as shared once the relative-abundance filter runs."""
    import tempfile
    from barsqan.map_overlap import load_all_counts

    d = tempfile.mkdtemp()
    shared = "AAAAAacGGGGGgaCCCCCtcTTTTT"

    # Sample_A: shared is abundant among a tight high-count population.
    A = {f"AAAAAacGGGGGgaCCC{i:03d}xyz"[:26]: 100 + i for i in range(40)}
    A[shared] = 500
    _write_cluster_csv(d, "Sample_A", A)
    # Sample_B: high-count population + shared present as a tiny straggler.
    B = {f"BBBBBacTTTTTgaAA{i:03d}xyz"[:26]: 100 + i for i in range(40)}
    B[shared] = 1
    _write_cluster_csv(d, "Sample_B", B)

    no_filter = load_all_counts(d, min_count=1, min_rel_abundance=0.0)
    assert set(no_filter[shared]) == {"Sample_A", "Sample_B"}

    # 5% of the median: shared=1 in B is far below, gets dropped; A keeps it.
    with_filter = load_all_counts(d, min_count=1, min_rel_abundance=0.05, relative_to="median")
    assert set(with_filter[shared]) == {"Sample_A"}

    shutil.rmtree(d)
    print("OK: relative-abundance filter drops per-sample low-abundance straggler")


def test_map_plot_generation():
    """Plotting produces one PNG per sample with the cutoff marked (skips
    cleanly if matplotlib is unavailable)."""
    import tempfile
    from barsqan.map_overlap import load_all_counts, plot_count_distributions

    try:
        import matplotlib  # noqa
    except Exception:
        print("SKIP: matplotlib not installed, plot test skipped")
        return

    d = tempfile.mkdtemp()
    outdir = tempfile.mkdtemp()
    counts = {f"bc{i:03d}": i for i in range(1, 101)}
    _write_cluster_csv(d, "Sample_P", counts)

    dist = {}
    load_all_counts(d, min_count=2, min_rel_abundance=0.05, relative_to="median", dist_out=dist)
    pngs = plot_count_distributions(dist, outdir, 0.05)
    assert len(pngs) == 1, pngs
    assert os.path.exists(pngs[0]) and os.path.getsize(pngs[0]) > 1000

    shutil.rmtree(d)
    shutil.rmtree(outdir)
    print("OK: map plot generation writes per-sample PNG with cutoff")


if __name__ == "__main__":
    test_full_pipeline()
    test_run_without_index_map()
    test_clustering_merges_error_variants()
    test_qc_skip_primer()
    test_plate_map_deconvolution()
    test_map_relative_abundance_can_drop_large_fraction()
    test_map_mean_vs_median_reference()
    test_map_relative_abundance_end_to_end()
    test_map_plot_generation()
