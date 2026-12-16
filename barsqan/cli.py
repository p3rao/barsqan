"""
Command-line interface for barsqan.

Subcommands:
  extract   - find sample FASTQ files, extract index/UMI/barcode -> {sample}.parsed.tsv
  filter    - filter parsed barcodes by expected internal index + motif re-check
  cluster   - collapse UMIs and cluster barcode sequencing-error variants
  map       - build a barcode x sample overlap matrix from cluster outputs
  plate-map - deconvolve row/column/plate pools from `map` output into 96-well plate maps
  run       - convenience pipeline: extract -> filter (optional) -> cluster -> map (optional)
              -> plate maps (optional, --make-plate-maps)

See README.md for a full walkthrough and `config.example.yaml` for every
tunable parameter.
"""
from __future__ import annotations

import argparse
import csv
import os
import sys

from .config import Config
from .fastq_io import find_sample_files
from .extract import extract_sample
from .filter_reads import filter_sample, load_expected_index_map, write_summaries, FilterCounts
from .cluster_umi import cluster_sample
from .map_overlap import load_all_counts, write_overlap_outputs, plot_count_distributions
from .plate_map import DEFAULT_NOISE_WE, DEFAULT_POOL_REGEX, PLACEMENTS, build_plate_maps


def _read_sample_names(path: str):
    with open(path) as f:
        return [line.strip() for line in f if line.strip() and not line.startswith("#")]


def cmd_extract(args):
    cfg = Config.from_yaml(args.config)
    sample_names = _read_sample_names(args.samples)
    sample_files = find_sample_files(sample_names, args.fastq_dir, mode=args.mode)

    os.makedirs(args.outdir, exist_ok=True)
    for sample, sf in sample_files.items():
        print(f"[extract] {sample} ({sf.mode}): R1={sf.r1}" + (f" R2={sf.r2}" if sf.r2 else ""), file=sys.stderr)
        stats = extract_sample(sf, cfg, args.outdir)
        print(f"[extract]   -> passed {stats.passed}/{stats.total_reads} ({stats.pass_fraction():.2%})", file=sys.stderr)


def cmd_filter(args):
    cfg = Config.from_yaml(args.config)
    expected_map = load_expected_index_map(args.index_map)

    per_sample_counts = {}
    for parsed_tsv in sorted(_glob_parsed(args.parsed_dir)):
        sample = os.path.basename(parsed_tsv).replace(".parsed.tsv", "")
        if sample not in expected_map:
            print(f"[filter] WARNING: no expected index for sample '{sample}', skipping", file=sys.stderr)
            continue
        counts = filter_sample(
            parsed_tsv, sample, expected_map[sample], cfg,
            kept_out_dir=os.path.join(args.outdir, "kept"),
            filtered_out_dir=os.path.join(args.outdir, "filtered"),
        )
        per_sample_counts[sample] = counts
        print(f"[filter] {sample}: kept={counts.kept} index_mismatch={counts.index_mismatch} motif_absent={counts.motif_absent}", file=sys.stderr)

    write_summaries(per_sample_counts, os.path.join(args.outdir, "filter_summary.csv"))


def _glob_parsed(parsed_dir):
    import glob
    return glob.glob(os.path.join(parsed_dir, "*.parsed.tsv"))


def _cluster_inputs(input_dir):
    """Read tables to cluster: *.kept.tsv (filter output) if present, else *.parsed.tsv
    (extract output), else any *.tsv. Files without a Barcode column (e.g. extract's
    .unmatched.tsv and .stats.tsv) are skipped."""
    import glob
    for pattern in ("*.kept.tsv", "*.parsed.tsv", "*.tsv"):
        candidates = sorted(glob.glob(os.path.join(input_dir, pattern)))
        if candidates:
            break
    files = []
    for path in candidates:
        with open(path, newline="") as f:
            fields = csv.DictReader(f, delimiter="\t").fieldnames or []
        if "Barcode" in fields:
            files.append(path)
        else:
            print(f"[cluster] skipping {os.path.basename(path)}: not a read table "
                  f"(no Barcode column)", file=sys.stderr)
    return files


def cmd_cluster(args):
    cfg = Config.from_yaml(args.config)
    os.makedirs(args.outdir, exist_ok=True)

    from .distance import backend_name
    print(f"[cluster] edit-distance backend: {backend_name()}", file=sys.stderr)
    input_files = _cluster_inputs(args.input_dir)
    if not input_files:
        print(f"[cluster] No barcode read tables (.kept.tsv / .parsed.tsv / .tsv with a "
              f"Barcode column) found in {args.input_dir}", file=sys.stderr)
        sys.exit(1)

    for tsv_path in input_files:
        base = os.path.basename(tsv_path)
        sample = base.replace(".kept.tsv", "").replace(".parsed.tsv", "").replace(".tsv", "")
        out_csv = os.path.join(args.outdir, f"{sample}.corrected_barcodes.csv")
        rep_counts = cluster_sample(tsv_path, sample, cfg, out_csv)
        print(f"[cluster] {sample}: {len(rep_counts)} corrected barcodes, {sum(rep_counts.values())} reads", file=sys.stderr)


def cmd_map(args):
    dist = {} if getattr(args, "plot", False) else None
    barcode_sample_counts = load_all_counts(
        args.counts_dir,
        min_count=args.min_count,
        min_rel_abundance=args.min_rel_abundance,
        relative_to=args.relative_to,
        dist_out=dist,
    )
    write_overlap_outputs(barcode_sample_counts, args.outdir)
    n_samples = len({s for c in barcode_sample_counts.values() for s in c})
    print(f"[map] {len(barcode_sample_counts)} distinct barcodes across {n_samples} samples -> {args.outdir}", file=sys.stderr)

    if dist is not None:
        pngs = plot_count_distributions(dist, args.outdir, args.min_rel_abundance)
        if pngs:
            print(f"[map] wrote {len(pngs)} distribution plot(s) -> {os.path.join(args.outdir, 'plots')}", file=sys.stderr)


def _well_equiv_arg(value: str):
    if value == "auto":
        return value
    try:
        v = float(value)
    except ValueError:
        raise argparse.ArgumentTypeError("must be 'auto' or a number")
    if v <= 0:
        raise argparse.ArgumentTypeError("must be > 0")
    return v


def _nonneg_float(value: str):
    try:
        v = float(value)
    except ValueError:
        raise argparse.ArgumentTypeError("must be a number")
    if v < 0:
        raise argparse.ArgumentTypeError("must be >= 0")
    return v


def cmd_plate_map(args, exit_if_none=True):
    summaries = build_plate_maps(
        args.freq_csv, args.outdir,
        min_well_equiv=args.min_well_equiv,
        pool_regex=args.pool_regex,
        n_plates=args.n_plates,
        plot=not args.no_plot,
        placement=args.placement,
        noise_well_equiv=args.noise_well_equiv,
    )
    if not summaries and exit_if_none:
        sys.exit(1)


def cmd_run(args):
    cfg_path = args.config
    extract_dir = os.path.join(args.outdir, "1_extracted")
    filter_dir = os.path.join(args.outdir, "2_filtered")
    cluster_dir = os.path.join(args.outdir, "3_clustered")
    map_dir = os.path.join(args.outdir, "4_mapped")

    extract_args = argparse.Namespace(
        config=cfg_path, samples=args.samples, fastq_dir=args.fastq_dir,
        outdir=extract_dir, mode=args.mode,
    )
    if args.make_plate_maps and not args.do_map:
        print("[run] --make-plate-maps requires --do-map", file=sys.stderr)
        sys.exit(2)

    cmd_extract(extract_args)

    cluster_input_dir = extract_dir
    if args.index_map:
        filter_args = argparse.Namespace(
            config=cfg_path, parsed_dir=extract_dir, index_map=args.index_map, outdir=filter_dir,
        )
        cmd_filter(filter_args)
        cluster_input_dir = os.path.join(filter_dir, "kept")
    else:
        print("[run] No --index-map given, skipping the internal-index filter step "
              "(clustering directly on extracted barcodes).", file=sys.stderr)

    cluster_args = argparse.Namespace(config=cfg_path, input_dir=cluster_input_dir, outdir=cluster_dir)
    cmd_cluster(cluster_args)

    if args.do_map:
        map_args = argparse.Namespace(
            counts_dir=cluster_dir, outdir=map_dir,
            min_count=args.map_min_count,
            min_rel_abundance=args.map_min_rel_abundance,
            relative_to=args.map_relative_to,
            plot=args.map_plot,
        )
        cmd_map(map_args)
    else:
        print("[run] --do-map not set, skipping cross-sample mapping step.", file=sys.stderr)

    if args.make_plate_maps:
        plate_args = argparse.Namespace(
            freq_csv=os.path.join(map_dir, "barcode_x_sample_freq.csv"),
            outdir=os.path.join(args.outdir, "5_plate_maps"),
            min_well_equiv=args.plate_min_well_equiv,
            pool_regex=args.plate_pool_regex,
            n_plates=args.plate_n_plates,
            placement=args.plate_placement,
            noise_well_equiv=args.plate_noise_well_equiv,
            no_plot=False,
        )
        cmd_plate_map(plate_args, exit_if_none=False)


def build_parser():
    p = argparse.ArgumentParser(prog="barsqan", description=__doc__)
    sub = p.add_subparsers(dest="command", required=True)

    common_cfg = dict(default=None, help="Optional YAML config overriding defaults in config.py")

    p_extract = sub.add_parser("extract", help="Extract index/UMI/barcode from FASTQ files for each sample")
    p_extract.add_argument("--samples", required=True, help="Text file, one sample name per line")
    p_extract.add_argument("--fastq-dir", required=True, help="Directory containing FASTQ(.gz) files")
    p_extract.add_argument("--outdir", required=True)
    p_extract.add_argument("--mode", choices=["auto", "se", "pe"], default="auto",
                            help="Force single-end or paired-end; default auto-detects per sample")
    p_extract.add_argument("--config", **common_cfg)
    p_extract.set_defaults(func=cmd_extract)

    p_filter = sub.add_parser("filter", help="Filter parsed barcodes by expected internal index + motif")
    p_filter.add_argument("--parsed-dir", required=True, help="Directory of {sample}.parsed.tsv from `extract`")
    p_filter.add_argument("--index-map", required=True, help="CSV with columns: sample,expected_index")
    p_filter.add_argument("--outdir", required=True)
    p_filter.add_argument("--config", **common_cfg)
    p_filter.set_defaults(func=cmd_filter)

    p_cluster = sub.add_parser("cluster", help="Collapse UMIs and cluster barcode variants")
    p_cluster.add_argument("--input-dir", required=True,
                            help="Directory of read tables to cluster: *.kept.tsv (kept/ from "
                                 "`filter`) if present, else *.parsed.tsv (extract outdir), else "
                                 "any *.tsv with a Barcode column")
    p_cluster.add_argument("--outdir", required=True)
    p_cluster.add_argument("--config", **common_cfg)
    p_cluster.set_defaults(func=cmd_cluster)

    p_map = sub.add_parser("map", help="Map barcode occurrences across sample count tables")
    p_map.add_argument("--counts-dir", required=True, help="Directory of {sample}.corrected_barcodes.csv from `cluster`")
    p_map.add_argument("--outdir", required=True)
    p_map.add_argument("--min-count", type=int, default=2,
                        help="Minimum per-sample count for a barcode to be included (default 2)")
    p_map.add_argument("--min-rel-abundance", type=float, default=0.0,
                        help="Per sample, drop barcodes whose within-sample frequency is below "
                             "this fraction of the sample's mean/median barcode frequency "
                             "(e.g. 0.05 = drop barcodes below 5%% of the median). This is a "
                             "value threshold and may drop any fraction of barcodes. "
                             "Default 0 = disabled.")
    p_map.add_argument("--relative-to", choices=["mean", "median"], default="median",
                        help="Reference statistic for --min-rel-abundance (default median).")
    p_map.add_argument("--plot", action="store_true",
                        help="Write a per-sample histogram of log10(within-sample frequency) "
                             "with the relative-abundance cutoff marked, to <outdir>/plots/.")
    p_map.set_defaults(func=cmd_map)

    p_plate = sub.add_parser(
        "plate-map",
        help="Deconvolve row/column/plate pools (from `map`) into 96-well plate maps")
    p_plate.add_argument("--freq-csv", required=True,
                         help="barcode_x_sample_freq.csv from `map`")
    p_plate.add_argument("--outdir", required=True,
                         help="Output directory (one subdirectory per pool-set prefix)")
    p_plate.add_argument("--placement", choices=PLACEMENTS, default="best",
                         help="best (default): no presence cutoff; each barcode goes to its "
                              "highest-WE plate, row and column pool, with confidence columns. "
                              "threshold: original rules, a barcode is present in every pool "
                              "with WE >= --min-well-equiv.")
    p_plate.add_argument("--min-well-equiv", type=_well_equiv_arg, default="auto",
                         help="Reference cutoff in well-equivalents (freq x wells in the pool; "
                              "a barcode from one well ~ 1). 'auto' (default) picks the density "
                              "trough between noise and real barcodes within 0.03-0.3. "
                              "threshold placement: presence cutoff; best placement: boundary "
                              "of the high-confidence tier.")
    p_plate.add_argument("--noise-well-equiv", type=_nonneg_float, default=DEFAULT_NOISE_WE,
                         help="best placement: barcodes whose weakest chosen pool is below this "
                              "WE are tier 'noise' and kept out of the maps (default "
                              "%(default)s; 0 maps everything)")
    p_plate.add_argument("--pool-regex", default=DEFAULT_POOL_REGEX,
                         help="Regex parsing sample names into named groups prefix, kind (R/C/P) "
                              "and num (default: %(default)s)")
    p_plate.add_argument("--n-plates", type=int, default=None,
                         help="Plates pooled (default: highest plate-pool number found)")
    p_plate.add_argument("--no-plot", action="store_true", help="Skip PNG plots")
    p_plate.set_defaults(func=cmd_plate_map)

    p_run = sub.add_parser("run", help="Run the full pipeline: extract -> [filter] -> cluster -> [map]")
    p_run.add_argument("--samples", required=True)
    p_run.add_argument("--fastq-dir", required=True)
    p_run.add_argument("--outdir", required=True)
    p_run.add_argument("--mode", choices=["auto", "se", "pe"], default="auto")
    p_run.add_argument("--index-map", default=None, help="If given, run the filter step; else skip it")
    p_run.add_argument("--do-map", action="store_true", help="Also run the cross-sample mapping step")
    p_run.add_argument("--map-min-count", type=int, default=2)
    p_run.add_argument("--map-min-rel-abundance", type=float, default=0.0,
                        help="Per sample, drop barcodes whose within-sample frequency is below "
                             "this fraction of the sample's mean/median barcode frequency "
                             "(e.g. 0.05). Value threshold; may drop any fraction of barcodes. "
                             "Default 0 = disabled.")
    p_run.add_argument("--map-relative-to", choices=["mean", "median"], default="median",
                        help="Reference statistic for --map-min-rel-abundance (default median).")
    p_run.add_argument("--map-plot", action="store_true",
                        help="Write per-sample count-distribution plots with the cutoff marked.")
    p_run.add_argument("--make-plate-maps", action="store_true",
                        help="After --do-map, deconvolve row/column/plate pools into 96-well "
                             "plate maps in <outdir>/5_plate_maps (see `plate-map`)")
    p_run.add_argument("--plate-placement", choices=PLACEMENTS, default="best",
                        help="Placement mode for --make-plate-maps (default best = no cutoff)")
    p_run.add_argument("--plate-min-well-equiv", type=_well_equiv_arg, default="auto",
                        help="Reference cutoff for --make-plate-maps (default auto)")
    p_run.add_argument("--plate-noise-well-equiv", type=_nonneg_float, default=DEFAULT_NOISE_WE,
                        help="Noise-tier boundary for --make-plate-maps (default %(default)s)")
    p_run.add_argument("--plate-pool-regex", default=DEFAULT_POOL_REGEX,
                        help="Sample-name regex for --make-plate-maps")
    p_run.add_argument("--plate-n-plates", type=int, default=None,
                        help="Plates pooled, for --make-plate-maps (default: inferred)")
    p_run.add_argument("--config", **common_cfg)
    p_run.set_defaults(func=cmd_run)

    return p


def main(argv=None):
    parser = build_parser()
    args = parser.parse_args(argv)
    args.func(args)


if __name__ == "__main__":
    main()
