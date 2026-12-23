#!/usr/bin/env python3

import argparse
import logging
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd
from Bio import SeqIO

LOG = logging.getLogger(__name__)


def parse_args():
    parser = argparse.ArgumentParser(
        description="TattleTail_lite",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    parser.add_argument("-i", "--id", type=str, required=True, help="Sample/genome identifier")
    parser.add_argument("-q", "--query", type=Path, required=True, help="Input contigs to screen for tailocins")
    parser.add_argument("-m", "--mapping", type=Path, required=True, help="Path to db_accessions.csv")
    parser.add_argument("-d", "--diamond_db", type=Path, required=True, help="Path to diamond .dmnd database")
    parser.add_argument("-g", "--genomad_fna", type=Path, required=True, help="Path to genomad viral fasta")
    parser.add_argument("-o", "--outdir", type=Path, default=Path.cwd(), help="Output directory")
    parser.add_argument("-t", "--threads", type=int, default=8, help="No. threads to use")
    parser.add_argument("-v", "--verbose", action="store_true", help="Enable verbose logging")

    markers = parser.add_argument_group("markers")
    markers.add_argument("--flanks", nargs="+", default=["trpE", "trpG"])
    markers.add_argument("--regulators", nargs="+", default=["prtN", "prtR"])
    markers.add_argument("--toxins", nargs="+", default=["holin", "endolysin"])
    markers.add_argument("--blockers", nargs="+", default=["capsid", "terminase", "integrase"])

    diamond = parser.add_argument_group("Blast Thresholds")
    diamond.add_argument("--evalue", type=float, default=1e-10, help="Maximum e-value")
    diamond.add_argument("--pident", type=float, default=35.0, help="Minimum percent identity")
    diamond.add_argument("--length", type=int, default=50, help="Minimum alignment length")
    diamond.add_argument("--bitscore", type=float, default=50.0, help="Minimum bit score")

    cluster = parser.add_argument_group("Cluster Thresholds")
    cluster.add_argument("--window_bp", type=int, default=15000, help="Max size of tailocin gene cluster")
    return parser.parse_args()

 
def setup_logging(verbose: bool) -> None:
    level = logging.DEBUG if verbose else logging.INFO

    logging.basicConfig(
        level=level,
        format="%(asctime)s - %(levelname)s - %(message)s",
        force=True,
    )
   

def retrieve_database_mappings(accession_csv: Path) -> dict[str, str]:
    if not accession_csv.exists():
        print("ERROR: Database accession's csv does not exist, exiting...")
        sys.exit(1)

    function_dict = {}
    with open(accession_csv) as f:
        file = f.read().strip().split("\n")
        for line in file:
            parts = line.split(",")
            function_dict[parts[0]] = parts[1]
    return function_dict


def run_prodigal(query: Path, outdir: Path) -> tuple[Path, Path]:
    genes = outdir / "my.genes"
    proteins = outdir / "my.proteins.faa"
    cmd = [
        "prodigal", 
        "-i", query, 
        "-o", genes, 
        "-a", proteins
    ]
    try:
        subprocess.run(cmd, check=True, capture_output=True, text=True)
    except subprocess.CalledProcessError as e:
       print(f"prodigal failed: {e}\n{e.returncode}\n{e.stderr}")
       raise
    return proteins


def parse_prodigal_coords(proteins: Path) -> pd.DataFrame:
    rows = []
    for rec in SeqIO.parse(proteins, "fasta"):
        parts = rec.description.split("#")
        left = parts[0].strip()
        start = int(parts[1].strip())
        end = int(parts[2].strip())
        contig = left.split("_")[0].lstrip(">")
        rows.append({
            "qseqid": rec.id,
            "contig": contig,
            "start": min(start, end),
            "end": max(start, end),
        })
    return pd.DataFrame(rows)


def run_diamond(proteins: Path, dmnd_db: Path, outdir: Path, evalue: float) -> Path:
    matches = outdir / "matches.tsv"
    cmd = [
        "diamond",
        "blastp",
        "-d", str(dmnd_db),
        "-q", str(proteins),
        "-o", str(matches),
        "--very-sensitive",
        "--evalue", str(evalue),
        "--outfmt", "6"
    ]
    try:
        subprocess.run(cmd, check=True, capture_output=True, text=True)
    except subprocess.CalledProcessError as e:
        print(f"DIAMOND failed: {e}\n{e.returncode}\n{e.stderr}")
        raise
    return matches


def parse_matches(
    matches: Path, 
    mappings_dict: dict[str, str], 
    evalue_thr: float, 
    pident_thr: float, 
    length_thr: int, 
    bitscore_thr: float
) -> pd.DataFrame:

    if not matches.exists():
        print("ERROR: Blast file does not exist, exiting...")
        sys.exit(1)
    if matches.stat().st_size == 0:
        return pd.DataFrame(columns=["qseqid", "sseqid", "function", "pident", "length", "bitscore", "evalue"])

    headers = [
        "qseqid", 
        "sseqid", 
        "pident", 
        "length", 
        "mismatch", 
        "gapopen", 
        "qstart", 
        "qend", 
        "sstart", 
        "send", 
        "evalue", 
        "bitscore"
    ]
    df = pd.read_csv(matches, sep="\t", header=None, names=headers)

    df = df[df["evalue"] < evalue_thr]
    df = df[df["pident"] > pident_thr]
    df = df[df["length"] > length_thr]
    df = df[df["bitscore"] > bitscore_thr]

    df = df.assign(function=df["sseqid"].map(mappings_dict).fillna("unknown"))

    df = df[df["function"] != "unknown"].reset_index(drop=True)
    df = df[["qseqid", "sseqid", "function", "pident", "length", "bitscore", "evalue"]]

    df = df.drop_duplicates(subset="qseqid")
    return df


def find_clusters(hits_df: pd.DataFrame, window_bp: int) -> pd.DataFrame:
    if hits_df.empty:
        return hits_df.assign(cluster=pd.Series(dtype="int64"))

    df = hits_df.sort_values(["contig", "start"]).reset_index(drop=True)

    prev_end = (
        df.groupby("contig")["end"].cummax()
        .groupby(df["contig"]).shift()
    )
    new_cluster = prev_end.isna() | (df["start"] - prev_end > window_bp)
    df["cluster"] = new_cluster.cumsum() - 1

    span = (
        df.groupby("cluster")["end"].transform("max")
        - df.groupby("cluster")["start"].transform("min")
    )
    df = df[span >= window_bp]
    return df


def evaluate_clusters(
    df: pd.DataFrame, 
    flanks: tuple[str], 
    blockers: tuple[str], 
    regulators: tuple[str], 
    toxins: tuple[str], 
    min_cluster_span: int
) -> pd.DataFrame:

    flanks = {x for x in flanks}
    blockers = {x for x in blockers}
    regs = {x for x in regulators}
    toxins = {x for x in toxins}

    rows = []
    for cluster_id, g in df.groupby("cluster"):
        funcs = set(g["function"])

        flank_check = flanks.issubset(funcs)
        blocker_check = blockers.isdisjoint(funcs)
        reg_check = regs.issubset(funcs)
        toxin_check = toxins.issubset(funcs)

        rows.append({
            "contig": g["contig"].iat[0],
            "start": g["start"].min(),
            "end": g["end"].max(),
            "step1_ok": flank_check, 
            "step1_reason": "n/a" if flank_check else f"Missing {[str(f) for f in flanks]} genes",
            "step2_ok": blocker_check, 
            "step2_reason": "n/a" if blocker_check else f"{[str(b) for b in blockers]} blockers present",
            "step3_ok": reg_check, 
            "step3_reason": "n/a" if reg_check else f"Missing {[str(r) for r in regs]} genes",
            "step4_ok": toxin_check, 
            "step4_reason": "n/a" if toxin_check else f"Missing {[str(t) for t in toxins]} genes",
            "is_candidate": flank_check and blocker_check and reg_check and toxin_check,
        })

    return pd.DataFrame(rows)


def main():
    args = parse_args()
    args.outdir.mkdir(exist_ok=True, parents=True)
    setup_logging(args.verbose)

    LOG.info("Retrieving database mappings...")

    mappings_dict = retrieve_database_mappings(args.mapping)

    LOG.info("Running prodigal...")

    proteins = run_prodigal(args.query, args.outdir)
    coords_df = parse_prodigal_coords(proteins)

    LOG.info(f"Prodigal found {len(coords_df)} ORF's")
    LOG.info(f"Running DIAMOND...")

    matches = run_diamond(proteins, args.diamond_db, args.outdir, args.evalue)
    hits_df = parse_matches(
        matches, 
        mappings_dict,
        args.evalue, 
        args.pident, 
        args.length, 
        args.bitscore
    )

    LOG.info(f"DIAMOND found {len(hits_df)} matches")
    LOG.info("Merging DIAMOND hits and Prodigal coordinates...")

    df = hits_df.merge(coords_df, on="qseqid", how="left")
    df = find_clusters(df, args.window_bp)

    LOG.info(f"Saving clusters to {args.outdir}/{args.id}_clusters.tsv")

    df.to_csv(args.outdir / f"{args.id}_clusters.tsv", sep="\t", index=None)

    LOG.info(f"Saving cluster evaluation to {args.outdir}/{args.id}_cluster_evaluation.tsv")

    df = evaluate_clusters(
        df, 
        args.flanks, 
        args.blockers, 
        args.regulators, 
        args.toxins, 
        args.window_bp
    )
    df.to_csv(args.outdir / f"{args.id}_cluster_evaluation.tsv", sep="\t", index=None)

    LOG.info(f"Removing tailocins from {args.genomad_fna}")

    df = df.loc[df["is_candidate"], ["contig", "start", "end"]]

    regions = defaultdict(list)
    for _, row in df.iterrows():
        regions[row["contig"]].append((int(row["start"]), int(row["end"])))

    LOG.debug(f"Tailocin regions: {regions}")

    with open(args.outdir / f"{args.id}_masked.fna", "w") as out_f:
        for record in SeqIO.parse(args.genomad_fna, "fasta"):
            # >23 -> whole contig
            # >1|provirus_81433_131807 -> prophage
            parts = record.id.split("|")
            contig = parts[0]
            if len(parts) == 2:
                loc = parts[1]
            else:
                loc = False

            if contig in regions:
                if not loc:
                    continue
                _, p_start, p_end = loc.split("_")
                p_start, p_end = int(p_start), int(p_end)
                if any(p_start <= c_end and p_end >= c_start for c_start, c_end in regions[contig]):
                    continue

            SeqIO.write(record, out_f, "fasta")

    LOG.info("Done!")


if __name__ == "__main__":
    main()
