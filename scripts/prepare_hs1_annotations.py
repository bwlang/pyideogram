#!/usr/bin/env python3
"""
Download and process NCBI RefSeq gene annotations for hs1 (T2T-CHM13v2.0,
GCF_009914755.1), producing per-chromosome MANEhs1_chr*.pickle.xz files
for use by pyideogram.

The script:
  1. Downloads the NCBI assembly report to map RefSeq contig names
     (e.g. NC_060925.1) to UCSC-style chromosome names (chr1, …, chrX, chrY).
  2. Downloads the NCBI RefSeq GFF3.
  3. Filters for MANE Select transcripts where available; falls back to all
     RefSeq NM_ transcripts for contigs without MANE Select records.
  4. Builds Gene / Transcript / Exon objects (same as pyideogram's built-in
     hg38 data) and writes one pickle.xz file per chromosome.

Usage:
    python scripts/prepare_hs1_annotations.py
"""

import gzip
import io
import lzma
import pickle
import sys
import urllib.request
from collections import defaultdict
from pathlib import Path
from typing import TypedDict

# ---------------------------------------------------------------------------
# Paths & URLs
# ---------------------------------------------------------------------------

BASE_NCBI = (
    "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/009/914/755/"
    "GCF_009914755.1_T2T-CHM13v2.0/"
)

GFF_URL = BASE_NCBI + "GCF_009914755.1_T2T-CHM13v2.0_genomic.gff.gz"
REPORT_URL = BASE_NCBI + "GCF_009914755.1_T2T-CHM13v2.0_assembly_report.txt"

OUTPUT_DIR = Path(__file__).parent.parent / "src" / "pyideogram" / "annotation"

# The 24 standard chromosomes we want to produce files for
STANDARD_CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]


# ---------------------------------------------------------------------------
# Data classes (mirrors pyideogram.dataloader)
# ---------------------------------------------------------------------------

sys.path.insert(0, str(Path(__file__).parent.parent / "src"))
from pyideogram.dataloader import Exon, Gene, GeneTree, Transcript  # noqa: E402

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _fetch(url: str) -> bytes:
    print(f"  Downloading: {url}")
    with urllib.request.urlopen(url) as r:
        return r.read()


def load_assembly_report(raw: bytes) -> dict:
    """
    Parse the NCBI assembly report and return a mapping from RefSeq accession
    (e.g. NC_060925.1) to UCSC-style chromosome name (e.g. chr1).

    The assembly report is tab-separated with a header line starting with '#'.
    Relevant columns:
        0  Sequence-Name
        1  Sequence-Role   (we want "assembled-molecule")
        2  Assigned-Molecule
        5  Relationship
        6  RefSeq-Accn     (NC_xxxxxx.x)
        9  UCSC-style-name (chrN)
    """
    mapping = {}
    header = None
    for line in raw.decode("utf-8").splitlines():
        if line.startswith("# Sequence-Name"):
            # Strip leading "# " to get the actual header
            header = line.lstrip("# ").split("\t")
            continue
        if line.startswith("#"):
            continue
        if header is None:
            continue
        parts = line.split("\t")
        if len(parts) < len(header):
            continue
        row = dict(zip(header, parts))
        ucsc = row.get("UCSC-style-name", "na").strip()
        refseq = row.get("RefSeq-Accn", "na").strip()
        if ucsc.startswith("chr") and refseq.startswith("NC_"):
            mapping[refseq] = ucsc
    return mapping


def parse_gff3_attributes(attr_str: str) -> dict:
    result = {}
    for item in attr_str.split(";"):
        item = item.strip()
        if "=" in item:
            k, _, v = item.partition("=")
            result[k.strip()] = v.strip()
    return result


# ---------------------------------------------------------------------------
# Types
# ---------------------------------------------------------------------------


class GeneRecord(TypedDict):
    name: str
    start: int
    end: int
    strand: str
    transcripts: dict  # unused during parsing; kept for structural parity


class TranscriptRecord(TypedDict):
    name: str
    parent: str
    is_mane: bool
    is_nm: bool
    start: int
    end: int
    strand: str


class ChromData(TypedDict):
    genes: dict[str, GeneRecord]
    transcripts: dict[str, TranscriptRecord]
    exons: defaultdict[str, list[tuple[int, int]]]


# ---------------------------------------------------------------------------
# Main parsing
# ---------------------------------------------------------------------------


def parse_gff(raw_gz: bytes, contig_map: dict):
    """
    Parse a gzipped NCBI RefSeq GFF3 and return gene data structured per
    chromosome.

    Returns a tuple of (chr_data, gff_headers) where gff_headers is a list
    of the #!-prefixed metadata lines from the GFF3 header.
    """
    chr_data: defaultdict[str, ChromData] = defaultdict(
        lambda: ChromData(genes={}, transcripts={}, exons=defaultdict(list))
    )
    gff_headers = []

    print("  Parsing GFF3 (this may take a while)…")
    with gzip.open(io.BytesIO(raw_gz), "rt") as fh:
        for line in fh:
            if line.startswith("#!"):
                gff_headers.append(line.rstrip("\n"))
                continue
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue

            contig = parts[0]
            chrom = contig_map.get(contig)
            if chrom not in STANDARD_CHROMS:
                continue

            feature = parts[2]
            start = int(parts[3])
            end = int(parts[4])
            strand = parts[6]
            attrs = parse_gff3_attributes(parts[8])

            if feature == "gene":
                gene_id = attrs.get("ID", "")
                gene_name = attrs.get("Name", gene_id)
                chr_data[chrom]["genes"][gene_id] = {
                    "name": gene_name,
                    "start": start,
                    "end": end,
                    "strand": strand,
                    "transcripts": {},
                }

            elif feature == "mRNA":
                t_id = attrs.get("ID", "")
                t_name = attrs.get("Name", attrs.get("transcript_id", t_id))
                parent = attrs.get("Parent", "")
                tag = attrs.get("tag", "")
                is_mane = "MANE Select" in tag
                is_nm = t_name.startswith("NM_") or t_id.startswith("rna-NM_")
                chr_data[chrom]["transcripts"][t_id] = {
                    "name": t_name,
                    "parent": parent,
                    "is_mane": is_mane,
                    "is_nm": is_nm,
                    "start": start,
                    "end": end,
                    "strand": strand,
                }

            elif feature == "exon":
                parent = attrs.get("Parent", "")
                chr_data[chrom]["exons"][parent].append((start, end))

    return chr_data, gff_headers


def build_gene_trees(chr_data: dict) -> dict:
    """
    Build a {chrom: GeneTree} from parsed GFF data.

    Selection priority for transcripts:
      1. MANE Select transcripts
      2. Fall back to NM_ transcripts if no MANE Select on the gene
    """
    result = {}
    for chrom, data in chr_data.items():
        genes_raw = data["genes"]
        transcripts_raw = data["transcripts"]
        exons_raw = data["exons"]

        t_by_gene = defaultdict(list)
        for t_id, t in transcripts_raw.items():
            t_by_gene[t["parent"]].append((t_id, t))

        gene_objs = []
        for gene_id, g in genes_raw.items():
            all_t = t_by_gene.get(gene_id, [])
            if not all_t:
                continue

            selected = [(tid, t) for tid, t in all_t if t["is_mane"]]
            if not selected:
                selected = [(tid, t) for tid, t in all_t if t["is_nm"]]
            if not selected:
                continue

            transcript_objs = []
            for t_id, t in selected:
                raw_exons = exons_raw.get(t_id, [(t["start"], t["end"])])
                if t["strand"] == "-":
                    exon_objs = [Exon(e, s) for s, e in raw_exons]
                else:
                    exon_objs = [Exon(s, e) for s, e in raw_exons]
                transcript_objs.append(Transcript(t["name"], exon_objs))

            if not transcript_objs:
                continue

            if g["strand"] == "-":
                gene_obj = Gene(g["name"], g["end"], g["start"], transcript_objs)
            else:
                gene_obj = Gene(g["name"], g["start"], g["end"], transcript_objs)

            gene_objs.append(gene_obj)

        if gene_objs:
            result[chrom] = GeneTree(gene_objs)

    return result


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------


def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    print("Step 1: Fetching assembly report…")
    report_raw = _fetch(REPORT_URL)
    contig_map = load_assembly_report(report_raw)
    print(f"  Mapped {len(contig_map)} RefSeq accessions to chromosome names.")
    if contig_map:
        sample = list(contig_map.items())[:3]
        for nc, ch in sample:
            print(f"    {nc} → {ch}")

    print("Step 2: Fetching GFF3…")
    gff_raw = _fetch(GFF_URL)
    print(f"  {len(gff_raw) / 1e6:.1f} MB (compressed).")

    print("Step 3: Parsing GFF3…")
    chr_data, gff_headers = parse_gff(gff_raw, contig_map)
    print(f"  Parsed data for {len(chr_data)} chromosomes.")
    if gff_headers:
        print("  GFF3 metadata:")
        for h in gff_headers:
            print(f"    {h}")

    print("Step 4: Building GeneTree objects…")
    gene_trees = build_gene_trees(chr_data)
    print(f"  Built trees for {len(gene_trees)} chromosomes.")

    print("Step 5: Writing version info and pickle files…")
    version_path = OUTPUT_DIR / "MANEhs1_version.txt"
    with open(version_path, "w") as f:
        f.write(f"GFF_URL: {GFF_URL}\n")
        f.write(f"REPORT_URL: {REPORT_URL}\n")
        for h in gff_headers:
            f.write(h + "\n")
    print(f"  Wrote {version_path.name}")

    for chrom in STANDARD_CHROMS:
        out_path = OUTPUT_DIR / f"MANEhs1_{chrom}.pickle.xz"
        if chrom not in gene_trees:
            print(f"  WARNING: no data for {chrom}, skipping.")
            continue
        with lzma.open(out_path, "wb") as f:
            pickle.dump(gene_trees[chrom], f)
        print(f"  {out_path.name}  ({len(gene_trees[chrom].genes)} genes)")

    print("Done.")


if __name__ == "__main__":
    main()
