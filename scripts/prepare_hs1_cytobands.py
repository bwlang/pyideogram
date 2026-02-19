#!/usr/bin/env python3
"""
Fetch hs1 (T2T-CHM13v2.0) cytogenetic band data via the UCSC REST API and
produce cytoBands_hs1.pickle.xz for use by pyideogram.

Usage:
    python scripts/prepare_hs1_cytobands.py
"""

import json
import lzma
import pickle
import urllib.request
from pathlib import Path

UCSC_API_URL = (
    "https://api.genome.ucsc.edu/getData/track"
    "?genome=hs1&track=hub_3671779_cytoBandIdeo&maxItemsOutput=2000"
)

OUTPUT_FILE = (
    Path(__file__).parent.parent
    / "src"
    / "pyideogram"
    / "annotation"
    / "cytoBands_hs1.pickle.xz"
)

VERSION_FILE = OUTPUT_FILE.with_name("cytoBands_hs1_version.txt")


def main():
    print("Fetching cytobands from UCSC API…")
    with urllib.request.urlopen(UCSC_API_URL) as response:
        data = json.loads(response.read())

    items = data["hub_3671779_cytoBandIdeo"]
    print(f"  Got {len(items)} bands across {data['chromCount']} chromosomes.")

    # Build the same dict format as pyideogram.dataloader.load_cytobands()
    # {chrom: ([ends], [names], [types])}
    banddict = {}
    for item in items:
        chrom = item["chrom"]
        end = item["chromEnd"]
        name = item["name"]
        btype = item["gieStain"]
        if chrom not in banddict:
            banddict[chrom] = ([], [], [])
        banddict[chrom][0].append(end)
        banddict[chrom][1].append(name)
        banddict[chrom][2].append(btype)

    chroms = sorted(banddict.keys())
    print(f"  Chromosomes: {', '.join(chroms)}")

    OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)

    version_lines = [f"UCSC_API_URL: {UCSC_API_URL}"]
    for key in ("downloadTime", "downloadTimeStamp", "genome", "trackType", "hubUrl", "bigDataUrl"):
        if key in data:
            version_lines.append(f"{key}: {data[key]}")
    VERSION_FILE.write_text("\n".join(version_lines) + "\n")
    print(f"Wrote version info to: {VERSION_FILE.name}")
    for line in version_lines:
        print(f"  {line}")

    print(f"Writing to: {OUTPUT_FILE}")
    with lzma.open(OUTPUT_FILE, "wb") as f:
        pickle.dump(banddict, f)

    print("Done.")


if __name__ == "__main__":
    main()
