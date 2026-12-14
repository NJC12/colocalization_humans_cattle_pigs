#!/usr/bin/env python3
"""Download and verify the Atlas of Variant Age chromosome summaries."""

from __future__ import annotations

import hashlib
import subprocess
from pathlib import Path


DEST = Path("/Users/noah/data/allelic_ages/albers_mcvean_2020")
SOURCE = "https://human.genome.dating/bulk/atlas.chr{}.csv.gz"
MD5 = {
    1: "573d944fd9c0820cda5e4f3e69f0436f",
    2: "64928ae5acdab7f2112d77d72e4e05e7",
    3: "3b24b89f15f276761963dc0931a5ddc3",
    4: "154db58a8ae87ca32ecbadd606323c8a",
    5: "4655f24184ca50cf9f41e9e0f41758ee",
    6: "940f27c8ffc85bc19ea55c10ec435fdc",
    7: "012eb4f227853774ec462c1519f85342",
    8: "e30a37a056cc175b944473114e1d2819",
    9: "afa2425bfc8f8d059e2a6d51f4f695f1",
    10: "1e9020a64625962d63761a9ef0fbd32a",
    11: "5631f7fc07c8aecb264299fc66d29658",
    12: "38ba8cae9809575fad66534ade7f60d5",
    13: "d0bdcf97613a784b6b7084be7ea1ab08",
    14: "73477526e6661505c5e4cea99640620e",
    15: "69323fde9d17a3ba86fa1fd9c51cd504",
    16: "f6ae0a54cc476ce5a9342f5eed45168d",
    17: "684dbce64241b16fffe97b5c44e1204a",
    18: "9336c9832585688a9702fe2934ebc0e3",
    19: "8a7290197378a66c4befe0b38bb7b088",
    20: "586c2bdc03742a4b1af602b412d0310c",
    21: "ec493b5518a6b68f29c8d658e2280703",
    22: "0b97e098875a54adffcfabe2942358f2",
}


def md5(path: Path) -> str:
    h = hashlib.md5()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(8 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def main() -> None:
    DEST.mkdir(parents=True, exist_ok=True)
    for chrom, expected in MD5.items():
        output = DEST / f"atlas.chr{chrom}.csv.gz"
        if output.exists() and md5(output) == expected:
            print(f"chr{chrom}: already verified", flush=True)
            continue
        print(f"chr{chrom}: downloading", flush=True)
        subprocess.run(
            ["curl", "--fail", "--location", "--retry", "5", "--retry-delay", "3",
             "--continue-at", "-", "--output", str(output), SOURCE.format(chrom)],
            check=True,
        )
        actual = md5(output)
        if actual != expected:
            raise RuntimeError(f"chr{chrom} MD5 mismatch: {actual} != {expected}")
        print(f"chr{chrom}: verified ({output.stat().st_size:,} bytes)", flush=True)


if __name__ == "__main__":
    main()
