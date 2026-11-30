"""Assemble the complete, non-overlapping rare-process packet archive for student replays."""
import argparse
import json
from pathlib import Path
import tarfile

from rare_hard import MODES


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("campaign", type=Path)
    p.add_argument("destination", type=Path)
    args = p.parse_args()
    with tarfile.open(args.destination, "w:gz") as archive:
        for mode in MODES:
            run = "rare-single" if mode in ("w_gamma", "z_gamma") else "rare"
            hard = args.campaign / run / mode / "hard.json"
            total = json.loads(hard.read_text())["generated_events"]
            archive.add(hard, f"{mode}/hard.json")
            for i in range(0, total, 1000):
                shard = Path(mode) / f"{i:06d}"
                for name in ("receipt.json", "packet.csv"):
                    filename = shard / name
                    archive.add(args.campaign / (run + "-response") / filename, str(filename))


if __name__ == "__main__":
    main()
