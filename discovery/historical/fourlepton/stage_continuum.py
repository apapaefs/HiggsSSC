"""Finish the three large quark spectra one at a time with a local copy of the response index."""

import argparse
import json
from pathlib import Path
import shutil
import tempfile

from replay import extract

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in (
        "manifest",
        "reference",
        "executable",
        "local_scratch",
        "candidates",
        "output",
    ):
        p.add_argument(k, type=Path)
    a = p.parse_args()
    original = json.loads(a.manifest.read_text())
    product = json.loads(a.reference.read_text())
    if (
        len(product["samples"]) != 27
        or sum(bool(r.get("prefix")) for r in product["samples"]) != 3
    ):
        raise ValueError(
            "Expected the fully checked 24 samples and three fixed quark prefixes"
        )
    meta = {s["name"]: s for s in original["samples"]}
    a.candidates.mkdir(parents=True, exist_ok=True)
    for j, s in enumerate(product["samples"]):
        name = s["sample"]
        if not s.get("prefix"):
            s.pop("prefix", None)
            continue
        receipt = a.candidates / (name + ".json")
        if receipt.is_file():
            item = json.loads(receipt.read_text())
            if (
                item.get("shower_entries") != s["shower_entries"]
                or item["sample"] != name
            ):
                raise ValueError("Incomplete quark completion receipt")
        else:
            old = meta[name].copy()
            src = Path(old["root_file"])
            with tempfile.TemporaryDirectory(dir=a.local_scratch, prefix="ssc4l-") as t:
                free = shutil.disk_usage(t).free
                vm = Path("/proc/meminfo")
                mem = (
                    int(
                        next(
                            v.split()[1]
                            for v in vm.read_text().splitlines()
                            if v.startswith("MemAvailable:")
                        )
                    )
                    * 1024
                )
                if (
                    free < src.stat().st_size * 1.05
                    or mem - src.stat().st_size < 10 * 2**30
                ):
                    raise OSError("Insufficient working memory for this index")
                dst = Path(t) / "index.root"
                print("Reading index for", name, src.stat().st_size, flush=True)
                with src.open("rb") as inp, dst.open("wb") as out:
                    shutil.copyfileobj(inp, out, 4 * 2**20)
                if dst.stat().st_size != src.stat().st_size:
                    raise ValueError("Incomplete source copy")
                old["root_file"] = str(dst)
                print("Evaluating", name, flush=True)
                item = extract(old, a.executable.resolve(), a.candidates)
            receipt.write_text(
                json.dumps(item, separators=(",", ":"), allow_nan=False) + "\n"
            )
        product["samples"][j] = item
    product.pop("sampling", None)
    product["selection"] = (
        "GEM section 6.2; complete native and source-index replays using the original detector seeds"
    )
    product["cell"] = (
        "140*flavour_index + mass_bin_index, upper-triangular source covariance"
    )
    a.output.write_text(
        json.dumps(product, separators=(",", ":"), allow_nan=False) + "\n"
    )
