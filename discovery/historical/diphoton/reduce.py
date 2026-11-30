"""Export source-weighted, one-row-per-saved-collision measurements from Herwig showers."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))
from hgammagamma.ho_shower_completion import source_weight_summary


def sha(path):
    with path.open("rb") as f:
        digest = hashlib.sha256()
        for block in iter(lambda: f.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def measure(folder, binary, inclusive):
    receipt = json.loads((folder / "receipt.json").read_text())
    root = folder / "events/tagged.root"
    archive = folder.parent
    mode, flavour, first = folder.name.split("-")
    n = receipt["attempted_events"]
    parent = "signal_" + mode + "_" + flavour
    if receipt["parent"] != parent or n != receipt["events"]:
        raise ValueError(f"Inconsistent source receipts in {folder}")
    with TemporaryDirectory() as temporary:
        directory = Path(temporary)
        rows = []
        for exe, filename in ((binary, "gem.csv"), (inclusive, "modern.csv")):
            target = directory / filename
            subprocess.run([exe, root, target, str(receipt["seed"] + 99901)], check=True)
            rows.append(np.atleast_1d(np.genfromtxt(target, delimiter=",", names=True)))
    gem, modern = rows
    w = gem["weight"]
    np.testing.assert_allclose(w, modern["evweight"], rtol=1.e-10)
    np.testing.assert_allclose(w.sum(), receipt["signed_saved"], atol=1.e-7)
    if len(w) != receipt["saved_events"]:
        raise ValueError(f"Saved event count discrepancy for {folder}")
    inputs = json.loads((archive / "inputs.json").read_text())
    source, = [s for s in inputs["inputs"] if parent == Path(s["relative_path"]).parts[0]]
    shard = dict(name=folder.name, parent=parent, seed=receipt["seed"], first=int(first), n=n,
                 saved=len(w), source_sha256=source["sha256"], parent_count=source["generated"],
                 signed_attempted=receipt["signed_attempted"], root_sha256=sha(root))
    if (folder / "hard.lhe.gz").exists():
        proof = source_weight_summary(folder / "hard.lhe.gz", n)
        np.testing.assert_allclose(proof["sum_weight"], shard["signed_attempted"])
        shard.update(weight_scale=proof["effective_max_weight"], w2=proof["sum_weight_squared"])
    else:
        # The earlier associated-production release used constant absolute weights
        # in every partition of each 5000-event MC@NLO file.
        if mode not in ("wp_h", "wm_h", "tt_h") or not np.all(np.abs(w) == 1):
            raise ValueError(f"Missing raw weight moments in {folder}")
        shard.update(weight_scale=1., w2=n)
    values = np.column_stack([*[gem[k] for k in gem.dtype.names], modern["mass_inclusive"], modern["p_inclusive"]])
    return shard, list(gem.dtype.names) + ["modern_mass", "modern_id"], values


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("response", type=Path)
    p.add_argument("inclusive", type=Path, help="Binary compiled from the existing signal/measure.cc")
    p.add_argument("output", type=Path)
    p.add_argument("archives", nargs="+", type=Path)
    p.add_argument("--workers", type=int, default=12)
    args = p.parse_args()
    folders = sorted(f.parent for path in args.archives for f in path.glob("*/receipt.json"))
    if not folders:
        p.error("No completed finite-source showers found")
    with ThreadPoolExecutor(args.workers) as pool:
        parts = list(pool.map(lambda f: measure(f, args.response.resolve(), args.inclusive.resolve()), folders))
    meta = [x[0] for x in parts]
    if len(set(s["name"] for s in meta)) != len(meta):
        raise ValueError("Duplicate source shards")
    for parent in sorted({s["parent"] for s in meta}):
        slices = sorted((s for s in meta if s["parent"] == parent), key=lambda s: s["first"])
        first = 0
        for s in slices:
            if s["first"] != first or s["source_sha256"] != slices[0]["source_sha256"]:
                raise ValueError(f"Overlapping or incomplete source at {s['name']}")
            first += s["n"]
        if first != slices[0]["parent_count"]:
            raise ValueError(f"Missing finite-source showers for {parent}")
    np.savez_compressed(args.output, columns=np.array(parts[0][1]), metadata=json.dumps(meta), values=np.vstack([p[2] for p in parts]))


if __name__ == "__main__":
    main()
