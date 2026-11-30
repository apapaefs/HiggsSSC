"""Publish a checksummed four-lepton event release on the shared student filesystem."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile

SIGNAL_MASSES = (110, 120, 125, 130, 140, 150, 160)
VBF_MASSES = (120, 130, 140, 160)
NAMES = (
    "ttz",
    "wwz",
    "wzz",
    "zzz",
    "zzz_invisible",
    "zlightcharm_jj",
    "zgamma",
    "wzj",
    "ew4ljj_mixed",
    "ew4ljj_4e",
    "ew4ljj_4mu",
)


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        while data := f.read(4 * 1024 * 1024):
            h.update(data)
    return h.hexdigest()


def publish(paths, dest, version):
    dest.mkdir(mode=0o755, parents=True, exist_ok=True)
    sums = []
    for name, src in sorted(paths.items()):
        out = dest / name
        out.parent.mkdir(mode=0o755, parents=True, exist_ok=True)
        original = digest(src)
        if not out.exists():
            with tempfile.NamedTemporaryFile(dir=out.parent, delete=False) as f:
                tmp = Path(f.name)
            try:
                subprocess.run(
                    ["cp", "--reflink=auto", "--", str(src), str(tmp)], check=True
                )
                tmp.chmod(0o644)
                if digest(tmp) != original:
                    raise ValueError(f"Copy failure {out}")
                os.link(tmp, out)
            finally:
                tmp.unlink(missing_ok=True)
        if (
            not out.is_file()
            or out.stat().st_size != src.stat().st_size
            or digest(out) != original
        ):
            raise ValueError(f"Refusing to replace differing release member {out}")
        if not out.stat().st_mode & 4:
            raise ValueError(f"Missing student read permission for {out}")
        sums.append(original + "  " + str(name))
    index = dest / ("SHA256SUMS-" + version)
    value = "\n".join(sums) + "\n"
    if index.exists() and index.read_text() != value:
        raise ValueError("Choose a new snapshot label")
    if not index.exists():
        index.write_text(value)
        index.chmod(0o644)
    print(
        f"{len(sums)} files, {sum(p.stat().st_size for p in paths.values())} bytes; {index}",
        flush=True,
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("bench", "rare", "shared_originals", "packets", "destination"):
        p.add_argument(k, type=Path)
    p.add_argument("--version", required=True)
    a = p.parse_args()
    if any(
        c not in "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789-_"
        for c in a.version
    ):
        raise ValueError("Invalid release label")
    paths = {}

    def put(name, src):
        if name in paths or not src.is_file():
            raise ValueError(f"Invalid release entry {name} {src}")
        paths[name] = src

    for prod, masses, src, model in [
        ("ggf", SIGNAL_MASSES, a.bench / "samples", "ggH4l"),
        ("vbf", VBF_MASSES, a.bench / "vbf", "vbfH"),
    ]:
        for m in masses:
            base = f"hard/{prod}/m{m}"
            evt = src / model / "Events" / f"m{m}"
            put(base + "/unweighted_events.lhe.gz", evt / "unweighted_events.lhe.gz")
            put(base + "/banner.txt", next(evt.glob("*banner.txt")))
            put(base + "/generation.mg5", src / f"m{m}.mg5")
            if prod == "ggf":
                shower = a.bench / f"shower{m}"
                for filename in (
                    "events/signal.root",
                    "signal.in",
                    "signal.out",
                    "shower.log",
                    "gem.csv",
                ):
                    put(f"showers/{prod}/m{m}/" + filename, shower / filename)
    for name in NAMES:
        job = a.rare / "samples" / name
        if not (job / "projection.json").is_file():
            continue
        directory = f"backgrounds/{name}/"
        for filename in (
            "run.mg5",
            "generation.json",
            "projection.json",
            "gem.csv",
            "regions.csv",
            "shower-complete.json",
            "shower/signal.in",
            "shower/signal.out",
            "shower/shower.log",
            "shower/events/signal.root",
        ):
            put(directory + filename, job / filename)
        lhe = job / "process/Events/pilot/unweighted_events.lhe.gz"
        if json.loads((job / "generation.json").read_text())["source_sha256"] != digest(
            lhe
        ):
            raise ValueError(f"Failed generator fingerprint for {name}")
        put(directory + "unweighted_events.lhe.gz", lhe)
        put(directory + "banner.txt", next(lhe.parent.glob("*banner.txt")))
    put(
        "originals/manifest_ssc.json",
        a.shared_originals / "ssc40-20261112/manifest_ssc.json",
    )
    src = a.shared_originals / "ssc40-20261118/controls"
    for name in ("bkg_ttbar", "bkg_zbb_ee", "bkg_zbb_mumu"):
        manifests = sorted((src / name).glob("*/provenance/*-manifest_ssc.json"))
        if len(manifests) != 100:
            raise ValueError(f"Incomplete archived shard inventory for {name}")
        for f in manifests:
            put(f"originals/controls/{name}/{f.parents[1].name}/manifest_ssc.json", f)
    for f in a.packets.rglob("*"):
        if f.is_file():
            put("products/" + str(f.relative_to(a.packets)), f)
    publish(paths, a.destination, a.version)


if __name__ == "__main__":
    main()
