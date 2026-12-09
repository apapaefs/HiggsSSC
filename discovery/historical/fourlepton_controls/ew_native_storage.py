"""Build an isolated MadEvent writer with a configurable final rejection threshold.

MadEvent preserves the signed weight of points above this threshold. This changes
which generated points are written, without changing the integrated matrix element.
"""

import argparse
import json
import os
import re
import shlex
import shutil
import subprocess
from pathlib import Path

from ew_native_campaign import setup


def build_native_writer(process, destination, tail):
    src, build = setup(process, destination)
    marker = build / "storage.json"
    if marker.exists():
        settings = json.loads(marker.read_text())
        if settings["tail"] != tail or Path(settings["source"]) != src:
            raise ValueError(f"Conflicting native writer settings in {build}")
        return build / "madevent"
    for name in ("run_config.inc", "unwgt.o", "unwgt.f", "madevent"):
        link = build / name
        if link.is_symlink():
            link.unlink()
    original = (src / "run_config.inc").read_text()
    updated, n = re.subn(
        r"parameter\s*\(\s*trunc_max\s*=\s*0\.01\s*\)",
        f"parameter (trunc_max={tail:.8g})",
        original,
        flags=re.IGNORECASE,
    )
    if n != 1 or not 0.01 <= tail < 1:
        raise ValueError("Unexpected native rejection threshold")
    (build / "run_config.inc").write_text(updated)
    shutil.copyfile(src / "unwgt.f", build / "unwgt.f")
    subprocess.run(["make", "unwgt.o"], cwd=build, check=True)
    commands = subprocess.check_output(["make", "-n", "madevent"], cwd=build, text=True)
    (link,) = [
        shlex.split(line) for line in commands.splitlines() if " -o madevent " in line
    ]
    subprocess.run(link, cwd=build, check=True)
    marker.write_text(
        json.dumps(
            {
                "tail": tail,
                "source": str(src),
                "changed_native_parameter": "trunc_max",
                "compile_target": "unwgt.o",
                "link_command": link,
            },
            indent=2,
        )
        + "\n"
    )
    return build / "madevent"


def activate_writer(pdir, binary):
    target = pdir / "madevent"
    if not target.is_symlink():
        raise ValueError(f"Expected the private campaign symlink at {target}")
    temporary = pdir / "new-writer.symlink"
    temporary.symlink_to(binary.resolve())
    os.replace(temporary, target)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("process", type=Path)
    p.add_argument("build", type=Path)
    p.add_argument("--tail", type=float, default=0.30)
    p.add_argument("--activate", type=Path)
    a = p.parse_args()
    binary = build_native_writer(a.process.resolve(), a.build.resolve(), a.tail)
    if a.activate:
        activate_writer(a.activate.resolve(), binary)
    print(binary)
