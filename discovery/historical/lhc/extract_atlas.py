"""Digitize the original vector markers in ATLAS-CONF-2012-091, Fig. 3."""
import argparse
import csv
import hashlib
from pathlib import Path
import re
import subprocess
import tempfile
import xml.etree.ElementTree as ET

import numpy as np

SOURCE_HASH = "f96d0ec73468c995a6fbbbcd2819a0b311d5cd3fd5e13a9979fbb82b4f9d8bbd"
COLUMNS = ("energy_tev", "low_gev", "high_gev", "prompt_plus_dy", "photon_jet", "dijet")
# PDF coordinates in points, determined from the major axis ticks.
# x ticks at 100 and 160 GeV. y ticks at 0 and 900 (7 TeV) or 1200 (8 TeV).
# Both y axes increase upwards in the original PDF, downwards in the SVG.
AXES = {7: (110.964844, 286.433594, 208.441406, 87.445312, 900),
        8: (333.203125, 508.671875, 208.441406, 97.730469, 1200)}


def series(svg, x0, x1, y0, y_top, top_value):
    markers = {"total": {}, "photon_jet_plus_dijet": {}, "dijet": {}}
    for path in svg.findall(".//{*}path"):
        color = path.get("fill", "")
        if not color.startswith("rgb"):
            continue
        channels = [float(n) for n in re.findall(r"[\d.]+", color)]
        if len(channels) != 3 or np.ptp(channels) < 45:
            continue
        name = ("dijet", "photon_jet_plus_dijet", "total")[int(np.argmax(channels))]
        points = np.array([float(n) for n in re.findall(r"[-\d.]+", path.get("d", ""))]).reshape(-1, 2)
        x, y = (points.min(axis=0) + points.max(axis=0)) / 2
        pos = 60 * (x - x0) / (x1 - x0)
        i = round(pos - .5)
        if not 0 <= i < 60 or abs(pos - (i + .5)) > .03:
            continue  # Legend and uncertainty-band glyphs away from bin centres.
        value = (y0 - y) * top_value / (y0 - y_top)
        if i in markers[name] and abs(markers[name][i] - value) > .03:
            raise ValueError(f"Conflicting points in {name} at bin {i}")
        markers[name][i] = value

    if any(len(bins) != 60 for bins in markers.values()):
        raise ValueError("Expected one plotted central value per component in each of 60 bins")
    total, jets, dijet = (np.array([bins[i] for i in range(60)]) for bins in markers.values())
    return np.column_stack((total - jets, jets - dijet, dijet))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdf", type=Path)
    parser.add_argument("--output", type=Path, default=Path(__file__).with_name("atlas-fig3.csv"))
    args = parser.parse_args()
    if hashlib.sha256(args.pdf.read_bytes()).hexdigest() != SOURCE_HASH:
        parser.error("Expected the unmodified INSPIRE copy of ATLAS-CONF-2012-091 (see README).")
    with tempfile.TemporaryDirectory() as work:
        svg_path = Path(work) / "figure.svg"
        subprocess.run(["pdftocairo", "-f", "11", "-l", "11", "-svg", args.pdf, svg_path], check=True)
        svg = ET.parse(svg_path)
    rows = []
    for energy, axes in AXES.items():
        counts = series(svg, *axes)
        # The note gives observed totals in Table 1 and the jj fraction in Sec. 5.1.
        observed, jj_pct = {7: (23788, 1.8), 8: (35271, 2.6)}[energy]
        if abs(counts.sum() / observed - 1) > .003 or abs(100*counts[:, 2].sum()/counts.sum()-jj_pct) > .1:
            raise ValueError("Digitized totals or dijet fractions disagree with the published cross-checks")
        for i, row in enumerate(counts):
            rows.append((energy, 100+i, 101+i, *(f"{v:.3f}" for v in row)))
    with args.output.open("w", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(COLUMNS)
        writer.writerows(rows)


if __name__ == "__main__":
    main()
