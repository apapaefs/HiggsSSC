"""Extract stable-H cross sections before any H -> four-lepton branching."""
from pathlib import Path
import argparse
import hashlib
import json
import math

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("manifest", type=Path)
args = parser.parse_args()
raw = args.manifest.read_bytes()
manifest = json.loads(raw)
modes = {}
for row in manifest["samples"]:
    if row["category"] != "signal":
        continue
    assert row["sqrt_s_gev"] == 40000 and row["higgs_mass_gev"] == 125
    norm = row["normalization"]
    pb = norm["production_cross_section_pb"]
    assert math.isclose(pb * norm["target_branching_fraction"], norm["target_cross_section_pb"], rel_tol=1e-8)
    group = row["name"].removeprefix("signal_").rsplit("_", 1)[0]
    info = {"cross_section_pb": pb, "hard_order_and_matching": row["perturbative_order"],
            "normalization_rule": row["normalization_rule"], "source_flavours": []}
    mode = modes.setdefault(group, info)
    assert mode["cross_section_pb"] == pb and mode["normalization_rule"] == row["normalization_rule"]
    mode["source_flavours"].append(row["channel"])
for mode in modes.values():
    assert len(set(mode['source_flavours'])) == 3
print(json.dumps({"source_file":str(args.manifest), "source_sha256":hashlib.sha256(raw).hexdigest(),
 "source_field":"samples[].normalization.production_cross_section_pb",
 "energy_TeV":40, "higgs_mass_GeV":125, "modes":modes}, indent=2))
