"""Check the signs of all hard sources and MadEvent absolute integrals for the rate probes."""

import argparse
import json
import math
import statistics
from pathlib import Path

from ew_native_release import events


def check(probe):
    plan = json.loads((probe / "plan.json").read_text())
    replicas = {}
    for job in plan:
        folder = (
            probe
            / job["flavour"]
            / "SubProcesses"
            / Path(job["pdir"]).name
            / f"G{job['chart']}-r{job['replica']}"
        )
        record = json.loads((folder / "complete.json").read_text())
        header = (folder / "results.dat").read_text().splitlines()[0].split()
        raw = [float(head[2]) for head, _ in events(folder / "events.lhe.gz")]
        integral = 1000 * record["xsec_pb"]
        scale = integral / math.fsum(raw)
        weights = [w * scale for w in raw]
        positive = math.fsum(w for w in weights if w > 0)
        replicas[str(job["seed"])] = {
            "flavour": job["flavour"],
            "chart": job["chart"],
            "events": len(weights),
            "negative_events": sum(w < 0 for w in weights),
            "positive_source_fb": positive,
            "negative_source_fb": math.fsum(w for w in weights if w < 0),
            "integral_fb": integral,
            "native_absolute_integration_fb": 1000 * float(header[0]),
            "positive_to_signed_source_ratio": positive / math.fsum(weights),
        }
    summary = {}
    for flavour in ("4e", "4mu"):
        rows = [r for r in replicas.values() if r["flavour"] == flavour]
        positive = statistics.mean(r["positive_source_fb"] for r in rows)
        signed = statistics.mean(r["integral_fb"] for r in rows)
        absolute = statistics.mean(r["native_absolute_integration_fb"] for r in rows)
        summary[flavour] = {
            "positive_source_fb": positive,
            "negative_source_fb": statistics.mean(
                r["negative_source_fb"] for r in rows
            ),
            "signed_fb": signed,
            "negative_events": sum(r["negative_events"] for r in rows),
            "positive_to_signed_source_ratio": positive / signed,
            "max_replica_positive_to_signed_source_ratio": max(
                r["positive_to_signed_source_ratio"] for r in rows
            ),
            "native_integral_positive_fb": (absolute + signed) / 2,
            "native_positive_to_signed_ratio": (absolute + signed) / (2 * signed),
        }
    return {
        "description": "Positive and negative hard source weights normalized to each signed MadEvent chart integral before taking an equal mean across its four independent replicas. All dimensional values are fb.",
        "replicas": replicas,
        "summary": summary,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("probe", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(check(args.probe), indent=2) + "\n")
