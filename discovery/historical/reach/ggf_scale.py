"""Audit the shared seven-point scale and 100-replica PDF variations in the iHixs record."""
import argparse
import hashlib
import json
from pathlib import Path
import statistics


def project(path):
    raw=path.read_bytes()
    source=json.loads(raw)["ihixs"]
    runs=[{k:r[k] for k in ("label","mur_gev","muf_gev","pdf_member","cross_section_pb","cross_section_error_pb","output_sha256")}
          for r in source["runs"] if r["label"]=="central" or r["label"].startswith(("scale_","replica_"))]
    central,=[r["cross_section_pb"] for r in runs if r["label"]=="central"]
    scales=[r["cross_section_pb"] for r in runs if r["label"]=="central" or r["label"].startswith("scale_")]
    replicas={r["pdf_member"]:r["cross_section_pb"] for r in runs if r["label"].startswith("replica_")}
    if len(scales)!=7 or sorted(replicas)!=list(range(1,101)):raise ValueError("Incomplete scale points or PDF replicas")
    uncertainty=dict(scale_up_pb=max(scales)-central,scale_down_pb=central-min(scales),
                     pdf_stddev_pb=statistics.stdev(replicas.values()))
    for k,v in uncertainty.items():
        if abs(v-source["uncertainties"][k])>1e-8:raise ValueError(f"Uncertainty summary mismatch for {k}")
    return dict(source_sha256=hashlib.sha256(raw).hexdigest(),record_fingerprint=source["fingerprint"],
                pdf_set=source["pdf_set"],central_pb=central,uncertainty=uncertainty,runs=runs)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("normalization",type=Path)
    p.add_argument("--output",type=Path,default=Path(__file__).with_name("shared-ggf.json"))
    a=p.parse_args();a.output.write_text(json.dumps(project(a.normalization),indent=2)+"\n")
