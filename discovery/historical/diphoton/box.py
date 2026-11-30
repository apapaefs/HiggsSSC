"""Reproject the two exclusive Born-mass strata of all gluon-box extensions."""
import argparse
from collections import defaultdict
import json
from pathlib import Path
import sys
import tarfile

import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/"mass_scan/gem_range/projection"))
from fake_box import EDGES, project_box


def run(release, destination):
    by_digest=defaultdict(list)
    for row in (release/"source-files.sha256").read_text().splitlines():
        digest,name=row.split("  ",1)
        by_digest[digest].append(release/name)
    groups=defaultdict(list)
    seen=set()
    with tarfile.open(release/"analysis/discovery/data/spectra.tar.gz") as archive:
        for member in archive:
            if not member.isfile() or not member.name.startswith(("packets/prior/","packets/final/")):
                continue
            packet=json.load(archive.extractfile(member))
            if packet["sample"]!="bkg_loop_gg_aa":
                continue
            identifier=packet["independent_id"]
            if identifier in seen:
                raise ValueError("Duplicate box hard sample")
            seen.add(identifier)
            r,c=project_box(packet,by_digest,release/"analysis",True)
            groups[packet["stratum"]].append((packet["generated_events"],r,c,identifier))
    if set(groups)!={"focused_inside","broad_outside"}:
        raise ValueError("Incomplete Born-mass coverage")
    data={"edges":EDGES}
    for label,rows in groups.items():
        n=sum(row[0] for row in rows)
        data[label+"_events"]=n
        data[label+"_ids"]=np.asarray([row[3] for row in rows])
        data[label+"_rate"]=sum(k/n*r for k,r,c,_ in rows)
        data[label+"_cov"]=sum((k/n)**2*c for k,r,c,_ in rows)
    data["rate"]=data["focused_inside_rate"]+data["broad_outside_rate"]
    data["cov"]=data["focused_inside_cov"]+data["broad_outside_cov"]
    np.savez_compressed(destination,**data)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("release",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    run(a.release,a.output)
