"""Replay independent archived MC@NLO parents with stable particles for cone isolation."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import json
from pathlib import Path
import re
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/"mass_scan/gem_range/lepton_tag/signal"))
sys.path.insert(0,str(HERE.parents[2]))
from shower import digest, write_job


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("parents",type=Path)
    p.add_argument("plugin",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--parents-per-process",type=int,default=4)
    p.add_argument("--workers",type=int,default=16)
    p.add_argument("--events-per-parent", type=int, default=20000)
    p.add_argument("--reuse", type=Path, help="Use verified matching completed showers from this pilot")
    a=p.parse_args()
    out=a.output.resolve()
    out.mkdir(parents=True,exist_ok=False)
    manifest=[]
    with ThreadPoolExecutor(a.workers) as pool:
        jobs=[]
        for i,(key,sample) in enumerate((("prompt","bkg_prompt_aa"),("gammaj","bkg_gamma_j"))):
            for j in range(1,a.parents_per_process+1):
                folder=a.parents/f"sb20_{key}_{j:06d}"
                source=folder/"events.lhe.gz"
                info=json.loads((folder/"campaign.json").read_text())
                card=folder/"shard_00000"/(sample+".in")
                with gzip.open(source,"rt") as f:
                    raw=f.read()
                head=raw.index("<event>")
                blocks=re.findall(r"<event>.*?</event>\s*",raw[head:],flags=re.S)
                if len(blocks)!=info["lhe"]["events"] or info["sample"]!=sample:
                    raise ValueError(f"Archive mismatch for {folder}")
                full_size=len(blocks)
                blocks=blocks[:a.events_per_parent]
                manifest.append(dict(parent=folder.name,sample=sample,n=len(blocks),parent_size=full_size,
                                source_sha256=digest(source),card_sha256=digest(card),
                                sigma_pb=info["lhe"]["cross_section_pb"]))
                for first in range(0,len(blocks),1000):
                    name=f"{folder.name}-{first:05d}"
                    seed=7900000+i*100000+j*100+first//1000
                    old=a.reuse/name if a.reuse else None
                    if old and (old/"receipt.json").is_file():
                        r=json.loads((old/"receipt.json").read_text())
                        if (r["seed"],r["parent"],r["attempted_events"])!=(seed,sample,len(blocks[first:first+1000])):
                            raise ValueError(f"Invalid prior shower {name}")
                        (out/name).symlink_to(old.resolve(), target_is_directory=True)
                        continue
                    jobs.append(pool.submit(write_job,a.parents,a.plugin.resolve(),out,
                        f"{folder.name}-{first:05d}",sample,raw[:head],blocks[first:first+1000],
                        seed,card))
        (out/"inputs.json").write_text(json.dumps(manifest,indent=2)+"\n")
        for job in jobs:
            job.result()

if __name__=="__main__":
    main()
