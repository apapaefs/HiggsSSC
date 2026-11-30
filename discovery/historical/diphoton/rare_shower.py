"""Shower all disjoint rare-photon LHE events and compute inclusive GEM-response packets."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess
import sys

from rare_hard import GEN, MODES


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("hard",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("plugin",type=Path)
    p.add_argument("binary",type=Path)
    p.add_argument("--workers",type=int,default=10)
    p.add_argument("--keep-all-roots",action="store_true",help="Write complete particle-level ROOT trees for all response shards")
    p.add_argument("--modes",nargs="+",choices=MODES,default=MODES)
    args=p.parse_args()
    jobs=[]
    for mode in args.modes:
        source=args.hard/mode
        info=json.loads((source/"hard.json").read_text())
        for start in range(0,info["generated_events"],1000):
            jobs.append((mode,source,start,min(1000,info["generated_events"]-start)))
    def run(job):
        mode,source,start,count=job
        target=args.output/mode/f"{start:06d}"
        command=[sys.executable,str(GEN.with_name("ew_shower.py")),"--sample",mode,
                 "--hard",str(source),"--out",str(target),"--plugin",str(args.plugin),
                 "--response",str(args.binary),"--repo",str(GEN.parents[5]),"--events",str(count),
                 "--start",str(start),"--seed",str(6300000+10000*MODES.index(mode)+start//1000)]
        if start==0 or args.keep_all_roots:
            command.append("--keep-root")
        subprocess.run(command,check=True)
    with ThreadPoolExecutor(args.workers) as pool:
        list(pool.map(run,jobs))

if __name__=="__main__":
    main()
