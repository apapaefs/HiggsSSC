"""Shower completed pilot LHE files, run historical selection, and record all outcomes."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import time
import traceback

from generate import audit, SAMPLES
from project import process


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("work","template","shower_script","gem","controls"):
        parser.add_argument(key,type=Path)
    parser.add_argument("--samples",nargs="+",choices=SAMPLES,default=list(SAMPLES))
    parser.add_argument("--events",type=int,default=2500)
    parser.add_argument("--workers",type=int,default=4)
    parser.add_argument("--wait",action="store_true",help="Wait for pending MG5 jobs to complete")
    args=parser.parse_args()

    def launch(name):
        job=args.work / name
        audit(job,name,args.events)
        process(job.resolve(),args.template.resolve(),args.shower_script.resolve(),args.gem.resolve(),args.controls.resolve())
        return name

    jobs={}
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        pending=set(args.samples)
        while pending or jobs:
            for name in sorted(pending.copy()):
                job=args.work/name
                if (job/"projection.json").is_file():
                    pending.remove(name)
                    continue
                lhe=job/"process/Events/pilot/unweighted_events.lhe.gz"
                log=job/"generate.log"
                if lhe.is_file() and log.is_file() and "INFO: Done" in log.read_text(errors="replace")[-4000:]:
                    jobs[name]=pool.submit(launch,name)
                    pending.remove(name)
                elif not args.wait:
                    pending.remove(name)
            for name,f in list(jobs.items()):
                if f.done():
                    try: print("complete",f.result(),flush=True)
                    except Exception:
                        (args.work/name/"projection-error.log").write_text(traceback.format_exc())
                        print("failed",name,flush=True)
                    del jobs[name]
            if pending or jobs: time.sleep(10)
    missing=[n for n in args.samples if not (args.work/n/"projection.json").is_file()]
    if missing: raise SystemExit("No verified projection for "+", ".join(missing))
