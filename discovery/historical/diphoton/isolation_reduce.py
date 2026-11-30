"""Collect paired calorimeter and jet-veto candidates from complete MC@NLO parents."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("binary",type=Path)
    p.add_argument("showers",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--workers",type=int,default=10)
    a=p.parse_args()
    parents=json.loads((a.showers/"inputs.json").read_text())
    def measure(source):
        values=[]
        total=0
        denominator=0.
        for f in sorted(a.showers.glob(source["parent"]+"-*/receipt.json")):
            first=int(f.parent.name.split("-")[-1])
            r=json.loads(f.read_text())
            if first!=total or r["parent"]!=source["sample"]:
                raise ValueError("Invalid continuum receipt "+str(f))
            total+=r["attempted_events"]
            denominator+=r["signed_attempted"]
            with TemporaryDirectory() as tmp:
                csv=Path(tmp)/"rows.csv"
                subprocess.run([a.binary.resolve(),source["sample"],f.parent/"events/tagged.root",csv,
                                str(r["seed"]+99901)],check=True)
                rows=np.atleast_1d(np.genfromtxt(csv,delimiter=",",names=True))
                values.append(rows)
        if total!=source["n"] or denominator<=0:
            raise ValueError("Incomplete source "+source["parent"])
        return np.concatenate(values),dict(**source,signed_attempted=denominator)
    with ThreadPoolExecutor(a.workers) as pool:
        parts=list(pool.map(measure,parents))
    np.savez_compressed(a.output,metadata=json.dumps([r for _,r in parts]),
                        **{r["parent"]:v for v,r in parts})

if __name__=="__main__":
    main()
