"""Generate specified 40 TeV rare-background and reducible-control LHE samples with MG5."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys

# Direct e/mu final states include diagram interference within each MG process.
# Restrict the additional V to leptonic decays for the triboson samples, since
# on-shell V -> jj is part of inclusive electroweak 4l jj.
SAMPLES = {
    "ttz": ["p p > t t~ z QCD=2, (t > b w+, w+ > lp nu), (t~ > b~ w-, w- > lm nubar), z > lp lm"],
    "wwz": ["p p > w+ w- z, w+ > lp nu, w- > lm nubar, z > lp lm"],
    "wzz": ["p p > w+ z z, w+ > lp nu, z > lp lm", "p p > w- z z, w- > lm nubar, z > lp lm"],
    "zzz": ["p p > z z z, z > lp lm"],
    "zzz_invisible": ["p p > z z z, (z > lp lm), (z > lp lm), (z > neutral antineutral)"],
    "ew4ljj_mixed": ["p p > e+ e- mu+ mu- j j / h QCD=0"],
    "ew4ljj_4e": ["p p > e+ e- e+ e- j j / h QCD=0"],
    "ew4ljj_4mu": ["p p > mu+ mu- mu+ mu- j j / h QCD=0"],
    "zlightcharm_jj": ["p p > lp lm j j QCD=2"],
    "wzj": ["p p > w+ z j, w+ > lp nu, z > lp lm", "p p > w- z j, w- > lm nubar, z > lp lm"],
    "zgamma": ["p p > lp lm a"],
}


def generate(mg5, work, name, events, cores):
    # Use a fresh run name/directory per campaign. Never overwrite hard events.
    job = work / name
    job.mkdir(parents=True, exist_ok=False)
    proc = job / "process"
    lines = ["import model sm", "define lp = e+ mu+", "define lm = e- mu-",
             "define nu = ve vm", "define nubar = ve~ vm~", "define neutral = ve vm vt",
             "define antineutral = ve~ vm~ vt~",
             "define p = g u u~ d d~ s s~ c c~", "define j = p"]
    for i, channel in enumerate(SAMPLES[name]):
        lines.append(("add process " if i else "generate ") + channel)
    seed = 915000 + 713 * ([k for k in SAMPLES if k != "zzz_invisible"] + ["zzz_invisible"]).index(name)
    lines.extend([f"output {proc} -nojpeg", f"launch {proc} -n pilot --multicore",
                  str(cores), "done", "set ebeam1 20000", "set ebeam2 20000", "set pdlabel nn23lo1",
                  f"set nevents {events}", f"set iseed {seed}", "set use_syst False",
                  "set cut_decays False", "set ptl 5", "set etal 3.0", "set drll 0.02",
                  "set mmll 4", "set ptj 10", "set etaj 5", "set drjj 0.4", "set drjl 0",
                  "set pta 5", "set etaa 3", "set dral 0.05", "done"])
    card = job / "run.mg5"
    card.write_text("\n".join(lines)+"\n")
    with (job/"generate.log").open("w") as handle:
        subprocess.run([sys.executable, str(mg5), str(card)], cwd=job,
                       stdout=handle, stderr=subprocess.STDOUT, check=True)
    return audit(job, name, events)


def audit(job, name, events):
    seed = 915000 + 713 * ([k for k in SAMPLES if k != "zzz_invisible"] + ["zzz_invisible"]).index(name)
    override=job/"integration-options.json"
    if override.is_file():
        seed=json.loads(override.read_text())["iseed"]
    lhe = job / "process/Events/pilot/unweighted_events.lhe.gz"
    if not lhe.is_file():
        raise RuntimeError(f"MG5 did not produce {lhe}; see {job}/generate.log")
    with gzip.open(lhe, "rt") as handle:
        lines = []
        count = 0
        header = True
        for line in handle:
            if "<event>" in line:
                count += 1
                header = False
            if header:
                lines.append(line)
    if count != events:
        raise ValueError(f"{name}: {count} of {events} hard events")
    init = re.search(r"<init>\s*(.*?)</init>", "".join(lines), re.S)
    if init is None:
        raise ValueError(f"No init information for {name}")
    beam, *rows = [line.split() for line in init[1].strip().splitlines() if line.strip() and not line.lstrip().startswith(("<","#"))]
    if tuple(map(float, beam[2:4])) != (20000.,20000.) or int(beam[-1]) != len(rows):
        raise ValueError(f"Wrong beam energy or subprocess count in {name}")
    result = dict(name=name,seed=seed,generated=count,source_sha256=hashlib.sha256(lhe.read_bytes()).hexdigest(),
                  init_process_rows=rows,cross_section_pb=sum(float(r[0]) for r in rows))
    (job / "generation.json").write_text(json.dumps(result,indent=2)+"\n")
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mg5",type=Path)
    p.add_argument("work",type=Path)
    p.add_argument("--samples",nargs="+",choices=tuple(SAMPLES),default=list(SAMPLES))
    p.add_argument("--events",type=int,default=2500)
    p.add_argument("--audit-only", action="store_true", help="Verify the LHE of previously finished runs")
    p.add_argument("--workers",type=int,default=3)
    p.add_argument("--cores-per-job",type=int,default=2)
    a=p.parse_args()
    if len(set(a.samples)) != len(a.samples) or min(a.events,a.workers,a.cores_per_job)<1:
        p.error("Choose distinct samples and positive run parameters")
    with ThreadPoolExecutor(max_workers=a.workers) as ex:
        tasks=[ex.submit(audit, a.work.resolve()/s,s,a.events) if a.audit_only else
               ex.submit(generate,a.mg5.resolve(),a.work.resolve(),s,a.events,a.cores_per_job) for s in a.samples]
        for task in tasks:
            print(json.dumps(task.result()),flush=True)
