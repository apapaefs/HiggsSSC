"""Integrate direct and fragmented photon pairs in the same 40 TeV fiducial volume."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import re
import subprocess


def calculate(root, count, name, energy, low, high, isolation, ptmax, detector):
    wd = root/"diphox_1.2/working"
    # Use the original program to translate named settings to Fortran input records.
    driver = (wd/"start.pl").read_text(encoding="latin1")
    keys = re.search(r"@list_var_clef = qw/(.*?)/;",driver,re.S)[1].split()
    values = [s.strip() for s in (wd/"parameter.indat").read_text().splitlines() if not s.startswith("#")]
    if len(values) != len(keys):
        raise ValueError("Input card schema changed")
    card = dict(zip(keys,values))
    calls=f"{count},{count},{10*count}"
    radius=.4 if detector=="ATLAS" else .45
    card.update(path_bs=name,nom_histo=name,integ_function="TRUE",integ_abs_function="FALSE",
        generation="FALSE",sqrt_s=str(energy),ptmax=str(ptmax),ptmin="20.",mmin=str(low),
        mmax=str(high),flag_iso="1",r_isol=str(radius),etmax=str(isolation),nb_itera_grid="6",nb_itera_integ="6",
        nb_call_two_to_three=calls,nb_call_q_two_to_two=calls,nb_call_two_to_two=calls,
        accuracy="0.01", box_nobox="2")
    output=wd/("result"+name)
    if output.exists():
        raise FileExistsError("Choose a fresh run name")
    infile=wd/(name+".indat")
    infile.write_text("\n".join(card[k] for k in keys)+"\n")
    # Keep the original Fortran input writer, omitting its build/PAW actions.
    perl = driver.replace('system("gmake $target$name_bs");','')
    prefix = wd/(name+"-inputs.pl")
    prefix.write_text(perl,encoding="latin1")
    subprocess.run(["perl",str(prefix),"--parameter",str(infile)],cwd=wd,check=True,
                   stdout=subprocess.DEVNULL)
    def integrate(mode):
        cfg=wd/("param_"+mode+name+".dat")
        out=output/(mode+".stdout")
        with cfg.open() as f, out.open("w") as log:
            subprocess.run([wd/"twophot_blic1.exe"],cwd=wd,stdin=f,stdout=log,stderr=subprocess.STDOUT,check=True,env={**os.environ,"DIPHOX_DETECTOR":detector})
        raw=(output/(mode+name)/"sigmaint.res").read_text()
        matches=re.findall(r"(born|h\.o\.)\s+([-+.\dEeDd]+)\s+sdf(?:ho|b)\s*([-+.\dEeDd]+)",raw)
        if len(matches)!=2:
            raise RuntimeError(f"Cannot identify physical result in {mode} output, inspect {out}")
        return {label:dict(pb=float(v.replace("D","E")),integration_error_pb=float(e.replace("D","E")))
                for label,v,e in matches}
    modes=["dir","onef","twof"]
    with ThreadPoolExecutor(3) as pool:
        results=dict(zip(modes,pool.map(integrate,modes)))
    return dict(cuts=dict(beam_energy_sum_gev=energy,window_gev=[low,high],cone_radius=radius,detector=detector,
        hadronic_et_max_gev=isolation,photon_pt_thresholds_gev=([40,25] if detector=="ATLAS" else [20,20]),photon_pt_max_gev=ptmax,abscosth_max=(None if detector=="ATLAS" else .7)),
        pdf="CTEQ6M",ff="BFG set II",scale="m_gg/2",integration_calls=count,components=results)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("build",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--calls",type=int,default=400000)
    p.add_argument("--name",default="_ssc")
    p.add_argument("--window",nargs=2,type=float,default=[120.,130.])
    p.add_argument("--cone-energy",type=float,default=5.)
    p.add_argument("--pt-max",type=float,default=300.)
    p.add_argument("--detector",choices=["GEM","ATLAS"],default="GEM")
    args=p.parse_args()
    data=calculate(args.build.resolve(),args.calls,args.name,14000. if args.detector=="ATLAS" else 40000.,*args.window,args.cone_energy,args.pt_max,args.detector)
    args.output.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")
