"""Publish completed historical diphoton production to a fresh shared Timur directory."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import os
import subprocess
from tempfile import mkdtemp

RARE=("w_gamma","z_gamma","w_gammagamma","z_gammagamma","tt_gammagamma")


def digest(path):
    with path.open('rb') as f:
        h=hashlib.sha256()
        for block in iter(lambda:f.read(4<<20),b''):
            h.update(block)
    return h.hexdigest()


def publish(campaign,parents,target):
    if target.exists():
        raise FileExistsError(target)
    files={}
    def add(path, dest, expected=None):
        path=path.resolve(strict=True)
        dest=Path(dest)
        if not path.is_file() or dest in files or dest.is_absolute() or '..' in dest.parts:
            raise ValueError(f"Unexpected archive entry {dest}")
        files[dest]=(path,expected)

    # Each final single-photon sample replaces its smaller pilot.
    for proc in RARE:
        run='rare-single' if proc in RARE[:2] else 'rare'
        hard=campaign/run/proc
        record=json.loads((hard/'hard.json').read_text())
        for name in ('hard.json','events.lhe.gz','param_card.dat','run_card.dat','proc_card_mg5.dat','proc.mg5','banner.txt'):
            expected={'events.lhe.gz':'lhe_sha256','run_card.dat':'run_card_sha256','proc_card_mg5.dat':'proc_card_sha256'}.get(name)
            add(hard/name,Path(run)/proc/name,record[expected] if expected else None)
        for start in range(0,record['generated_events'],1000):
            shard=Path(run+'-response')/proc/f'{start:06d}'
            rec=json.loads((campaign/shard/'receipt.json').read_text())
            if rec['source_first_event']!=start or rec['source_lhe_sha256']!=record['lhe_sha256']:
                raise ValueError(f"Mismatched rare-photon source {shard}")
            for name,key in [('receipt.json',None),('packet.csv','packet_sha256'),('tagged.in','card_sha256')]:
                add(campaign/shard/name,shard/name,rec[key] if key else None)
            if start==0:
                add(campaign/shard/'events/tagged.root',shard/'events/tagged.root',rec['root_sha256'])

    iso=campaign/'isolation-balanced'
    meta=json.loads((iso/'inputs.json').read_text())
    add(iso/'inputs.json','isolation/inputs.json')
    for row in meta:
        name=row['parent']
        base=Path('isolation-parents')/name
        for fname in ['events.lhe.gz','campaign.json','run_card.dat','proc_card_mg5.dat','param_card.dat',
                      'shard_00000/'+row['sample']+'.in']:
            expected=row['source_sha256'] if fname=='events.lhe.gz' else None
            add(parents/name/fname,base/fname,expected)
        for start in range(0,row['n'],1000):
            shard=f'{name}-{start:05d}'
            for fname in ('receipt.json','tagged.in','events/tagged.root'):
                add(iso/shard/fname,Path('isolation')/shard/fname)

    for sample in ('gg125','modes125'):
        source=campaign/'signal'/sample
        add(source/'inputs.json',Path('signal')/sample/'inputs.json')
        for receipt in sorted(source.glob('*/receipt.json')):
            folder=receipt.parent
            for fname in ('receipt.json','tagged.in','hard.lhe.gz','events/tagged.root'):
                add(folder/fname,Path('signal')/sample/folder.name/fname)
    for m in (120,130,140):
        directory=campaign/'atlas14-four/ggH4l/Events'/f'm{m}'
        for f in [directory/'unweighted_events.lhe.gz',directory/f'm{m}_tag_1_banner.txt']:
            add(f,Path('atlas14-four')/directory.name/f.name)
    add(campaign/'rare-packets-final.tgz','rare-packets.tgz')

    target.parent.mkdir(parents=True,exist_ok=True)
    stage=Path(mkdtemp(prefix='.diphoton-',dir=target.parent))
    def copy(item):
        rel,(src,expected)=item
        dest=stage/rel
        dest.parent.mkdir(parents=True,exist_ok=True)
        # Copy-on-write keeps an independent snapshot where the filesystem supports it.
        subprocess.run(['cp','--reflink=auto','--',str(src),str(dest)],check=True)
        dest.chmod(0o644)
        sha=digest(dest)
        if expected and sha!=expected:
            raise ValueError(f"Checksum mismatch in {rel}")
        return str(rel),dest.stat().st_size,sha
    with ThreadPoolExecutor(4) as pool:
        rows=sorted(pool.map(copy,files.items()))
    (stage/'SHA256SUMS').write_text(''.join(f'{s}  {p}\n' for p,_,s in rows))
    summary=dict(files=len(rows),bytes=sum(n for _,n,_ in rows),sha256_manifest=digest(stage/'SHA256SUMS'),
                 rare_events=230000,rare_shower_shards=230,rare_example_root_shards=5,isolation_events=sum(r['n'] for r in meta),
                 parent_inputs=[r['parent'] for r in meta],scanned_signal_mass_gev=125,
                 additional_signal_sources='/home/shared/HiggsSSC/student-results/ssc40-tag-diphoton-20261125',
                 stable_higgs_source='/home/shared/HiggsSSC/fourlepton/ssc40-20261118/nominal/events')
    (stage/'release.json').write_text(json.dumps(summary,indent=2)+'\n')
    for directory in [stage,*[p for p in stage.rglob('*') if p.is_dir()]]:
        directory.chmod(0o755)
    stage.rename(target)
    print(json.dumps(summary),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('campaign','continuum_parents','destination'):
        p.add_argument(name,type=Path)
    a=p.parse_args()
    os.umask(0o022)
    publish(a.campaign,a.continuum_parents,a.destination)
