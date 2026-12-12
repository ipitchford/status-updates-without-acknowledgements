#!/usr/bin/env python3
"""Run the verification suite and refresh the captured results in data/."""
import subprocess
import sys
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

root=Path(__file__).resolve().parent
data=root/'data'
data.mkdir(exist_ok=True)

def verify(name):
    r=subprocess.run([sys.executable,'-B','code/'+name+'.py'],cwd=root,
                     text=True,capture_output=True)
    if r.returncode:
        print(r.stdout,r.stderr,file=sys.stderr)
        r.check_returncode()
    (data/(name+'.txt')).write_text(r.stdout, encoding="utf-8")
    return name+' passed. '+r.stdout.strip().splitlines()[-1][:110]

def main():
    if sys.version_info < (3,11): raise RuntimeError("Python 3.11 or later required.")
    shipped={f.name:f.read_bytes() for f in data.iterdir() if f.suffix in ('.txt','.csv')}
    with ThreadPoolExecutor(max_workers=3) as pool:
        for status in pool.map(verify, ('sampling','phase','rounding','gain','check','benchmarks','limits','grid')):
            print(status,flush=True)
    records=[]
    modes='325,.22 350,.07 375,.016 400,.004 425,.001'
    for args,expect in [(modes,'Repeat durations: 350'),
             ('400,.004 425,.001 --z 1.358 --unit 25','optimal by binary slope test'),
             (modes+' --z 1.358 --unit 25 --step 1/4','certified grid bounds'),
             ('350,.07 375,.016 --z 2 --unit 25','No mode is stable'),
             ('400,.004 425,.001 --z 1.358 --unit 25 --max-period 1','upper only'),
             ('2,.5 3,.15 4,.05','Repeat durations: 2 2 2 3'),
             ('2,.5 3,.15 3,.15','Ignoring duplicate entry at position 3.')]:
        r=subprocess.check_output([sys.executable,'-B','code/decide.py',*args.split()],text=True,cwd=root)
        if expect not in r: raise ArithmeticError(r)
        records.append('python3 code/decide.py '+args+'\n'+r)
    (data/'decide.txt').write_text('\n'.join(records),encoding='utf-8')
    print('Seven calculator tests passed. See data/ for exact brackets and transcripts.')
    changed=[n for n,b in sorted(shipped.items()) if (data/n).read_bytes()!=b]
    if changed: print('Regenerated files differing from the shipped copies (inspect; last-digit\n'
                      'differences in displayed logarithms can be platform dependent):',*changed)
    else: print('All regenerated data files are byte-identical to the shipped copies.')
if __name__=='__main__': main()
