"""Replay selected cases, keeping new solver results separate from archived CSVs."""
import subprocess,sys,os,argparse,csv
from pathlib import Path
root=Path(__file__).resolve().parent
def cases(batch):
    with (root/'data'/f'{batch:02}.csv').open(encoding='utf-8-sig') as fh:
        return list(dict.fromkeys((row['instance'],row['gamma']) for row in csv.DictReader(fh)))
def build(batch,instance,gamma):
    entry=root/'experiments'/f'batch{batch:02}'/('run_pair_next.py' if batch in (14,15) else 'run_pair.py')
    extra=[]
    if batch in (3,4,5,6,7):
        entry=root/'experiments'/'experiment_engine.py'
        extra=['--experiment',{3:'ablation',4:'bigm',5:'nogood',6:'sp2',7:'sp2audit'}[batch]]
    assert entry.is_file()
    return [sys.executable,'-X','utf8',str(entry),'--instance',instance,'--gamma',gamma,'--worker-id','1',*extra]
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('batch',type=int,choices=[1,2,3,4,5,6,7,8,9,13,14,15,16,17,20,22,24])
    ap.add_argument('--instance')
    ap.add_argument('--gamma')
    ap.add_argument('--all',action='store_true',help='run every case matching the filters')
    ap.add_argument('--list',action='store_true',help='print jobs without solving')
    args=ap.parse_args()
    jobs=[(i,h) for i,h in cases(args.batch) if args.instance in (None,i) and args.gamma in (None,h)]
    if not jobs:ap.error('No archived case matches')
    if not (args.all or args.list) and len(jobs)>1:ap.error('Select one case or specify --all')
    if not args.list:
        if not os.getenv('PSPLIB_ROOT'):ap.error('Set PSPLIB_ROOT to the directory containing j30.sm, j60.sm and j90.sm')
        os.environ['PSPLIB_ROOT']=str(Path(os.environ['PSPLIB_ROOT']).resolve())
        subprocess.run([sys.executable,str(root/'get_baseline.py')],check=True)
    for pos,(i,h) in enumerate(jobs,1):
        deps=[1] if args.batch in (3,4,5,6,7,9,16) else [8] if args.batch in (17,20,22) else []
        for n in deps+[args.batch]:
            cmd=build(n,i,h)
            print(f'[{pos}/{len(jobs)}] batch {n}: {i}, Gamma={h}',flush=True)
            if not args.list:subprocess.run(cmd,cwd=root,check=True)
if __name__=='__main__':main()
