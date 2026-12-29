"""Frozen, resumable supplements. One runner instance per dashboard card."""
from __future__ import annotations
import argparse, hashlib, importlib.util, json
from pathlib import Path
from types import SimpleNamespace
from gurobipy import GRB

PLATFORM=Path(__file__).resolve().parent
HARD=(9,13,14,29,41,45,46)
MFS_GROUPS=(9,10,13,14,25,29,30,41,42,45,46,47)

def load(path,name):
    spec=importlib.util.spec_from_file_location(name,path)
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    return module

def make_j30(here,kind):
    base=load(PLATFORM/'batch01'/'run_pair.py','supp_'+kind)
    legacy_fingerprint=base.fingerprint
    if kind=='gamma':
        instances=tuple(f'j30{g}_{r}' for g in HARD for r in (2,6))
        gammas=(7,12);methods=('cor_witness34',);seed=11
    elif kind=='bold_holdout':
        instances=tuple(f'j30{g}_2' for g in range(1,49))
        gammas=(15,);methods=('bold_common_sgs',);seed=11
    elif kind=='seed':
        instances=tuple(f'j30{g}_6__s{s}' for g in HARD for s in (23,47))
        gammas=(15,);methods=('cor_witness34','bold_common_sgs');seed=None
    else:raise ValueError(kind)
    base.HERE=here;base.RUNS=here/'runs';base.PAIRS=here/'pairs'
    base.INSTANCES=instances;base.GAMMAS=gammas;base.METHODS=methods
    def actual(name):return name.split('__s')[0]
    def configure(name):base.SEED=int(name.split('__s')[1]) if '__s' in name else 11
    original_input_hash=base.input_hash
    def input_hash(name):return original_input_hash(actual(name))
    base.input_hash=input_hash
    def fingerprint():
        h=hashlib.sha256();h.update(legacy_fingerprint().encode('ascii'))
        h.update(Path(__file__).read_bytes());h.update((here/'run_pair.py').read_bytes())
        h.update(kind.encode('ascii'));return h.hexdigest()
    base.fingerprint=fingerprint
    def run_id(name,gamma,method):configure(name);return base.run_id(name,gamma,method)
    def valid_result(name,gamma,method):
        if name not in instances or gamma not in gammas or method not in methods:return None
        configure(name);return base.valid_result(name,gamma,method)
    def main():
        parser=argparse.ArgumentParser();parser.add_argument('--instance',choices=instances,required=True)
        parser.add_argument('--gamma',type=int,choices=gammas,required=True)
        parser.add_argument('--worker-id',type=int,choices=(1,2,3,4),required=True)
        a=parser.parse_args();name=a.instance;g=a.gamma;configure(name)
        current=actual(name)
        if all(valid_result(name,g,m) for m in methods):return
        instance,arcs,ub,prep=base.prepare_case(current,g)
        pair=base.pair_manifest(name,g,arcs,ub,prep,fingerprint())
        project=base.pilot.load_instance(str(base.DATA/f'{current}.sm'))
        pool=base.dynamic_pool(name)
        # Keep output ID unique for solver seed; project data retain the real ID.
        if kind=='seed':instance.name=name
        for method in methods:
            if valid_result(name,g,method):continue
            if method=='cor_witness34':
                row=base.run_main(name,g,instance,arcs,ub,prep,pool,pair,fingerprint())
            else:
                row=base.run_bold(name,g,project,instance,arcs,ub,prep,pair,fingerprint())
            if row['status']==GRB.OPTIMAL and method=='bold_common_sgs' and kind=='bold_holdout':
                full=load(PLATFORM/'batch08'/'run_pair.py','supp_main_ref')
                ref=full.valid_result(current,g,'cor_witness34')
                if ref and ref['status']==GRB.OPTIMAL and abs(ref['objective']-row['objective'])>1e-5:
                    raise RuntimeError('Bold/full optimal objective differs')
            print('DONE',name,g,method,row['status'],row.get('objective'),flush=True)
    return SimpleNamespace(INSTANCES=instances,GAMMAS=gammas,METHODS=methods,
        SEED=11,THREADS=4,LIMIT=1200,DEVIATION_SCHEME=base.DEVIATION_SCHEME,
        gp=base.gp,input_hash=input_hash,fingerprint=fingerprint,run_id=run_id,
        valid_result=valid_result,main=main)

def make_j60(here):
    source=load(PLATFORM/'large_seed_ablation.py','supp_j60_source')
    source.GROUPS=tuple(f'{g}_{r}' for g in (5,6,9,13,14,21,25,26,29,30,37,41,45,46,1,2,3,4) for r in (2,3))
    source.SEEDS=(11,);source.METHODS=('full',)
    runner=source.make_runner('j60',here)
    return runner

def make_mfs(here):
    engine=load(PLATFORM/'experiment_engine.py','supp_mfs_engine')
    full=load(PLATFORM/'batch08'/'run_pair.py','supp_mfs_ref')
    original=engine.fingerprint
    instances=tuple(f'j30{g}_2' for g in MFS_GROUPS)
    methods=('raw_one','min_one','witness3')
    engine.base=full.engine;engine.INSTANCES=instances
    engine.CATALOG['supp_mfs']=methods;engine.FOLDERS['supp_mfs']=here
    def fingerprint():
        h=hashlib.sha256();h.update(original().encode());h.update(full.fingerprint().encode())
        h.update(Path(__file__).read_bytes());h.update((here/'run_pair.py').read_bytes());return h.hexdigest()
    engine.fingerprint=fingerprint
    original_select=engine.core.select_cuts
    active=[None]
    def select(instance,real,check,policy,seen):
        if active[0]=='witness3':return original_select(instance,real,check,'witness3',seen)
        from time import perf_counter
        start=perf_counter();resource=int(check.failed_resource)
        raw, minimal=engine.core.first_certificate(instance,real,set(check.reachability),resource)
        group=tuple(sorted(raw)) if active[0]=='raw_one' else tuple(minimal)
        return [(resource,group,active[0])],dict(selection_seconds=perf_counter()-start,
            witness_size=len(raw),selected_size=len(group),already_submitted=int(group in seen))
    engine.core.select_cuts=select
    def valid_result(name,g,method):
        if name not in instances or g!=15 or method not in methods:return None
        return engine.valid_result('supp_mfs',name,g,method)
    def main():
        parser=argparse.ArgumentParser();parser.add_argument('--instance',choices=instances,required=True)
        parser.add_argument('--gamma',type=int,choices=(15,),required=True)
        parser.add_argument('--worker-id',type=int,choices=(1,2,3,4),required=True)
        a=parser.parse_args()
        ref=full.valid_result(a.instance,15,'cor_witness34')
        if ref is None:raise RuntimeError('Validated full reference absent')
        for method in methods:
            active[0]=method;engine.CATALOG['supp_mfs']=(method,)
            engine.run_case('supp_mfs',a.instance,15)
            row=valid_result(a.instance,15,method)
            if row is None:raise RuntimeError('Invalid MFS result')
            if abs(row['root_lp']-ref['root_lp'])>1e-5:raise RuntimeError('Root LP drift')
            print('DONE',a.instance,method,row['status'],flush=True)
    return SimpleNamespace(INSTANCES=instances,GAMMAS=(15,),METHODS=methods,
        SEED=11,THREADS=4,LIMIT=1200,DEVIATION_SCHEME=engine.DEVIATION_SCHEME,
        gp=engine.gp,input_hash=engine.input_hash,fingerprint=fingerprint,
        run_id=engine.run_id,valid_result=valid_result,main=main)
