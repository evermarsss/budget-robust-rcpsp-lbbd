"""Reverse deletion-order single-MFS check on a prespecified J30 subset."""
from __future__ import annotations
import argparse
import hashlib
import importlib.util
from functools import lru_cache
from pathlib import Path
import sys
from time import perf_counter

HERE=Path(__file__).resolve().parent
PLATFORM=HERE.parent
sys.path.insert(0,str(PLATFORM))
SOURCE=PLATFORM/"experiment_engine.py"
spec=importlib.util.spec_from_file_location("cor_mfs_order_engine",SOURCE)
engine=importlib.util.module_from_spec(spec);spec.loader.exec_module(engine)
INSTANCES=tuple(f"j30{g}_6" for g in (1,18,35,4,21,38,7,24,41,10,27,44,13,30,47,16))
GAMMAS=(15,)
METHODS=("reverse_min_one",)
SEED,THREADS,LIMIT=engine.SEED,engine.THREADS,engine.LIMIT
DEVIATION_SCHEME=engine.DEVIATION_SCHEME
gp=engine.gp
input_hash=engine.input_hash
run_id=engine.run_id
engine.CATALOG["mfs_order"]=METHODS
engine.FOLDERS["mfs_order"]=HERE
source_fingerprint=engine.fingerprint

@lru_cache(maxsize=1)
def fingerprint():
    h=hashlib.sha256()
    h.update(source_fingerprint().encode("ascii"));h.update(Path(__file__).read_bytes())
    return h.hexdigest()
engine.fingerprint=fingerprint

def valid_result(name,gamma,method):
    if name not in INSTANCES or gamma!=15 or method not in METHODS:return None
    return engine.valid_result("mfs_order",name,gamma,method)

def select_strategy(instance,real,check,policy,seen):
    started=perf_counter()
    resource=int(check.failed_resource)
    raw=engine.core.maximum_weight_antichain(instance,real,set(check.reachability),resource)
    if not engine.core.is_antichain(raw,set(check.reachability)):
        raise RuntimeError("Non-antichain certificate")
    group=engine.core.minimize(instance,raw,resource,True)
    weight=sum(instance.activities[i].demand[resource] for i in group)
    if weight<=instance.capacities[resource] or any(
        weight-instance.activities[i].demand[resource]>instance.capacities[resource]
        for i in group):
        raise RuntimeError("Nonminimal certificate")
    return [(resource,group,"reverse_min_one")],dict(
        selection_seconds=perf_counter()-started,witness_size=len(raw),
        selected_size=len(group),already_submitted=int(group in seen))

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--instance",required=True,choices=INSTANCES)
    parser.add_argument("--gamma",required=True,type=int,choices=GAMMAS)
    parser.add_argument("--worker-id",required=True,type=int,choices=(1,2,3,4))
    args=parser.parse_args()
    if gp.gurobi.version()[0]!=10:raise RuntimeError("Gurobi 10.x required")
    engine.core.select_cuts=select_strategy
    engine.run_case("mfs_order",args.instance,args.gamma)
    result=valid_result(args.instance,args.gamma,METHODS[0])
    if result is None:raise RuntimeError("Missing or invalid MFS order result")
    ref=engine.base.valid_result(args.instance,args.gamma,"cor_witness34")
    if ref is None or any(result[k]!=ref[k] for k in
        ("initial_variables","initial_constraints","initial_nonzeros")) or abs(result["root_lp"]-ref["root_lp"])>1e-5:
        raise RuntimeError("Initial master drifted from full algorithm")
    print("DONE",args.instance,args.gamma,result["status"],result.get("objective"),result.get("final_gap"),flush=True)

if __name__=="__main__":main()
