"""Pre-registered J30 duration-deviation sensitivity, frozen COR algorithm."""
from __future__ import annotations

import argparse
from dataclasses import replace
import hashlib
import importlib.util
import json
import os
from pathlib import Path
from time import perf_counter

import gurobipy as gp

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "batch01" / "run_pair.py"
spec = importlib.util.spec_from_file_location("cor_sensitivity_frozen", SOURCE)
base = importlib.util.module_from_spec(spec)
spec.loader.exec_module(base)
BASE_FINGERPRINT = base.fingerprint()

# One group per RF x RS cell; NC rotates deterministically (6/5/5 cells).
GROUPS = tuple(16 * ((rf + rs) % 3) + 4 * rf + rs + 1
               for rf in range(4) for rs in range(4))
INSTANCES = tuple(f"j30{group}_6" for group in GROUPS)
GAMMAS = (15,)
METHODS = ("alpha025", "alpha075", "hetero025_050_075")
SEED, THREADS, LIMIT = 11, 4, 1200
DEVIATION_SCHEME = "duration_sensitivity_v1"
gp = base.gp
input_hash = base.input_hash
VARIANTS = {"alpha025": .25, "alpha075": .75,
            "hetero025_050_075": None}


def variant_fingerprint(method):
    h = hashlib.sha256()
    h.update(BASE_FINGERPRINT.encode("ascii"))
    h.update(Path(__file__).read_bytes())
    h.update(method.encode("ascii"))
    return h.hexdigest()


def fingerprint():
    h = hashlib.sha256()
    for method in METHODS:
        h.update(variant_fingerprint(method).encode("ascii"))
    return h.hexdigest()


def run_id(name, gamma, method):
    if method not in METHODS:
        raise ValueError(method)
    return f"{method}/runs/{name}_g{gamma}_witness34_s{SEED}_t{LIMIT}_v2"


def deviation_factors(name, real, method):
    if VARIANTS[method] is not None:
        return {i: VARIANTS[method] for i in real}
    # Ten activities at each level, independent of the activity durations.
    ordered = sorted(real, key=lambda i: hashlib.sha256(
        f"cor-hetero-v1:{name}:{i}".encode("ascii")).digest())
    n = len(ordered)
    assert n == 30
    return {i: (.25 if k < 10 else .5 if k < 20 else .75)
            for k, i in enumerate(ordered)}


def prepare(name, gamma, method):
    start = perf_counter()
    project = base.pilot.load_instance(str(base.DATA / f"{name}.sm"))
    instance = base.pilot.as_instance(project, gamma)
    factors = deviation_factors(name, instance.real_activity_ids, method)
    instance.activities = {i: replace(a, deviation=factors.get(i, 0)*a.nominal_duration)
                           for i, a in instance.activities.items()}
    instance.validate()
    pairs = base.cap.construct_pairs(instance, sparse=False)
    sgs = base.cap.certified_warm_start(instance, pairs, time_limit=5.0)
    if sgs is None:
        raise RuntimeError(f"Certified SGS failed: {name}, {method}")
    arcs = base.cap.transitive_closure(set(instance.activities),
        set(instance.arcs) | set(sgs.extension_arcs))
    flow = base.cap.check_resource_flow(instance, set(instance.real_activity_ids), arcs)
    if not flow.feasible:
        raise RuntimeError("Certified SGS resource-flow check failed")
    ub = base.pilot.path_labels(instance, arcs)[instance.sink, gamma]
    if abs(ub - sgs.robust_value) > 1e-6:
        raise RuntimeError("Certified SGS objective mismatch")
    prep = dict(own_sgs_seconds=sgs.seconds,
                preparation_seconds=perf_counter()-start,
                own_sgs_ub=ub, own_sgs_arc_count=len(arcs))
    factor_hash = hashlib.sha256(json.dumps(sorted(factors.items()),
        separators=(",", ":")).encode("ascii")).hexdigest()
    return instance, arcs, ub, prep, factor_hash


def configure(method):
    base.HERE = HERE / method
    base.RUNS = base.HERE / "runs"
    base.PAIRS = base.HERE / "pairs"
    base.INSTANCES = INSTANCES
    base.GAMMAS = GAMMAS
    base.METHODS = ("cor_witness34",)
    base.DEVIATION_SCHEME = method
    base.fingerprint = lambda: variant_fingerprint(method)


def valid_result(name, gamma, method):
    if name not in INSTANCES or gamma not in GAMMAS or method not in METHODS:
        return None
    configure(method)
    path = base.folder(name, gamma, "cor_witness34") / "result.json"
    try:
        row = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    if (row.get("instance") == name and row.get("gamma") == gamma
            and row.get("method") == method and row.get("seed") == SEED
            and row.get("threads") == THREADS and row.get("time_limit") == LIMIT
            and row.get("deviation_scheme") == method
            and row.get("code_sha256") == variant_fingerprint(method)
            and row.get("data_sha256") == base.input_hash(name)
            and row.get("gurobi_version") == list(gp.gurobi.version())
            and row.get("status") in (gp.GRB.OPTIMAL, gp.GRB.TIME_LIMIT)
            and row.get("callback_error") is None
            and row.get("mip_start_accepted") is True):
        return row
    return None


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--instance", required=True, choices=INSTANCES)
    parser.add_argument("--gamma", type=int, required=True, choices=GAMMAS)
    parser.add_argument("--worker-id", type=int, required=True, choices=(1, 2, 3, 4))
    args = parser.parse_args()
    if gp.gurobi.version()[0] != 10:
        raise RuntimeError("Gurobi 10.x required")
    name, gamma = args.instance, args.gamma
    for method in METHODS:
        if valid_result(name, gamma, method) is not None:
            print(f"SKIP {name} {method}", flush=True)
            continue
        configure(method)
        print(f"START {name} Gamma={gamma} {method}", flush=True)
        instance, arcs, ub, prep, factor_hash = prepare(name, gamma, method)
        code_sha = variant_fingerprint(method)
        pair = base.pair_manifest(name, gamma, arcs, ub, prep, code_sha)
        row = base.run_main(name, gamma, instance, arcs, ub, prep,
                            base.dynamic_pool(name), pair, code_sha)
        row.update(method=method, deviation_factor_hash=factor_hash,
                   deviation_factors=method, sensitivity_version="duration-v1")
        base.atomic_json(base.folder(name, gamma, "cor_witness34") / "result.json", row)
        print(f"DONE {name} {method} status={row['status']} "
              f"UB={row.get('objective')} LB={row.get('best_bound')} "
              f"time={row.get('full_algorithm_seconds')}", flush=True)


if __name__ == "__main__":
    main()
