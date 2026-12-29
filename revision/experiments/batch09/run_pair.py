"""One-factor MFS cut mechanisms on the frozen 48 J30 Gamma=15 pairs."""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
from functools import lru_cache
from pathlib import Path
import sys
from time import perf_counter


HERE = Path(__file__).resolve().parent
PLATFORM = HERE.parent
sys.path.insert(0, str(PLATFORM))
SOURCE = PLATFORM / "experiment_engine.py"
spec = importlib.util.spec_from_file_location("cor_mfs_mechanism_engine", SOURCE)
engine = importlib.util.module_from_spec(spec)
spec.loader.exec_module(engine)

INSTANCES = engine.INSTANCES
GAMMAS = (15,)
METHODS = ("raw_one", "min_one", "witness3")
SEED = engine.SEED
THREADS = engine.THREADS
LIMIT = engine.LIMIT
DEVIATION_SCHEME = engine.DEVIATION_SCHEME
gp = engine.gp
input_hash = engine.input_hash
run_id = engine.run_id

engine.CATALOG["mfsmechanism"] = METHODS
engine.FOLDERS["mfsmechanism"] = HERE
source_fingerprint = engine.fingerprint
source_select_cuts = engine.core.select_cuts
current_method = None


@lru_cache(maxsize=1)
def fingerprint():
    digest = hashlib.sha256()
    digest.update(source_fingerprint().encode("ascii"))
    digest.update(Path(__file__).read_bytes())
    return digest.hexdigest()


engine.fingerprint = fingerprint


def valid_result(name, gamma, method):
    if name not in INSTANCES or gamma != 15 or method not in METHODS:
        return None
    return engine.valid_result("mfsmechanism", name, gamma, method)


def select_strategy(instance, real, check, policy, seen):
    if current_method == "witness3":
        return source_select_cuts(instance, real, check, "witness3", seen)
    if current_method not in ("raw_one", "min_one"):
        raise RuntimeError(f"Unknown MFS mechanism: {current_method}")
    started = perf_counter()
    resource = int(check.failed_resource)
    raw, minimal = engine.core.first_certificate(
        instance, real, set(check.reachability), resource)
    group = tuple(sorted(raw)) if current_method == "raw_one" else tuple(minimal)
    return [(resource, group, current_method)], dict(
        selection_seconds=perf_counter() - started,
        witness_size=len(raw), selected_size=len(group),
        already_submitted=int(group in seen))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--instance", required=True, choices=INSTANCES)
    parser.add_argument("--gamma", required=True, type=int, choices=GAMMAS)
    parser.add_argument("--worker-id", required=True, type=int, choices=(1, 2, 3, 4))
    args = parser.parse_args()
    if gp.gurobi.version()[0] != 10:
        raise RuntimeError(f"Gurobi 10.x required; found {gp.gurobi.version()}")
    engine.core.select_cuts = select_strategy
    order = METHODS if INSTANCES.index(args.instance) % 2 == 0 else METHODS[::-1]
    for method in order:
        global current_method
        current_method = method
        engine.CATALOG["mfsmechanism"] = (method,)
        print(f"MFS PAIR START {args.instance} Gamma={args.gamma} {method}", flush=True)
        engine.run_case("mfsmechanism", args.instance, args.gamma)
        result = valid_result(args.instance, args.gamma, method)
        if result is None:
            raise RuntimeError(f"Missing or invalid result: {args.instance} {method}")
        reference = engine.base.valid_result(args.instance, args.gamma,
                                             "cor_witness34")
        if (reference is None
                or result["initial_variables"] != reference["initial_variables"]
                or result["initial_constraints"] != reference["initial_constraints"]
                or result["initial_nonzeros"] != reference["initial_nonzeros"]
                or abs(result["root_lp"] - reference["root_lp"]) > 1e-5):
            raise RuntimeError(f"Initial master drifted from full algorithm: "
                               f"{args.instance} {method}")
    print(f"MFS PAIR DONE {args.instance} Gamma={args.gamma}", flush=True)


if __name__ == "__main__":
    main()
