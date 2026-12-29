"""Held-out replicate 2 ablations against already completed full J30 runs.

The experiment_engine model and solver settings stay frozen. Only the read-only
full-method reference is redirected to the validated 480-run experiment.
"""
from __future__ import annotations

import argparse
from functools import lru_cache
import hashlib
import importlib.util
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
PLATFORM = HERE.parent
sys.path.insert(0, str(PLATFORM))


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


engine = load(PLATFORM / "experiment_engine.py", "cor_holdout_engine")
main480 = load(PLATFORM / "batch08" / "run_pair.py",
               "cor_holdout_main480")
INSTANCES = tuple(f"j30{group}_2" for group in range(1, 49))
GAMMAS = (15,)
METHODS = ("no_static_pair", "no_sgs_start")
SEED, THREADS, LIMIT = engine.SEED, engine.THREADS, engine.LIMIT
DEVIATION_SCHEME = engine.DEVIATION_SCHEME
gp = engine.gp
input_hash = engine.input_hash
run_id = engine.run_id
engine.INSTANCES = INSTANCES
engine.CATALOG["holdout_ablation"] = METHODS
engine.FOLDERS["holdout_ablation"] = HERE
engine.base = main480.engine
source_fingerprint = engine.fingerprint


@lru_cache(maxsize=1)
def fingerprint():
    digest = hashlib.sha256()
    digest.update(source_fingerprint().encode("ascii"))
    digest.update(main480.fingerprint().encode("ascii"))
    digest.update(Path(__file__).read_bytes())
    return digest.hexdigest()


engine.fingerprint = fingerprint


def valid_result(name, gamma, method):
    if name not in INSTANCES or gamma not in GAMMAS or method not in METHODS:
        return None
    return engine.valid_result("holdout_ablation", name, gamma, method)


def preflight(name, gamma):
    reference = main480.valid_result(name, gamma, "cor_witness34")
    if reference is None:
        raise RuntimeError(f"Missing validated full-method result: {name} g{gamma}")
    manifest = engine.base.PAIRS / f"{name}_g{gamma}_s{SEED}.json"
    if not manifest.is_file():
        raise RuntimeError(f"Missing common SGS manifest: {manifest}")
    return reference


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--instance", required=True, choices=INSTANCES)
    parser.add_argument("--gamma", required=True, type=int, choices=GAMMAS)
    parser.add_argument("--worker-id", required=True, type=int, choices=(1, 2, 3, 4))
    args = parser.parse_args()
    if gp.gurobi.version()[0] != 10:
        raise RuntimeError("Gurobi 10.x required")
    reference = preflight(args.instance, args.gamma)
    for method in METHODS:
        engine.CATALOG["holdout_ablation"] = (method,)
        engine.run_case("holdout_ablation", args.instance, args.gamma)
        row = valid_result(args.instance, args.gamma, method)
        if row is None:
            raise RuntimeError(f"Invalid result: {args.instance} {method}")
        if row["initial_variables"] != reference["initial_variables"]:
            raise RuntimeError(f"Ordering variable count drifted: {args.instance} {method}")
        if method == "no_sgs_start" and (
                row["initial_constraints"] != reference["initial_constraints"]
                or row["initial_nonzeros"] != reference["initial_nonzeros"]
                or abs(row["root_lp"] - reference["root_lp"]) > 1e-5):
            raise RuntimeError(f"SGS-start-only model drifted: {args.instance}")
        if method == "no_static_pair" and (
                row["initial_constraints"] > reference["initial_constraints"]
                or row["root_lp"] > reference["root_lp"] + 1e-5):
            raise RuntimeError(f"Static-pair ablation invalid: {args.instance}")
        print("HOLDOUT DONE", args.instance, args.gamma, method,
              row["status"], row.get("objective"), row.get("final_gap"), flush=True)


if __name__ == "__main__":
    main()
