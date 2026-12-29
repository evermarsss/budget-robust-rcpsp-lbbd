"""Shared paired J60/J90 multi-seed ablation runner; no automatic launch."""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import re
from pathlib import Path
from types import SimpleNamespace

from gurobipy import GRB

PLATFORM = Path(__file__).resolve().parent
DATA_ROOT = Path(__import__('os').environ['PSPLIB_ROOT'])
SEEDS = (11, 23, 47)
GAMMAS = (10,)
METHODS = ("full", "no_static_pair", "full_nogood", "lp_sp1")
THREADS, LIMIT = 4, 1200
GROUPS = tuple(f"{group}_6" for group in range(1, 49))


def make_runner(family: str, here: Path):
    if family not in ("j60", "j90"):
        raise ValueError(family)
    source = PLATFORM / "experiment_engine.py"
    spec = importlib.util.spec_from_file_location(f"cor_large_ablation_{family}", source)
    engine = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(engine)
    original_fingerprint = engine.fingerprint()
    instances = tuple(f"{family}{group}__s{seed}"
                      for group in GROUPS for seed in SEEDS)
    data = DATA_ROOT / f"{family}.sm"
    engine.CATALOG["large_ablation"] = METHODS
    engine.FOLDERS["large_ablation"] = here
    engine.INSTANCES = instances
    engine.GAMMAS = GAMMAS
    engine.RUN_VERSION = "large-seeds-v2"
    engine.DEVIATION_SCHEME = "exact_half_nominal"

    def unpack(pseudo):
        match = re.fullmatch(rf"({family}\d+_\d+)__s(11|23|47)", pseudo)
        if match is None or pseudo not in instances:
            raise ValueError(pseudo)
        return match.group(1), int(match.group(2))

    def input_hash(pseudo):
        actual, _ = unpack(pseudo)
        return hashlib.sha256((data / f"{actual}.sm").read_bytes()).hexdigest()

    def fingerprint():
        h = hashlib.sha256()
        h.update(original_fingerprint.encode("ascii"))
        for path in (Path(__file__), here / "run_pair.py"):
            h.update(path.read_bytes())
        h.update(family.encode("ascii"))
        return h.hexdigest()

    engine.input_hash = input_hash
    engine.fingerprint = fingerprint
    engine.base.DATA = data

    def configure(pseudo):
        _, seed = unpack(pseudo)
        engine.SEED = seed

    def run_id(pseudo, gamma, method):
        configure(pseudo)
        return engine.run_id(pseudo, gamma, method)

    def valid_result(pseudo, gamma, method):
        if pseudo not in instances or gamma not in GAMMAS or method not in METHODS:
            return None
        configure(pseudo)
        return engine.valid_result("large_ablation", pseudo, gamma, method)

    def main():
        parser = argparse.ArgumentParser()
        parser.add_argument("--instance", choices=instances, required=True)
        parser.add_argument("--gamma", choices=GAMMAS, type=int, required=True)
        parser.add_argument("--worker-id", choices=(1, 2, 3, 4), type=int, required=True)
        args = parser.parse_args()
        pseudo, gamma = args.instance, args.gamma
        configure(pseudo)
        actual, seed = unpack(pseudo)
        instance, arcs, ub, prep = engine.base.prepare_case(actual, gamma)
        if instance.name != actual:
            raise RuntimeError("Loaded unexpected PSPLIB instance")
        encoded = json.dumps(sorted([list(pair) for pair in arcs]),
                             separators=(",", ":"))
        arc_hash = hashlib.sha256(encoded.encode("utf-8")).hexdigest()
        pair_path = here / "pairs" / f"{pseudo}_g{gamma}_s{seed}.json"
        pair = dict(instance=actual, pseudo_instance=pseudo, gamma=gamma,
                    seed=seed, input_sha256=input_hash(pseudo), sgs_ub=ub,
                    sgs_arc_sha256=arc_hash, sgs_arc_count=len(arcs),
                    code_sha256=fingerprint())
        if pair_path.exists():
            old = json.loads(pair_path.read_text(encoding="utf-8"))
            if any(old.get(k) != pair[k] for k in
                   ("input_sha256", "sgs_ub", "sgs_arc_sha256", "code_sha256")):
                raise RuntimeError("Certified SGS changed on resume")
        else:
            engine.atomic_json(pair_path, pair)
        full = valid_result(pseudo, gamma, "full")
        if full is None:
            # Full result initially references itself. The true values replace this
            # placeholder immediately after the full run, before any ablation starts.
            placeholder = dict(run_id=run_id(pseudo, gamma, "full"),
                root_lp=None, initial_variables=0, initial_constraints=0,
                initial_nonzeros=0, status=GRB.TIME_LIMIT, objective=None)
            full = engine.run_method("large_ablation", "full", pseudo, gamma,
                                     (instance, arcs, ub, prep, placeholder))
            full.update(reference_full_run_id=full["run_id"],
                reference_full_root_lp=full["root_lp"],
                reference_full_initial_variables=full["initial_variables"],
                reference_full_initial_constraints=full["initial_constraints"],
                reference_full_initial_nonzeros=full["initial_nonzeros"],
                delta_root_lp_vs_full=0,
                delta_variables_vs_full=0, delta_constraints_vs_full=0)
            engine.atomic_json(engine.folder("large_ablation", pseudo, gamma,
                                            "full") / "result.json", full)
        if full["sgs_ub"] != ub:
            raise RuntimeError("Full run SGS UB differs from paired variants")
        original_oracle = engine.check_resource_flow
        for method in METHODS[1:]:
            if method == "lp_sp1":
                # The published LP-SP1 oracle is already available in the source
                # package. Switch only this callback oracle; the master is identical.
                def lp_oracle(ins, selected, active):
                    return original_oracle(ins, selected, active, oracle="lp")
                engine.check_resource_flow = lp_oracle
            try:
                variant = engine.run_method("large_ablation", method, pseudo, gamma,
                                            (instance, arcs, ub, prep, full))
            finally:
                engine.check_resource_flow = original_oracle
            if method == "lp_sp1" and (
                    variant["initial_variables"] != full["initial_variables"]
                    or variant["initial_constraints"] != full["initial_constraints"]
                    or variant["initial_nonzeros"] != full["initial_nonzeros"]
                    or variant["root_lp"] is None or full["root_lp"] is None
                    or abs(variant["root_lp"]-full["root_lp"]) > 1e-5):
                raise RuntimeError("LP-SP1 changed the master or root LP")

    return SimpleNamespace(INSTANCES=instances, GAMMAS=GAMMAS, METHODS=METHODS,
        SEED="11,23,47", THREADS=THREADS, LIMIT=LIMIT,
        DEVIATION_SCHEME=engine.DEVIATION_SCHEME, gp=engine.gp,
        input_hash=input_hash, fingerprint=fingerprint,
        run_id=run_id, valid_result=valid_result, main=main,
        prepare=engine.base.prepare_case, build_model=engine.build_model)
