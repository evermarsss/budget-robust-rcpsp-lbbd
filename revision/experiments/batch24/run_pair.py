"""Published Bold parameters with a common certified SGS and common timing."""
from __future__ import annotations

import argparse
from functools import lru_cache
import hashlib
import os
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
PLATFORM = HERE.parent
sys.path.insert(0, str(PLATFORM))
from supplement_runner import load

base = load(PLATFORM.parent / "cor_j30_bold_vs_main_48x3" / "run_pair.py", "bold_original")
current = load(PLATFORM / "batch01" / "run_pair.py", "bold_current_support")
INSTANCES = tuple(f"j30{16*((rf+rs)%3)+4*rf+rs+1}_6"
                  for rf in range(4) for rs in range(4))
GAMMAS, METHODS = base.GAMMAS, base.METHODS
SEED, THREADS, LIMIT = base.SEED, base.THREADS, base.LIMIT
DEVIATION_SCHEME = "ceil_half_nominal"
gp, input_hash, run_id = base.gp, base.input_hash, base.run_id
base.RUNS, base.PAIRS = HERE / "runs", HERE / "pairs"


@lru_cache(maxsize=1)
def fingerprint():
    digest = hashlib.sha256(Path(__file__).read_bytes())
    digest.update(base.fingerprint().encode("ascii"))
    digest.update(current.fingerprint().encode("ascii"))
    return digest.hexdigest()


def valid_result(name, gamma, method):
    if name not in INSTANCES or gamma not in GAMMAS or method not in METHODS:
        return None
    row = base.valid_result(name, gamma, method, fingerprint())
    return row if row and row.get("deviation_scheme") == DEVIATION_SCHEME else None


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--instance", required=True, choices=INSTANCES)
    parser.add_argument("--gamma", required=True, type=int, choices=GAMMAS)
    parser.add_argument("--worker-id", required=True, type=int, choices=range(1, 5))
    args = parser.parse_args()
    name, gamma = args.instance, args.gamma
    print(f"PAIR START {name} Gamma={gamma}", flush=True)
    instance, arcs, ub, prep = base.cap.prepare_case(name, gamma)
    pair = base.pair_manifest(name, gamma, arcs, ub, prep, fingerprint())
    project = base.pilot.load_instance(str(base.DATA / f"{name}.sm"))
    position = INSTANCES.index(name) * len(GAMMAS) + GAMMAS.index(gamma)
    order = METHODS if position % 2 == 0 else METHODS[::-1]
    results = {}
    for method in order:
        row = valid_result(name, gamma, method)
        if row is None:
            if method == "cor_witness34":
                row = base.run_main(name, gamma, instance, arcs, ub, prep,
                                    current.dynamic_pool(name), pair, fingerprint())
                row["full_algorithm_seconds"] = row["full_algorithm_seconds_equivalent"]
                row["global_mfs_diagnostic_enabled"] = False
            else:
                row = base.run_bold(name, gamma, project, instance, arcs, ub, prep,
                                    pair, fingerprint())
                row["full_algorithm_seconds"] -= row.get("root_lp_seconds") or 0.0
            row.update(deviation_scheme=DEVIATION_SCHEME, time_scale=1,
                       diagnostic_root_lp_seconds=row.get("root_lp_seconds"),
                       dispatch_active_workers=int(os.getenv("COR_ACTIVE_WORKERS", "1")))
            base.atomic_json(base.folder(name, gamma, method) / "result.json", row)
        results[method] = row
        print("DONE", name, gamma, method, row["status"], row["objective"], flush=True)

    cor, bold = (results[method] for method in METHODS)
    if (cor["sgs_arc_sha256"] != bold["sgs_arc_sha256"]
            or cor["sgs_ub"] != bold["sgs_ub"]
            or cor["best_bound"] > bold["objective"] + 1e-5
            or bold["best_bound"] > cor["objective"] + 1e-5
            or (cor["status"] == bold["status"] == gp.GRB.OPTIMAL
                and abs(cor["objective"] - bold["objective"]) > 1e-5)):
        raise RuntimeError(f"Pair failed common start or objective/bound checks: {name} g{gamma}")


if __name__ == "__main__":
    main()
