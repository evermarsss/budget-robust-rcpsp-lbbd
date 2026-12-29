"""Run the frozen COR algorithm over all 480 J30 instances and three budgets.

The 144 previously completed sixth-replicate cases are read from experiment 1
only when its own fingerprint and result checks still pass. No old result is
copied or rewritten. All other results live under this experiment directory.
"""
from __future__ import annotations

from functools import lru_cache
import hashlib
import importlib.util
from pathlib import Path


HERE = Path(__file__).resolve().parent
PLATFORM = HERE.parent
ORIGINAL = PLATFORM / "batch01" / "run_pair.py"


def load_original(name):
    spec = importlib.util.spec_from_file_location(name, ORIGINAL)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


legacy = load_original("cor_main480_legacy")
engine = load_original("cor_main480_engine")
INSTANCES = tuple(f"j30{group}_{replicate}"
                  for group in range(1, 49) for replicate in range(1, 11))
GAMMAS = (5, 10, 15)
METHODS = ("cor_witness34",)
SEED = engine.SEED
THREADS = engine.THREADS
LIMIT = engine.LIMIT
DEVIATION_SCHEME = engine.DEVIATION_SCHEME
gp = engine.gp
input_hash = engine.input_hash
run_id = engine.run_id
original_fingerprint = engine.fingerprint
new_result_check = engine.valid_result

engine.HERE = HERE
engine.INSTANCES = INSTANCES
engine.GAMMAS = GAMMAS
engine.METHODS = METHODS
engine.RUNS = HERE / "runs"
engine.PAIRS = HERE / "pairs"


@lru_cache(maxsize=1)
def fingerprint():
    digest = hashlib.sha256()
    digest.update(original_fingerprint().encode("ascii"))
    digest.update(Path(__file__).read_bytes())
    return digest.hexdigest()


def valid_result(name, gamma, method, code_sha=None):
    if method not in METHODS or name not in INSTANCES or gamma not in GAMMAS:
        return None
    if name.endswith("_6"):
        old = legacy.valid_result(name, gamma, method)
        if old is not None:
            return {**old, "result_source": "experiment1_reused"}
    new = new_result_check(name, gamma, method, code_sha or fingerprint())
    return {**new, "result_source": "main480_new"} if new is not None else None


engine.fingerprint = fingerprint
engine.valid_result = valid_result


def main():
    engine.main()


if __name__ == "__main__":
    main()
