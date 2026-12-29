"""J90 continuation without no-good; algorithm source and result hash remain frozen."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import large_seed_ablation as frozen

frozen.METHODS = ("full", "no_static_pair", "lp_sp1")
runner = frozen.make_runner("j90", Path(__file__).resolve().parent)
INSTANCES, GAMMAS, METHODS = runner.INSTANCES, runner.GAMMAS, runner.METHODS
SEED, THREADS, LIMIT = runner.SEED, runner.THREADS, runner.LIMIT
DEVIATION_SCHEME, gp = runner.DEVIATION_SCHEME, runner.gp
input_hash, fingerprint = runner.input_hash, runner.fingerprint
run_id, valid_result, main = runner.run_id, runner.valid_result, runner.main

if __name__ == "__main__":
    main()
