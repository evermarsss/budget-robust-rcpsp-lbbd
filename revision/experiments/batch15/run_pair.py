"""J90 paired multi-seed ablation entry point."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from large_seed_ablation import make_runner

runner = make_runner("j90", Path(__file__).resolve().parent)
INSTANCES, GAMMAS, METHODS = runner.INSTANCES, runner.GAMMAS, runner.METHODS
SEED, THREADS, LIMIT = runner.SEED, runner.THREADS, runner.LIMIT
DEVIATION_SCHEME, gp = runner.DEVIATION_SCHEME, runner.gp
input_hash, fingerprint = runner.input_hash, runner.fingerprint
run_id, valid_result, main = runner.run_id, runner.valid_result, runner.main

if __name__ == "__main__":
    main()
