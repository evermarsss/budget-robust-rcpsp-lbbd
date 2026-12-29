from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from supplement_runner import make_j30
runner=make_j30(Path(__file__).resolve().parent,'bold_holdout')
INSTANCES,GAMMAS,METHODS=runner.INSTANCES,runner.GAMMAS,runner.METHODS
SEED,THREADS,LIMIT,DEVIATION_SCHEME=runner.SEED,runner.THREADS,runner.LIMIT,runner.DEVIATION_SCHEME
gp,input_hash,fingerprint,run_id,valid_result,main=runner.gp,runner.input_hash,runner.fingerprint,runner.run_id,runner.valid_result,runner.main
if __name__=='__main__':main()
