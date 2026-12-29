# Revised computational experiments

## Recompute from archived runs

Run the following commands in this directory with Python 3.11. No optimizer, external project files or network access are needed after installing the analysis dependencies.

~~~sh
python -m pip install -r requirements.txt
python reproduce.py
~~~

The program prints paired summaries, model sizes, initial LP and root bounds, cut counts, sensitivity results, time shares, paired tests and diagnostic checks. The two vector plots go to figures/cor-profiles.pdf and figures/cor-groups.pdf. The PNG files are previews. Run-level data are stored separately in data/. These files contain summaries, not complete optimizer logs. The archived data are never overwritten by the solver commands below.

For the main comparison expect 134 and 111 optimality proofs out of 144, with 108 LBBD wins on time among 111 common proofs. At budgets 5, 10 and 15 the 480-project study yields 466, 462 and 452 proofs. The SGS path inequality is violated at two initial LP solutions and improves one bound. The script also reports exploratory diagnostics beyond the manuscript.

The analysis has been tested with Python 3.11, numpy 2.3.3, scipy 1.16.2, pandas 2.3.3 and matplotlib 3.10.7.

## Re-run optimization

Use a separate Python 3.11 environment with a valid Gurobi license permitting full-size models. Install dependencies from this directory. Gurobi 10.0.1, OR-Tools 9.15.6755 and psutil 7.2.2 were used to test the entry points. If the exact optimizer wheel is unavailable for your platform, use an appropriate Gurobi distribution. The drivers require Gurobi 10.x.

Download the single-mode J30, J60 and J90 .sm sets from [PSPLIB](https://www.om-db.wi.tum.de/psplib/). Extract to directories such as PSPLIB/j30.sm/j301_6.sm, PSPLIB/j60.sm/j601_6.sm and PSPLIB/j90.sm/j901_6.sm. Supply the parent directory PSPLIB as PSPLIB_ROOT. The input files are not redistributed.

The drivers depend on the [Bold and Goerigk implementation](https://github.com/boldm1/two-stage-robust-RCPSP/tree/94e7bc23e0ee82574335f11850a554766a85f673/code). The setup script fetches three upstream Python files and verifies them against the original study copies. Inspect the upstream code before use. These files remain under their authors' terms. The adapter loads their model function, supplies the common precedence extension, flow and bound, and instruments the run for comparison. The same dependencies are needed for loading instances in other batches.

~~~sh
python -m pip install -r requirements-solve.txt
python get_baseline.py
~~~

Set the path in PowerShell, replacing the example with your local directory.

~~~powershell
$env:PSPLIB_ROOT = 'D:/data/PSPLIB'
~~~

On Linux or macOS use export PSPLIB_ROOT=/your/path/PSPLIB. Windows is the tested platform. Then, for example,

~~~sh
python run.py 1 --instance j301_6 --gamma 15
python run.py 4 --instance j301_6 --gamma 15
python run.py 2 --instance j301_6 --gamma 0
python run.py 15 --list
~~~

The first three commands were tested on j301_6. Both main models returned 72 from a common upper bound of 73.5. Both big-M LP variants returned 57. At zero budget LBBD and CP-SAT both returned 48. These are smoke checks. We have not rerun the full study from this distribution.

The list option only previews jobs. To solve all listed cases in a batch, use e.g. python run.py 1 --all. This can take a long time. Each command is sequential and includes any necessary reference jobs. Use the same checkout and environment when resuming. Valid completed jobs are reused. Use a fresh checkout to force a clean rerun. Large-project identifiers encode the seed, e.g. j901_6__s11. Run outputs include result.json files below experiments/ in batch-specific subdirectories. Keep generated logs, paths and license information local. The CSV files represent the archived study. New solves produce separate records and are not automatically substituted into the published summaries.

## Batch map

The first column corresponds to the CSV filename and to the integer argument of run.py (use 1 for 01). The runner reads the case list from the archive, not the objective values. Batch 26 is a record of timing repairs applied to 15 during analysis, not a separate algorithm.

| Batch | Design |
| --- | --- |
| 01 | 48 J30 projects, replicate 6, budgets 5, 10, 15, half nominal deviations, LBBD and BG |
| 02 | LBBD and CP-SAT, budgets 0 and 30, 48 J30 projects |
| 03 | Remove variable fixing, initial pair constraints or MIP start separately |
| 04 | Common vs arc- and layer-specific big-M, LP diagnostic |
| 05 | Full ordering no-good cut |
| 06 | Delayed SP2 path generation |
| 07 | Initial LP with one SGS path inequality. Blank post-cut fields indicate that no re-solve was required |
| 08 | All 480 J30 projects at three budgets, including 144 shared LBBD records from 01 |
| 09 | One raw antichain, one reduced set or multiple triples. Compare with 01 and 05 |
| 13 | 16 projects, deviation sensitivity including heterogeneous rates. Use 01 for the 0.50 reference |
| 14, 15 | J60 and J90, 48 projects each, budget 10, seeds 11, 23, 47, full algorithm, no initial pairs, LP check |
| 16 | Reverse deletion order, compare with 09 |
| 17, 20 | Replicate 2, removed start or pairs and BG. Use 08 for the reference |
| 22 | Replicate 2, 12 high-demand groups, antichain rules |
| 24 | BG budgets 3, 5, 7 and rounded-up half durations, 16 projects |
| 26 | Same-setting replacements, matched to 15 by project, budget, seed and repaired method |

Batches 13, 16 and 24 use group numbers 1, 4, 7, 10, 13, 16, 18, 21, 24, 27, 30, 35, 38, 41, 44 and 47, replicate 6. Separate software modules under lib/ implement graph operations, flow checks, antichain recovery, preprocessing and initialization. The run drivers use four threads per optimization with a 1200-second optimization limit and seed 11 unless the design specifies another seed. The archived experiments ran with variable concurrency on an eight-core Windows system. Solver versions, hardware, concurrency and scheduling can affect wall times, final bounds and proofs at the time limit. Local hashes can differ after path and packaging changes.

## Reading the numbers

Time in a paired comparison is the median of full_algorithm_seconds among cases both methods solved to optimality. It includes preparation, model construction and optimization, including initial flow construction for BG. Separate initial LP diagnostics are excluded. The time ratio is the median of per-case ratios on that same subset. The gap is 100 times (upper bound minus lower bound) divided by the absolute upper bound. Paired mean gaps use only common time limits. The all-J30 sensitivity table summarizes each budget separately. Initial LP and solver root bounds differ. Only 22 J30 projects have both root observations.

For the resource-check time comparison, exclude the same three J90 project-seed pairs on both sides due to anomalous LP build times (groups 13, 27 and 31, seed 47). The final gaps are retained. A call counts one candidate, potentially covering multiple resources. The time excludes subsequent cut generation. The code checks resources in sequence and extracts an antichain separately on the first failure. Dynamic triples and quadruples are drawn from that antichain with a reduced-set fallback.

For paired inference, use the project-level mean of the three seed differences in final gap, including proofs, with ties within 1e-6 percentage points excluded. The four two-sided sign tests use a Bonferroni family threshold of 0.05/4. The 144 runs per method and size are not 144 independent projects.
