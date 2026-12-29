"""J30 MFS holdout comparison: witness-local versus static size-3/4 cuts.

Dynamic policies enumerate MFS only inside the SP1 witness of the current
infeasible candidate. The static34 policy inserts all original-graph 3/4-MFS
before optimization, then retains one valid fallback cut per failed check.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import hashlib
from itertools import combinations
import json
import logging
import math
import os
from pathlib import Path
import platform
import shutil
import sys
import tempfile
from time import perf_counter

import gurobipy as gp
from gurobipy import GRB


HERE = Path(__file__).resolve().parent
SWEEP = HERE.parent / "mfs_cap_sweep_j30"
sys.path.insert(0, str(SWEEP))

from run_mfs_cap_sweep import prepare_case, minimize  # noqa: E402
from run_pilot import DATA, as_instance, build_cor, load_instance  # noqa: E402
from br_rcpsp_as.algorithms.graph import transitive_closure  # noqa: E402
from br_rcpsp_as.algorithms.mfs import is_antichain, maximum_weight_antichain  # noqa: E402
from br_rcpsp_as.algorithms.resource_flow import check_resource_flow  # noqa: E402


# One replicate (_4) from eight preselected PSPLIB parameter groups. Neither
# instance from the two-case tuning sweep is reused here.
INSTANCES = ("j305_4", "j3010_4", "j3016_4", "j3021_4",
             "j3026_4", "j3029_4", "j3037_4", "j3043_4")
GAMMAS = (5, 10)
SEEDS = (11,)
POLICIES = ("static34", "witness34")
MAX_SIZE = {"one": 0, "witness3": 3, "witness34": 4,
            "witness345": 5, "static34": 4}
RUNS = HERE / "runs"
POOLS = HERE / "pools"
LOGGER = logging.getLogger("mfs_size_holdout")
POOL_VERSION = 1
RUN_VERSION = 2


def code_fingerprint():
    """Invalidate completed-run cache if the experiment or model code changes."""
    core = HERE.parent / "lib" / "br_rcpsp_as"
    files = [HERE / "run_cardinality_sweep.py", SWEEP / "run_mfs_cap_sweep.py",
             SWEEP.parent / "pilot_j30_g5_g10" / "run_pilot.py"]
    files.extend(sorted(core.rglob("*.py")))
    digest = hashlib.sha256()
    for path in files:
        digest.update(str(path).encode("utf-8"))
        digest.update(path.read_bytes())
    return digest.hexdigest()


def write_json_atomic(path: Path, payload: dict):
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_name(path.name + f".{os.getpid()}.tmp")
    temp.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
    os.replace(temp, path)


def make_pool(instance_name: str):
    """Enumerate all size 3-5 MFS from the original precedence network once."""
    source = DATA / f"{instance_name}.sm"
    digest = hashlib.sha256(source.read_bytes()).hexdigest()
    path = POOLS / f"{instance_name}_mfs3to5_v{POOL_VERSION}.json"
    if path.exists():
        try:
            cached = json.loads(path.read_text(encoding="utf-8"))
            if (cached.get("version") == POOL_VERSION
                    and cached.get("input_sha256") == digest
                    and cached.get("complete") is True):
                LOGGER.info("POOL CACHE HIT %s: %s sets", instance_name,
                            len(cached["candidates"]))
                return cached
        except (OSError, ValueError, KeyError):
            LOGGER.warning("Pool cache unreadable; rebuilding %s", path)
    project = load_instance(str(source))
    instance = as_instance(project, GAMMAS[0])
    real = sorted(instance.real_activity_ids)
    reach = transitive_closure(set(instance.activities), set(instance.arcs))
    comparable = {(min(i, j), max(i, j)) for i, j in reach if i != j}
    demands = {i: tuple(instance.activities[i].demand) for i in real}
    capacities = tuple(instance.capacities)
    candidates = []
    generation_seconds_by_size = {}
    counts_by_size = {}
    for size in (3, 4, 5):
        started = perf_counter()
        count = 0
        for group in combinations(real, size):
            if any((i, j) in comparable for i, j in combinations(group, 2)):
                continue
            totals = tuple(sum(demands[i][k] for i in group)
                           for k in range(instance.resource_count))
            overloaded = [k for k, total in enumerate(totals)
                          if total > capacities[k]]
            if not overloaded:
                continue
            if any(any(totals[k] - demands[i][k] > capacities[k]
                       for k in range(instance.resource_count)) for i in group):
                continue
            candidates.append(dict(activities=list(group), size=size,
                                   resource=overloaded[0]))
            count += 1
        generation_seconds_by_size[str(size)] = perf_counter() - started
        counts_by_size[str(size)] = count
        LOGGER.info("POOL %s size=%s count=%s time=%.3fs", instance_name,
                    size, count, generation_seconds_by_size[str(size)])
    payload = dict(version=POOL_VERSION, complete=True, instance=instance_name,
                   input_sha256=digest, counts_by_size=counts_by_size,
                   generation_seconds_by_size=generation_seconds_by_size,
                   candidates=candidates)
    write_json_atomic(path, payload)
    return payload


def first_certificate(instance, real, reachability, failed_resource):
    raw = maximum_weight_antichain(instance, real, reachability, failed_resource)
    if not is_antichain(raw, reachability):
        raise RuntimeError("SP1 returned a comparable activity set")
    if sum(instance.activities[i].demand[failed_resource] for i in raw) <= instance.capacities[failed_resource]:
        raise RuntimeError("SP1 returned a non-overloaded activity set")
    return set(raw), minimize(instance, raw, failed_resource, False)


def candidate_pool_counts(pool, reachability):
    """Count original MFS that survive the candidate's extra precedence arcs."""
    comparable = {(min(i, j), max(i, j)) for i, j in reachability if i != j}
    counts = Counter()
    for record in pool["candidates"]:
        group = record["activities"]
        if not any((i, j) in comparable for i, j in combinations(group, 2)):
            counts[str(record["size"])] += 1
    return dict(counts)


def witness_mfs(instance, witness, max_size):
    """All globally minimal overloaded subsets of this one antichain witness."""
    selected = []
    candidates_tested = 0
    activity_ids = sorted(witness)
    for size in range(3, min(max_size, len(activity_ids)) + 1):
        for group in combinations(activity_ids, size):
            candidates_tested += 1
            totals = tuple(sum(instance.activities[i].demand[k] for i in group)
                           for k in range(instance.resource_count))
            overloaded = [k for k, total in enumerate(totals)
                          if total > instance.capacities[k]]
            if not overloaded:
                continue
            if any(any(totals[k] - instance.activities[i].demand[k]
                       > instance.capacities[k] for k in range(instance.resource_count))
                   for i in group):
                continue
            selected.append((overloaded[0], group, "witness"))
    return selected, candidates_tested


def select_cuts(instance, real, check, policy, seen):
    """Use one witness only; never scan all original MFS for dynamic cuts."""
    started = perf_counter()
    reach = set(check.reachability)
    witness, fallback = first_certificate(instance, real, reach,
                                          int(check.failed_resource))
    selected = []
    stats = Counter()
    stats["witness_size"] = len(witness)
    if policy.startswith("witness"):
        found, stats["witness_subsets_tested"] = witness_mfs(
            instance, witness, MAX_SIZE[policy])
        stats["witness_mfs_found"] = len(found)
        for resource, group, source in found:
            if group in seen:
                stats["already_submitted"] += 1
            else:
                selected.append((resource, group, source))
    if not selected:
        selected = [(int(check.failed_resource), fallback, "fallback")]
        stats["fallback_callbacks"] = 1
    stats["selection_seconds"] = perf_counter() - started
    return selected, stats


def terms_for_group(sigma, group):
    return [sigma[a, b] for q, i in enumerate(group)
            for j in group[q + 1:]
            for a, b in ((i, j), (j, i)) if (a, b) in sigma]


def finite_or_none(value):
    value = float(value)
    return value if math.isfinite(value) else None


def run_one(instance, sgs_arcs, ub, prep, policy, seed, limit, pool, code_sha256):
    run_id = (f"{instance.name}_g{instance.gamma}_{policy}_s{seed}"
              f"_t{int(limit)}_v{RUN_VERSION}")
    folder = RUNS / run_id
    result_file = folder / "result.json"
    if result_file.exists():
        try:
            previous = json.loads(result_file.read_text(encoding="utf-8"))
            if (previous.get("run_version") == RUN_VERSION
                    and previous.get("pool_sha256") == pool["input_sha256"]
                    and previous.get("code_sha256") == code_sha256
                    and previous.get("gurobi_version") == list(gp.gurobi.version())
                    and previous.get("status") in (GRB.OPTIMAL, GRB.TIME_LIMIT)
                    and previous.get("callback_error") is None
                    and previous.get("mip_start_accepted") is True):
                LOGGER.info("SKIP completed %s", run_id)
                return previous
        except (OSError, ValueError):
            LOGGER.warning("Incomplete result detected; rerunning %s", run_id)
    folder.mkdir(parents=True, exist_ok=True)
    model, sigma, _, meta = build_cor(instance, sgs_arcs, ub, "mfs_min1")
    model.Params.Threads = 4
    model.Params.Seed = seed
    model.Params.TimeLimit = limit
    model.Params.LazyConstraints = 1
    model.Params.OutputFlag = 1
    model.Params.LogToConsole = 0
    static_started = perf_counter()
    static_rows = 0
    static_nnz = 0
    seen = set()
    if policy == "static34":
        for record in pool["candidates"]:
            if record["size"] > 4:
                break
            group = tuple(record["activities"])
            terms = terms_for_group(sigma, group)
            if not terms:
                raise RuntimeError(f"Static MFS {group} has no ordering variable")
            model.addConstr(gp.quicksum(terms) >= 1,
                            name=f"static_mfs_{static_rows}")
            seen.add(group)
            static_rows += 1
            static_nnz += len(terms)
    model.update()
    static_build_seconds = perf_counter() - static_started
    with tempfile.TemporaryDirectory(prefix="cor_mfs_params_") as temp_dir:
        parameters_file = Path(temp_dir) / "parameters.prm"
        model.write(str(parameters_file))
        shutil.copy2(parameters_file, folder / "parameters.prm")
    initial_nnz = int(model.NumNZs)
    initial_constraints = int(model.NumConstrs)
    initial_vars = int(model.NumVars)
    binary_vars = int(model.NumBinVars)
    integer_vars = int(model.NumIntVars)
    continuous_vars = initial_vars - binary_vars - integer_vars
    lp_started = perf_counter()
    relaxation = model.relax()
    relaxation.Params.OutputFlag = 0
    relaxation.Params.Threads = 4
    relaxation.optimize()
    root_lp_seconds = perf_counter() - lp_started
    root_lp_status = int(relaxation.Status)
    root_lp = (float(relaxation.ObjVal)
               if relaxation.Status == GRB.OPTIMAL else None)
    root_lp_iterations = float(relaxation.IterCount)
    relaxation.dispose()
    real = set(instance.real_activity_ids)
    counts = Counter()
    callback_error = None
    event_file = (folder / "callbacks.jsonl").open("w", encoding="utf-8")
    cut_file = (folder / "cuts.jsonl").open("w", encoding="utf-8")
    progress_file = (folder / "progress.jsonl").open("w", encoding="utf-8")
    last_progress_second = -2.0
    root_search_bound = None
    root_callback_events = 0
    first_resource_feasible_seconds = None

    def callback(m, where):
        nonlocal callback_error, last_progress_second, root_search_bound
        nonlocal root_callback_events, first_resource_feasible_seconds
        if where == GRB.Callback.MIPNODE:
            if m.cbGet(GRB.Callback.MIPNODE_NODCNT) < 0.5:
                root_callback_events += 1
                root_search_bound = finite_or_none(
                    m.cbGet(GRB.Callback.MIPNODE_OBJBND))
            return
        if where == GRB.Callback.MIP:
            elapsed = float(m.cbGet(GRB.Callback.RUNTIME))
            if elapsed - last_progress_second >= 2.0:
                last_progress_second = elapsed
                progress_file.write(json.dumps(dict(
                    solver_seconds=elapsed,
                    incumbent=finite_or_none(m.cbGet(GRB.Callback.MIP_OBJBST)),
                    best_bound=finite_or_none(m.cbGet(GRB.Callback.MIP_OBJBND)),
                    nodes=float(m.cbGet(GRB.Callback.MIP_NODCNT)),
                    open_nodes=float(m.cbGet(GRB.Callback.MIP_NODLFT)),
                    solutions=int(m.cbGet(GRB.Callback.MIP_SOLCNT)),
                    cuts_submitted=counts["cuts_submitted"]),
                    ensure_ascii=False) + "\n")
            return
        if where != GRB.Callback.MIPSOL:
            return
        try:
            counts["mipsol_calls"] += 1
            call = counts["mipsol_calls"]
            active_arcs = {(i, j) for (i, j), var in sigma.items()
                           if m.cbGetSolution(var) > 0.5}
            check = check_resource_flow(instance, real, active_arcs)
            counts["resource_checks"] += 1
            counts["resource_seconds"] += check.seconds
            event = dict(call=call, node=float(m.cbGet(GRB.Callback.MIPSOL_NODCNT)),
                         solver_seconds=float(m.cbGet(GRB.Callback.RUNTIME)),
                         objective=float(m.cbGet(GRB.Callback.MIPSOL_OBJ)),
                         resource_feasible=check.feasible,
                         sp1_seconds=check.seconds,
                         active_arcs=len(active_arcs),
                         surviving_original_mfs=candidate_pool_counts(
                             pool, check.reachability))
            if check.feasible and first_resource_feasible_seconds is None:
                first_resource_feasible_seconds = event["solver_seconds"]
            if not check.feasible:
                counts["infeasible_callbacks"] += 1
                selected, stats = select_cuts(instance, real, check, policy, seen)
                counts.update({k: v for k, v in stats.items() if k != "witness_size"})
                counts["witness_size_sum"] += stats["witness_size"]
                counts["max_witness_size"] = max(
                    counts["max_witness_size"], stats["witness_size"])
                sizes = Counter()
                for resource, group, source in selected:
                    terms = terms_for_group(sigma, group)
                    if not terms:
                        raise RuntimeError(f"MFS {group} has no active ordering terms")
                    m.cbLazy(gp.quicksum(terms) >= 1)
                    if group in seen:
                        counts["repeat_submissions"] += 1
                    else:
                        seen.add(group)
                    counts["cuts_submitted"] += 1
                    counts["cut_nonzeros"] += len(terms)
                    sizes[len(group)] += 1
                    counts[f"size_{len(group)}_cuts"] += 1
                    cut_file.write(json.dumps(dict(call=call, resource=resource,
                        activities=group, size=len(group), nnz=len(terms),
                        source=source), ensure_ascii=False) + "\n")
                counts["max_cuts_one_callback"] = max(
                    counts["max_cuts_one_callback"], len(selected))
                event.update(cuts_added=len(selected), cut_sizes=dict(sizes),
                             witness_size=stats["witness_size"],
                             witness_subsets_tested=stats["witness_subsets_tested"],
                             witness_mfs_found=stats["witness_mfs_found"],
                             already_submitted=stats["already_submitted"],
                             selection_seconds=stats["selection_seconds"],
                             fallback=bool(stats["fallback_callbacks"]))
            event_file.write(json.dumps(event, ensure_ascii=False) + "\n")
        except Exception as exc:
            callback_error = f"{type(exc).__name__}: {exc}"
            m.terminate()

    LOGGER.info("START %s SGS_UB=%s", run_id, ub)
    started = perf_counter()
    try:
        with tempfile.TemporaryDirectory(prefix="cor_mfs_size_log_") as temp_dir:
            native_log = Path(temp_dir) / "gurobi.log"
            model.Params.LogFile = str(native_log)
            try:
                model.optimize(callback)
                status = int(model.Status)
                objective = float(model.ObjVal) if model.SolCount else None
                best_bound = float(model.ObjBound)
                gap = float(model.MIPGap) if model.SolCount else None
                solver_seconds = float(model.Runtime)
                nodes = float(model.NodeCount)
                simplex_iterations = float(model.IterCount)
                barrier_iterations = float(model.BarIterCount)
                solution_count = int(model.SolCount)
            finally:
                model.dispose()
            if native_log.exists():
                shutil.copy2(native_log, folder / "gurobi.log")
    finally:
        event_file.close()
        cut_file.close()
        progress_file.close()
    wall_seconds = perf_counter() - started
    log_text = (folder / "gurobi.log").read_text(encoding="utf-8", errors="replace")
    mip_start_accepted = ("User MIP start produced solution" in log_text
                          or "Loaded user MIP start with objective" in log_text)
    pool_seconds_equivalent = sum(pool["generation_seconds_by_size"][str(size)]
                                  for size in (3, 4, 5) if size <= MAX_SIZE[policy])
    result = dict(run_id=run_id, run_version=RUN_VERSION,
                  pool_sha256=pool["input_sha256"], code_sha256=code_sha256,
                  gurobi_version=list(gp.gurobi.version()),
                  data_sha256=pool["input_sha256"],
                  python_version=sys.version.split()[0],
                  platform=platform.platform(),
                  instance=instance.name,
                  gamma=instance.gamma, policy=policy, max_size=MAX_SIZE[policy],
                  seed=seed, threads=4, time_limit=limit,
                  status=status, objective=objective, best_bound=best_bound,
                  gap=gap, solver_seconds=solver_seconds,
                  wall_seconds=wall_seconds, nodes=nodes,
                  simplex_iterations=simplex_iterations,
                  barrier_iterations=barrier_iterations,
                  solution_count=solution_count,
                  build_seconds=meta["build_seconds"] + static_build_seconds,
                  base_build_seconds=meta["build_seconds"],
                  static_build_seconds=static_build_seconds,
                  root_lp=root_lp, root_lp_status=root_lp_status,
                  root_lp_seconds=root_lp_seconds,
                  root_lp_iterations=root_lp_iterations,
                  root_lp_gap_to_sgs=((ub - root_lp) / max(abs(ub), 1.0)
                                      if root_lp is not None else None),
                  root_search_bound=root_search_bound,
                  root_callback_events=root_callback_events,
                  first_resource_feasible_seconds=first_resource_feasible_seconds,
                  preparation_seconds=prep["preparation_seconds"],
                  own_sgs_seconds=prep["own_sgs_seconds"], own_sgs_ub=ub,
                  pool_precompute_seconds_equivalent=pool_seconds_equivalent,
                  full_algorithm_seconds_equivalent=(prep["preparation_seconds"]
                      + pool_seconds_equivalent + meta["build_seconds"]
                      + static_build_seconds + wall_seconds),
                  diagnostic_root_lp_seconds=root_lp_seconds,
                  pool_size_3=pool["counts_by_size"]["3"],
                  pool_size_4=pool["counts_by_size"]["4"],
                  pool_size_5=pool["counts_by_size"]["5"],
                  initial_variables=initial_vars,
                  initial_binary_variables=binary_vars,
                  initial_integer_variables=integer_vars,
                  initial_continuous_variables=continuous_vars,
                  initial_constraints=initial_constraints,
                  initial_nonzeros=initial_nnz,
                  static_mfs_rows=static_rows,
                  static_mfs_nonzeros=static_nnz,
                  unique_cuts=len(seen),
                  unique_dynamic_cuts=len(seen) - static_rows,
                  mip_start_accepted=mip_start_accepted,
                  callback_error=callback_error, **dict(counts))
    write_json_atomic(result_file, result)
    LOGGER.info("DONE %s status=%s UB=%s LB=%.3f time=%.3fs checks=%s cuts=%s",
                run_id, status, objective, best_bound, solver_seconds,
                counts["resource_checks"], counts["cuts_submitted"])
    if callback_error:
        raise RuntimeError(f"Callback error in {run_id}: {callback_error}")
    if not mip_start_accepted:
        raise RuntimeError(f"MIP start rejected in {run_id}; inspect gurobi.log")
    return result


def summarize():
    current_code = code_fingerprint()
    fields = ("instance", "gamma", "policy", "max_size", "seed", "status",
              "objective", "best_bound", "gap", "solver_seconds", "wall_seconds",
              "build_seconds", "base_build_seconds", "static_build_seconds",
              "root_lp", "root_lp_status", "root_lp_seconds",
              "root_lp_iterations", "root_lp_gap_to_sgs",
              "root_search_bound", "root_callback_events",
              "first_resource_feasible_seconds",
              "preparation_seconds", "own_sgs_seconds",
              "pool_precompute_seconds_equivalent", "full_algorithm_seconds_equivalent",
              "diagnostic_root_lp_seconds",
              "nodes", "simplex_iterations", "barrier_iterations",
              "solution_count", "mipsol_calls", "resource_checks", "infeasible_callbacks",
              "resource_seconds", "selection_seconds", "cuts_submitted", "unique_cuts",
              "unique_dynamic_cuts", "static_mfs_rows", "static_mfs_nonzeros",
              "size_3_cuts", "size_4_cuts", "size_5_cuts", "size_6_cuts",
              "cut_nonzeros", "max_cuts_one_callback", "witness_size_sum",
              "max_witness_size",
              "witness_subsets_tested", "witness_mfs_found",
              "already_submitted", "fallback_callbacks", "repeat_submissions",
              "pool_size_3", "pool_size_4", "pool_size_5",
              "initial_variables", "initial_binary_variables",
              "initial_integer_variables", "initial_continuous_variables",
              "initial_constraints", "initial_nonzeros",
              "own_sgs_ub", "mip_start_accepted", "callback_error")
    rows = []
    for file in sorted(RUNS.glob("*/result.json")):
        try:
            row = json.loads(file.read_text(encoding="utf-8"))
            if (row.get("run_version") == RUN_VERSION
                    and row.get("code_sha256") == current_code
                    and row.get("time_limit") == 600
                    and row.get("instance") in INSTANCES
                    and row.get("policy") in POLICIES
                    and row.get("seed") in SEEDS):
                rows.append(row)
        except (OSError, ValueError):
            LOGGER.warning("Ignoring incomplete %s", file)
    with (HERE / "summary.csv").open("w", newline="", encoding="utf-8-sig") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    LOGGER.info("SUMMARY %s completed runs", len(rows))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--pool-only", action="store_true")
    parser.add_argument("--limit", type=float, default=600.0)
    parser.add_argument("--seeds", type=int, nargs="+", default=SEEDS)
    parser.add_argument("--worker-id", type=int, choices=(1, 2),
                        help="Run half of the fixed instance list; launcher uses two workers")
    parser.add_argument("--smoke", action="store_true",
                        help="One instance/Gamma/seed/policy, max 5 seconds")
    parser.add_argument("--smoke-policy", choices=POLICIES,
                        default="witness34")
    args = parser.parse_args()
    if gp.gurobi.version()[0] != 10:
        raise RuntimeError(f"Gurobi 10.x required; found {gp.gurobi.version()}")
    if args.limit <= 0 or not args.seeds:
        raise ValueError("positive time limit and at least one seed required")
    for instance_name in INSTANCES:
        if not (DATA / f"{instance_name}.sm").exists():
            raise FileNotFoundError(DATA / f"{instance_name}.sm")
    if args.check:
        print("Ready: Gurobi", gp.gurobi.version(), "data", DATA)
        print("Cases", INSTANCES, "Gamma", GAMMAS, "policies", POLICIES,
              "seeds", args.seeds, "worker", args.worker_id,
              "total MIPs", len(INSTANCES)*len(GAMMAS)*len(POLICIES)*len(args.seeds))
        return
    RUNS.mkdir(parents=True, exist_ok=True)
    POOLS.mkdir(parents=True, exist_ok=True)
    code_sha256 = code_fingerprint()
    driver_log = HERE / (f"driver_worker_{args.worker_id}.log"
                         if args.worker_id else "driver.log")
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s",
                        handlers=[logging.StreamHandler(sys.stdout),
                                  logging.FileHandler(driver_log, encoding="utf-8")])
    selected = (INSTANCES[args.worker_id - 1::2]
                if args.worker_id else INSTANCES)
    cases = ((selected[0], GAMMAS[0]),) if args.smoke else (
        (name, gamma) for name in selected for gamma in GAMMAS)
    LOGGER.info("Cardinality sweep: up to %s MIPs, 4 threads each, sequential, TimeLimit %.1fs",
                1 if args.smoke else len(selected)*len(GAMMAS)*len(POLICIES)*len(args.seeds),
                min(args.limit, 5) if args.smoke else args.limit)
    try:
        for case_index, (instance_name, gamma) in enumerate(cases):
            pool = make_pool(instance_name)
            if args.pool_only:
                continue
            instance, arcs, ub, prep = prepare_case(instance_name, gamma)
            seeds = args.seeds[:1] if args.smoke else args.seeds
            for seed_index, seed in enumerate(seeds):
                order = ((args.smoke_policy,) if args.smoke else
                         (POLICIES if case_index % 2 == 0 else POLICIES[::-1]))
                for policy in order:
                    if policy == "witness345" and pool["counts_by_size"]["5"] == 0:
                        LOGGER.info("SKIP redundant witness345: %s has no size-5 MFS", instance_name)
                        continue
                    run_one(instance, arcs, ub, prep, policy, seed,
                            min(args.limit, 5) if args.smoke else args.limit,
                            pool, code_sha256)
                    if not args.worker_id:
                        summarize()
    finally:
        if not args.worker_id:
            summarize()
    LOGGER.info("Finished. Send summary.csv, pools and relevant runs for analysis.")


if __name__ == "__main__":
    main()
