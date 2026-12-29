"""Paired local J30 sweep for maximum MFS cuts per integer callback.

All five caps use the same strengthened master and the same certified own SGS.
The cap is an upper bound: logs report how many distinct MFS were found and added.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import json
import logging
from pathlib import Path
import shutil
from statistics import median
import sys
import tempfile
from time import perf_counter

import gurobipy as gp
from gurobipy import GRB


HERE = Path(__file__).resolve().parent
PILOT = HERE.parent / "pilot_j30_g5_g10"
sys.path.insert(0, str(PILOT))

from run_pilot import DATA, as_instance, build_cor, load_instance, path_labels  # noqa: E402
from br_rcpsp_as.algorithms.graph import transitive_closure  # noqa: E402
from br_rcpsp_as.algorithms.mfs import is_antichain, maximum_weight_antichain  # noqa: E402
from br_rcpsp_as.algorithms.resource_flow import check_resource_flow  # noqa: E402
from br_rcpsp_as.algorithms.sparsify import construct_pairs  # noqa: E402
from br_rcpsp_as.algorithms.warm_start import certified_warm_start  # noqa: E402


INSTANCES = ("j301_9", "j3013_2")
GAMMAS = (5, 10)
CAPS = (1, 4, 16, 256, 1024)
DEFAULT_SEEDS = (11, 23, 37)
RUNS = HERE / "runs"
LOGGER = logging.getLogger("mfs_cap_sweep")


def prepare_case(instance_name: str, gamma: int):
    started = perf_counter()
    project = load_instance(str(DATA / f"{instance_name}.sm"))
    instance = as_instance(project, gamma)
    pairs = construct_pairs(instance, sparse=False)
    own_sgs = certified_warm_start(instance, pairs, time_limit=5.0)
    if own_sgs is None:
        raise RuntimeError(f"own certified SGS failed on {instance_name}, Gamma={gamma}")
    active = set(instance.activities)
    arcs = transitive_closure(active, set(instance.arcs) | set(own_sgs.extension_arcs))
    check = check_resource_flow(instance, set(instance.real_activity_ids), arcs)
    if not check.feasible:
        raise RuntimeError("own SGS resource-flow certificate failed")
    labels = path_labels(instance, arcs)
    incumbent = labels[instance.sink, gamma]
    if abs(incumbent - own_sgs.robust_value) > 1e-6:
        raise RuntimeError(f"own SGS objective mismatch: {incumbent} vs {own_sgs.robust_value}")
    return instance, arcs, incumbent, dict(
        own_sgs_seconds=own_sgs.seconds,
        preparation_seconds=perf_counter() - started,
        own_sgs_ub=incumbent,
        own_sgs_arc_count=len(arcs),
    )


def minimize(instance, raw: set[int], resource: int, reverse: bool) -> tuple[int, ...]:
    chosen = set(raw)
    cap = instance.capacities[resource]
    demand = sum(instance.activities[i].demand[resource] for i in chosen)
    order = sorted(chosen, key=lambda i: (instance.activities[i].demand[resource], i),
                   reverse=reverse)
    for i in order:
        weight = instance.activities[i].demand[resource]
        if demand - weight > cap:
            chosen.remove(i)
            demand -= weight
    if demand <= cap or any(demand - instance.activities[i].demand[resource] > cap
                            for i in chosen):
        raise RuntimeError("MFS minimalization certificate failed")
    return tuple(sorted(chosen))


def antichains_of_size(activities: list[int], size: int,
                       reachability: set[tuple[int, int]]):
    """Enumerate only incomparable subsets, with deterministic activity order."""
    def visit(prefix: tuple[int, ...], tail: list[int]):
        if len(prefix) == size:
            yield prefix
            return
        if len(prefix) + len(tail) < size:
            return
        for position, i in enumerate(tail):
            remaining = [j for j in tail[position + 1:]
                         if (i, j) not in reachability and (j, i) not in reachability]
            if len(prefix) + 1 + len(remaining) >= size:
                yield from visit(prefix + (i,), remaining)

    yield from visit((), activities)


def find_mfs_pool(instance, selected: set[int], reachability: set[tuple[int, int]],
                  failed_resource: int, cap: int, globally_seen: set[tuple[int, ...]],
                  seconds_budget: float, max_enumerated_subsets: int):
    """Original first MFS, followed by deterministic size-first MFS enumeration."""
    started = perf_counter()
    resources = [failed_resource] + [k for k in range(instance.resource_count)
                                     if k != failed_resource]
    proposals: dict[tuple[int, ...], int] = {}
    chosen: dict[tuple[int, ...], int] = {}
    duplicates = dominated = globally_duplicate = enumerated = 0
    timed_out = hit_subset_cap = exhausted = False

    def offer(resource, mfs):
        nonlocal duplicates, dominated, globally_duplicate
        if mfs in proposals:
            duplicates += 1
            return
        proposals[mfs] = resource
        if mfs in globally_seen:
            globally_duplicate += 1
            return
        if any(set(old).issubset(mfs) for old in chosen):
            dominated += 1
            return
        for old in list(chosen):
            if set(mfs).issubset(old):
                del chosen[old]
                dominated += 1
        chosen[mfs] = resource

    raw = maximum_weight_antichain(instance, selected, reachability, failed_resource)
    total = sum(instance.activities[i].demand[failed_resource] for i in raw)
    if total <= instance.capacities[failed_resource] or not is_antichain(raw, reachability):
        raise RuntimeError("infeasible SP1 produced no overloaded antichain")
    first_certificate = (failed_resource, minimize(instance, raw, failed_resource, False))
    offer(*first_certificate)
    if len(chosen) < cap:
        offer(failed_resource, minimize(instance, raw, failed_resource, True))

    stop = False
    if len(chosen) < cap:
        for size in range(3, len(selected) + 1):
            for resource in resources:
                capacity = instance.capacities[resource]
                positive = sorted(i for i in selected
                                  if instance.activities[i].demand[resource] > 0)
                if len(positive) < size:
                    continue
                for group in antichains_of_size(positive, size, reachability):
                    enumerated += 1
                    if enumerated >= max_enumerated_subsets:
                        hit_subset_cap = True
                        stop = True
                        break
                    if enumerated % 256 == 0 and perf_counter() - started >= seconds_budget:
                        timed_out = True
                        stop = True
                        break
                    demand = sum(instance.activities[i].demand[resource] for i in group)
                    if demand <= capacity or any(
                        demand - instance.activities[i].demand[resource] > capacity
                        for i in group
                    ):
                        continue
                    offer(resource, group)
                    if len(chosen) >= cap:
                        stop = True
                        break
                if stop:
                    break
            if stop:
                break
        if not stop:
            exhausted = True
    cuts = [(resource, activities) for activities, resource in chosen.items()]
    fallback_repeat = False
    if not cuts:
        cuts = [first_certificate]
        fallback_repeat = first_certificate[1] in globally_seen
    metrics = dict(maxflow_calls=1, enumerated_subsets=enumerated,
                   proposals=len(proposals),
                   duplicate_proposals=duplicates, globally_duplicate=globally_duplicate,
                   dominated_proposals=dominated, cuts_found=len(cuts),
                   exhausted_candidates=exhausted, timed_out=timed_out,
                   hit_subset_cap=hit_subset_cap, fallback_repeat=fallback_repeat,
                   separation_seconds=perf_counter() - started)
    return cuts, metrics


def run_one(instance, arcs, incumbent, prep, cap: int, seed: int,
            time_limit: float, separation_seconds: float, max_enumerated_subsets: int):
    run_id = (f"{instance.name}_g{instance.gamma}_k{cap}_s{seed}"
              f"_t{int(time_limit)}_b{int(separation_seconds)}_e{max_enumerated_subsets}")
    run_dir = RUNS / run_id
    result_path = run_dir / "result.json"
    if result_path.exists():
        previous = json.loads(result_path.read_text(encoding="utf-8"))
        if (previous.get("callback_error") is None
                and previous.get("status") is not None
                and previous.get("mip_start_accepted") is True):
            LOGGER.info("SKIP completed %s", run_id)
            return previous
    run_dir.mkdir(parents=True, exist_ok=True)
    model, sigma, eta, meta = build_cor(instance, arcs, incumbent, "mfs_min1")
    model.Params.Threads = 4
    model.Params.Seed = seed
    model.Params.TimeLimit = time_limit
    model.Params.LazyConstraints = 1
    model.Params.OutputFlag = 1
    model.Params.LogToConsole = 0
    model.update()
    initial_nnz = int(model.NumNZs)
    all_real = set(instance.real_activity_ids)
    seen_mfs: set[tuple[int, ...]] = set()
    counts = Counter()
    callback_error = None
    root_node_bound = None
    event_file = (run_dir / "callbacks.jsonl").open("w", encoding="utf-8")
    cut_file = (run_dir / "cuts.jsonl").open("w", encoding="utf-8")

    def callback(m, where):
        nonlocal callback_error, root_node_bound
        try:
            if where == GRB.Callback.MIPNODE:
                if m.cbGet(GRB.Callback.MIPNODE_NODCNT) < 0.5:
                    root_node_bound = m.cbGet(GRB.Callback.MIPNODE_OBJBND)
                return
            if where != GRB.Callback.MIPSOL:
                return
            counts["mipsol_calls"] += 1
            call_id = counts["mipsol_calls"]
            node = float(m.cbGet(GRB.Callback.MIPSOL_NODCNT))
            solver_elapsed = float(m.cbGet(GRB.Callback.RUNTIME))
            objective = float(m.cbGet(GRB.Callback.MIPSOL_OBJ))
            chosen_arcs = {(i, j) for (i, j), var in sigma.items()
                           if m.cbGetSolution(var) > 0.5}
            check = check_resource_flow(instance, all_real, chosen_arcs)
            counts["resource_checks"] += 1
            counts["resource_seconds"] += check.seconds
            event = dict(call=call_id, node=node, solver_seconds=solver_elapsed,
                         objective=objective, resource_feasible=check.feasible,
                         sp1_seconds=check.seconds, failed_resource=check.failed_resource,
                         cap=cap)
            if not check.feasible:
                counts["infeasible_callbacks"] += 1
                cuts, metrics = find_mfs_pool(
                    instance, all_real, set(check.reachability),
                    int(check.failed_resource), cap, seen_mfs,
                    separation_seconds, max_enumerated_subsets)
                event.update(metrics)
                counts["separation_seconds"] += metrics["separation_seconds"]
                counts["maxflow_calls"] += metrics["maxflow_calls"]
                counts["enumerated_subsets"] += metrics["enumerated_subsets"]
                counts["proposals"] += metrics["proposals"]
                counts["duplicate_proposals"] += metrics["duplicate_proposals"]
                counts["globally_duplicate"] += metrics["globally_duplicate"]
                counts["dominated_proposals"] += metrics["dominated_proposals"]
                counts["timed_out_callbacks"] += int(metrics["timed_out"])
                counts["subset_capped_callbacks"] += int(metrics["hit_subset_cap"])
                counts["exhausted_callbacks"] += int(metrics["exhausted_candidates"])
                counts["fallback_repeats"] += int(metrics["fallback_repeat"])
                sizes = Counter()
                call_nnz = 0
                for resource, activities in cuts:
                    terms = [sigma[a, b]
                             for index, i in enumerate(activities)
                             for j in activities[index + 1:]
                             for a, b in ((i, j), (j, i)) if (a, b) in sigma]
                    if not terms:
                        raise RuntimeError(f"MFS {activities} has no active ordering terms")
                    m.cbLazy(gp.quicksum(terms) >= 1)
                    seen_mfs.add(activities)
                    sizes[len(activities)] += 1
                    counts["mfs_cuts_added"] += 1
                    counts["mfs_cut_nnz"] += len(terms)
                    call_nnz += len(terms)
                    cut_file.write(json.dumps(dict(call=call_id, resource=resource,
                                                   activities=activities, size=len(activities),
                                                   nnz=len(terms)), ensure_ascii=False) + "\n")
                event["cuts_added"] = len(cuts)
                event["cut_sizes"] = dict(sorted(sizes.items()))
                event["cut_nnz"] = call_nnz
                counts["max_cuts_one_callback"] = max(counts["max_cuts_one_callback"], len(cuts))
                counts["callbacks_reaching_cap"] += int(len(cuts) >= cap)
            event_file.write(json.dumps(event, ensure_ascii=False) + "\n")
            event_file.flush()
            cut_file.flush()
        except Exception as exc:
            callback_error = f"{type(exc).__name__}: {exc}"
            m.terminate()

    LOGGER.info("START %s | UB=%s | cap=%s | seed=%s", run_id, incumbent, cap, seed)
    started = perf_counter()
    try:
        with tempfile.TemporaryDirectory(prefix="cor_mfs_log_") as temp_dir:
            native_log = Path(temp_dir) / "gurobi.log"
            model.Params.LogFile = str(native_log)
            try:
                model.optimize(callback)
                solver_seconds = float(model.Runtime)
                status = int(model.Status)
                objective = float(model.ObjVal) if model.SolCount else None
                best_bound = float(model.ObjBound)
                gap = float(model.MIPGap) if model.SolCount else None
                nodes = float(model.NodeCount)
            finally:
                model.dispose()  # Closes Gurobi's native log handle on Windows.
            if native_log.exists():
                shutil.copy2(native_log, run_dir / "gurobi.log")
    finally:
        event_file.close()
        cut_file.close()
    log_text = (run_dir / "gurobi.log").read_text(encoding="utf-8", errors="replace")
    optimize_wall_seconds = perf_counter() - started
    result = dict(run_id=run_id, instance=instance.name, gamma=instance.gamma,
                  cap=cap, seed=seed, threads=4, time_limit=time_limit,
                  separation_budget_seconds=separation_seconds,
                  max_enumerated_subsets_per_callback=max_enumerated_subsets,
                  status=status, objective=objective,
                  best_bound=best_bound, gap=gap,
                  nodes=nodes, solver_seconds=solver_seconds,
                  wall_seconds=optimize_wall_seconds,
                  build_seconds=meta["build_seconds"],
                  full_algorithm_seconds=(prep["preparation_seconds"]
                                          + meta["build_seconds"] + optimize_wall_seconds),
                  initial_variables=meta["variables"],
                  initial_binary_variables=meta["binary_vars"],
                  initial_constraints=meta["constraints"],
                  initial_nonzeros=initial_nnz,
                  root_node_bound_snapshot=root_node_bound,
                  mip_start_accepted=("User MIP start produced solution" in log_text
                                      or "Loaded user MIP start with objective" in log_text),
                  unique_mfs=len(seen_mfs),
                  callback_error=callback_error, **prep, **dict(counts))
    result_path.write_text(json.dumps(result, ensure_ascii=False, indent=2),
                           encoding="utf-8")
    LOGGER.info("DONE %s | status=%s time=%.3fs nodes=%s checks=%s cuts=%s unique=%s subsets=%s sep=%.3fs%s",
                run_id, result["status"], result["solver_seconds"], result["nodes"],
                result.get("resource_checks", 0), result.get("mfs_cuts_added", 0),
                result["unique_mfs"], result.get("enumerated_subsets", 0),
                result.get("separation_seconds", 0.0),
                " ERROR=" + callback_error if callback_error else "")
    if callback_error:
        raise RuntimeError(f"callback failed in {run_id}: {callback_error}")
    if not result["mip_start_accepted"]:
        raise RuntimeError(f"own SGS MIP start was not accepted in {run_id}; inspect gurobi.log")
    return result


def write_summary():
    rows = []
    for path in sorted(RUNS.glob("*/result.json")):
        row = json.loads(path.read_text(encoding="utf-8"))
        rows.append(row)
    fields = ("instance", "gamma", "cap", "seed", "status", "objective", "best_bound",
              "gap", "solver_seconds", "wall_seconds", "build_seconds", "full_algorithm_seconds",
              "own_sgs_seconds", "preparation_seconds",
              "own_sgs_ub", "nodes", "mipsol_calls", "resource_checks", "mfs_cuts_added",
              "unique_mfs", "mfs_cut_nnz", "infeasible_callbacks", "max_cuts_one_callback",
              "callbacks_reaching_cap", "maxflow_calls", "enumerated_subsets", "proposals",
              "duplicate_proposals", "globally_duplicate", "dominated_proposals",
              "timed_out_callbacks", "subset_capped_callbacks", "exhausted_callbacks", "fallback_repeats",
              "resource_seconds", "separation_seconds", "mip_start_accepted",
              "initial_variables", "initial_binary_variables", "initial_constraints",
              "initial_nonzeros", "root_node_bound_snapshot", "callback_error")
    with (HERE / "summary.csv").open("w", newline="", encoding="utf-8-sig") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)
    grouped = defaultdict(list)
    for row in rows:
        grouped[row["instance"], row["gamma"], row["cap"]].append(row)
    grouped_fields = ("instance", "gamma", "cap", "repeats", "proved_optimal",
                      "median_solver_seconds", "median_full_algorithm_seconds",
                      "median_mfs_cuts_added", "median_separation_seconds",
                      "median_resource_checks", "median_nodes",
                      "total_exhausted_callbacks", "total_timed_out_callbacks",
                      "total_subset_capped_callbacks")
    with (HERE / "summary_by_cap.csv").open("w", newline="", encoding="utf-8-sig") as stream:
        writer = csv.DictWriter(stream, fieldnames=grouped_fields)
        writer.writeheader()
        for key, group in sorted(grouped.items()):
            def med(field):
                return median(float(row.get(field, 0)) for row in group)

            writer.writerow(dict(instance=key[0], gamma=key[1], cap=key[2],
                                 repeats=len(group),
                                 proved_optimal=sum(row["status"] == GRB.OPTIMAL for row in group),
                                 median_solver_seconds=med("solver_seconds"),
                                 median_full_algorithm_seconds=med("full_algorithm_seconds"),
                                 median_mfs_cuts_added=med("mfs_cuts_added"),
                                 median_separation_seconds=med("separation_seconds"),
                                 median_resource_checks=med("resource_checks"),
                                 median_nodes=med("nodes"),
                                 total_exhausted_callbacks=sum(row.get("exhausted_callbacks", 0)
                                                               for row in group),
                                 total_timed_out_callbacks=sum(row.get("timed_out_callbacks", 0)
                                                               for row in group),
                                 total_subset_capped_callbacks=sum(row.get("subset_capped_callbacks", 0)
                                                                  for row in group)))
    LOGGER.info("Wrote summary.csv with %s completed records", len(rows))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--smoke", action="store_true",
                        help="Run only first chosen instance, Gamma 5, one cap, first seed, 10 seconds")
    parser.add_argument("--smoke-cap", type=int, default=1, choices=CAPS)
    parser.add_argument("--smoke-instance", default=INSTANCES[0], choices=INSTANCES)
    parser.add_argument("--smoke-gamma", type=int, default=GAMMAS[0], choices=GAMMAS)
    parser.add_argument("--limit", type=float, default=120.0)
    parser.add_argument("--separation-seconds", type=float, default=10.0)
    parser.add_argument("--max-enumerated-subsets", type=int, default=2_000_000)
    parser.add_argument("--seeds", type=int, nargs="+", default=DEFAULT_SEEDS)
    args = parser.parse_args()
    if gp.gurobi.version()[0] != 10:
        raise RuntimeError(f"Gurobi 10.x required; found {gp.gurobi.version()}")
    if args.limit <= 0 or args.separation_seconds <= 0 or args.max_enumerated_subsets <= 0:
        raise ValueError("time and enumeration budgets must be positive")
    for instance_name in INSTANCES:
        if not (DATA / f"{instance_name}.sm").exists():
            raise FileNotFoundError(DATA / f"{instance_name}.sm")
    HERE.mkdir(parents=True, exist_ok=True)
    RUNS.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s",
                        handlers=[logging.StreamHandler(sys.stdout),
                                  logging.FileHandler(HERE / "driver.log", encoding="utf-8")])
    LOGGER.info("Gurobi %s | data %s | instances %s | Gamma %s | caps %s | seeds %s",
                gp.gurobi.version(), DATA, INSTANCES, GAMMAS, CAPS, args.seeds)
    if args.check:
        for instance_name in INSTANCES:
            for gamma in GAMMAS:
                _, _, _, meta = prepare_case(instance_name, gamma)
                LOGGER.info("CHECK %s Gamma=%s own SGS UB=%s, prep %.3fs",
                            instance_name, gamma, meta["own_sgs_ub"], meta["preparation_seconds"])
        LOGGER.info("Ready. No MIP optimization started.")
        return
    cases = ((args.smoke_instance, args.smoke_gamma),) if args.smoke else ((i, g) for i in INSTANCES for g in GAMMAS)
    total = (1 if args.smoke else len(INSTANCES) * len(GAMMAS) * len(CAPS) * len(args.seeds))
    LOGGER.info("Scheduled %s runs | time limit %.1fs | per-callback MFS search %.1fs / %s subsets",
                total, args.limit, args.separation_seconds, args.max_enumerated_subsets)
    completed = 0
    try:
        for instance_name, gamma in cases:
            instance, arcs, incumbent, prep = prepare_case(instance_name, gamma)
            seeds = args.seeds[:1] if args.smoke else args.seeds
            for seed_number, seed in enumerate(seeds):
                order = (args.smoke_cap,) if args.smoke else CAPS[seed_number % len(CAPS):] + CAPS[:seed_number % len(CAPS)]
                for cap in order:
                    limit = min(args.limit, 10.0) if args.smoke else args.limit
                    run_one(instance, arcs, incumbent, prep, cap, seed, limit,
                            args.separation_seconds, args.max_enumerated_subsets)
                    completed += 1
                    write_summary()
                    LOGGER.info("PROGRESS %s/%s", completed, total)
    finally:
        write_summary()
    LOGGER.info("All requested runs finished. Send this folder or summary.csv for analysis.")


if __name__ == "__main__":
    main()
