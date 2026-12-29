"""J30 Gamma=0/30 exact endpoint audit against OR-Tools CP-SAT."""
from __future__ import annotations

import argparse
import csv
from functools import lru_cache
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import platform
import sys
from time import perf_counter

import gurobipy as gp
from gurobipy import GRB
import ortools
from ortools.sat.python import cp_model
import psutil


HERE = Path(__file__).resolve().parent
AUTHOR_EXPERIMENT = HERE.parent / "batch01" / "run_pair.py"
spec = importlib.util.spec_from_file_location("cor_bold_main_pair", AUTHOR_EXPERIMENT)
common = importlib.util.module_from_spec(spec)
spec.loader.exec_module(common)

DATA = common.DATA
INSTANCES = common.INSTANCES
GAMMAS = (0, 30)
METHODS = ("cor_witness34", "ortools_cpsat")
DEVIATION_SCHEME = common.DEVIATION_SCHEME
SEED = common.SEED
THREADS = common.THREADS
LIMIT = common.LIMIT
RUNS = HERE / "runs"
PAIRS = HERE / "pairs"


@lru_cache(maxsize=1)
def fingerprint():
    digest = hashlib.sha256()
    digest.update(common.fingerprint().encode("ascii"))
    digest.update(Path(__file__).read_bytes())
    digest.update(ortools.__version__.encode("ascii"))
    return digest.hexdigest()


@lru_cache(maxsize=None)
def input_hash(name):
    return common.input_hash(name)


def atomic_json(path, payload):
    common.atomic_json(path, payload)


def run_id(name, gamma, method):
    if method == "cor_witness34":
        return f"{name}_g{gamma}_witness34_s{SEED}_t{LIMIT}_v{common.core.RUN_VERSION}"
    return f"{name}_g{gamma}_ortools_cpsat_s{SEED}_t{LIMIT}_v1"


def valid_result(name, gamma, method, code_sha=None):
    path = RUNS / run_id(name, gamma, method) / "result.json"
    try:
        row = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    expected = (row.get("instance") == name and row.get("gamma") == gamma
                and row.get("method") == method and row.get("seed") == SEED
                and row.get("threads") == THREADS and row.get("time_limit") == LIMIT
                and row.get("deviation_scheme") == DEVIATION_SCHEME
                and row.get("code_sha256") == (code_sha or fingerprint())
                and row.get("data_sha256") == input_hash(name))
    if method == "cor_witness34":
        expected = (expected and row.get("gurobi_version") == list(gp.gurobi.version())
                    and row.get("status") in (GRB.OPTIMAL, GRB.TIME_LIMIT)
                    and row.get("callback_error") is None
                    and row.get("mip_start_accepted") is True)
    else:
        expected = (expected and row.get("ortools_version") == ortools.__version__
                    and row.get("status") in ("OPTIMAL", "FEASIBLE", "UNKNOWN")
                    and row.get("cp_hint_provided") is True)
    return row if expected else None


def pair_manifest(name, gamma, arcs, ub, code_sha):
    encoded = json.dumps(sorted([list(arc) for arc in arcs]),
                         separators=(",", ":"))
    arc_hash = hashlib.sha256(encoded.encode("utf-8")).hexdigest()
    path = PAIRS / f"{name}_g{gamma}_s{SEED}.json"
    if path.exists():
        old = json.loads(path.read_text(encoding="utf-8"))
        if (old.get("data_sha256") != input_hash(name)
                or old.get("sgs_arc_sha256") != arc_hash
                or abs(old.get("sgs_ub", -1)-ub) > 1e-6):
            raise RuntimeError("SGS changed on resume")
    payload = dict(instance=name, gamma=gamma, seed=SEED,
                   deviation_scheme=DEVIATION_SCHEME,
                   data_sha256=input_hash(name), code_sha256=code_sha,
                   sgs_arc_sha256=arc_hash, sgs_arc_count=len(arcs), sgs_ub=ub)
    atomic_json(path, payload)
    return payload


def scaled_durations(instance, gamma):
    if gamma not in (0, len(instance.real_activity_ids)):
        raise ValueError("CP endpoint model only supports Gamma=0 or all activities")
    multiplier = 2 if gamma == 0 else 3
    return {i: multiplier * activity.nominal_duration
            for i, activity in instance.activities.items()}


def run_cp(name, gamma, instance, arcs, ub, prep, pair, code_sha):
    target = RUNS / run_id(name, gamma, "ortools_cpsat")
    target.mkdir(parents=True, exist_ok=True)
    started_build = perf_counter()
    durations = scaled_durations(instance, gamma)
    horizon = sum(durations[i] for i in instance.real_activity_ids)
    model = cp_model.CpModel()
    nodes = sorted(instance.activities)
    start = {i: model.new_int_var(0, horizon, f"start_{i}") for i in nodes}
    end = {i: model.new_int_var(0, horizon, f"end_{i}") for i in nodes}
    intervals = {}
    for i in nodes:
        model.add(end[i] == start[i] + durations[i])
        if i in instance.real_activity_ids:
            intervals[i] = model.new_interval_var(
                start[i], durations[i], end[i], f"activity_{i}")
    model.add(start[instance.source] == 0)
    for i, j in instance.arcs:
        model.add(start[j] >= end[i])
    cumulative_count = 0
    for k, capacity in enumerate(instance.capacities):
        selected = [i for i in instance.real_activity_ids
                    if instance.activities[i].demand[k] > 0]
        if selected:
            model.add_cumulative([intervals[i] for i in selected],
                                 [instance.activities[i].demand[k] for i in selected],
                                 capacity)
            cumulative_count += 1
    model.minimize(start[instance.sink])
    labels = common.pilot.path_labels(instance, arcs)
    for i in nodes:
        hinted = 2 * labels[i, gamma]
        if abs(hinted-round(hinted)) > 1e-7:
            raise RuntimeError("SGS hint is not on half-integer time grid")
        model.add_hint(start[i], round(hinted))
        model.add_hint(end[i], round(hinted)+durations[i])
    build_seconds = perf_counter()-started_build
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = LIMIT
    solver.parameters.num_search_workers = THREADS
    solver.parameters.random_seed = SEED
    solver.parameters.log_search_progress = True
    solver.parameters.log_to_stdout = False
    (target / "parameters.txt").write_text(str(solver.parameters), encoding="utf-8")

    class Progress(cp_model.CpSolverSolutionCallback):
        def __init__(self, stream):
            super().__init__()
            self.stream = stream
            self.first_feasible_seconds = None
            self.solutions = 0

        def on_solution_callback(self):
            self.solutions += 1
            if self.first_feasible_seconds is None:
                self.first_feasible_seconds = self.wall_time
            self.stream.write(json.dumps(dict(
                solver_seconds=self.wall_time,
                incumbent=self.objective_value/2,
                best_bound=self.best_objective_bound/2,
                solutions=self.solutions)) + "\n")
            self.stream.flush()

    with (target / "cp_solver.log").open("w", encoding="utf-8") as log, \
            (target / "progress.jsonl").open("w", encoding="utf-8") as progress:
        def log_line(line):
            log.write(line)
            log.flush()
        solver.log_callback = log_line
        callback = Progress(progress)
        started_solve = perf_counter()
        status_code = solver.solve(model, callback)
        wall_seconds = perf_counter()-started_solve
        log.write("\n" + solver.response_stats() + "\n")
    status = solver.status_name(status_code)
    if status in ("MODEL_INVALID", "INFEASIBLE"):
        raise RuntimeError(f"CP-SAT endpoint model returned {status}")
    has_solution = status in ("OPTIMAL", "FEASIBLE")
    objective = solver.objective_value/2 if has_solution else None
    bound = solver.best_objective_bound/2
    if status == "OPTIMAL" and objective is not None and objective > ub + 1e-6:
        raise RuntimeError("CP optimum is worse than certified SGS UB")
    row = dict(run_id=run_id(name, gamma, "ortools_cpsat"),
        method="ortools_cpsat", instance=name, gamma=gamma, seed=SEED,
        threads=THREADS, time_limit=LIMIT, deviation_scheme=DEVIATION_SCHEME,
        dispatch_worker_limit=int(os.getenv("COR_WORKER_LIMIT", "3")),
        dispatch_active_workers=int(os.getenv("COR_ACTIVE_WORKERS", "1")),
        time_scale=2, code_sha256=code_sha, data_sha256=input_hash(name),
        ortools_version=ortools.__version__, python_version=sys.version.split()[0],
        platform=platform.platform(), physical_cores=psutil.cpu_count(logical=False),
        logical_cores=psutil.cpu_count(logical=True),
        total_ram_bytes=psutil.virtual_memory().total,
        status=status, objective=objective, best_bound=bound,
        gap=((objective-bound)/max(abs(objective), 1) if objective is not None else None),
        solver_seconds=solver.wall_time, wall_seconds=wall_seconds,
        build_seconds=build_seconds,
        full_algorithm_seconds=prep["preparation_seconds"]+build_seconds+wall_seconds,
        preparation_seconds=prep["preparation_seconds"],
        own_sgs_seconds=prep["own_sgs_seconds"],
        sgs_ub=ub, sgs_arc_sha256=pair["sgs_arc_sha256"],
        sgs_arc_count=pair["sgs_arc_count"],
        cp_hint_provided=True, first_feasible_seconds=callback.first_feasible_seconds,
        cp_incumbent_worse_than_sgs=(objective is not None and objective > ub + 1e-6),
        solution_count=callback.solutions,
        cp_variables=len(model.proto.variables),
        cp_constraints=len(model.proto.constraints),
        cp_intervals=len(intervals), cp_cumulative_resources=cumulative_count,
        cp_branches=solver.num_branches,
        cp_conflicts=solver.num_conflicts,
        cp_deterministic_time=solver.response_proto.deterministic_time,
        cp_raw_scaled_objective=(solver.objective_value if has_solution else None),
        cp_raw_scaled_bound=solver.best_objective_bound,
        parameter_group=int(name.split("_")[0][3:]),
        replicate=int(name.split("_")[1]))
    atomic_json(target / "result.json", row)
    return row


def run_main(name, gamma, instance, arcs, ub, prep, pool, pair, code_sha):
    common.core.RUNS = RUNS
    row = common.core.run_one(instance, arcs, ub, prep, "witness34", SEED,
                              LIMIT, pool, code_sha)
    total_integer = row["initial_integer_variables"]
    row.update(method="cor_witness34", deviation_scheme=DEVIATION_SCHEME,
               global_mfs_diagnostic_enabled=False,
               dispatch_worker_limit=int(os.getenv("COR_WORKER_LIMIT", "3")),
               dispatch_active_workers=int(os.getenv("COR_ACTIVE_WORKERS", "1")),
               time_scale=1, full_algorithm_seconds=row["full_algorithm_seconds_equivalent"],
               initial_integer_variables=total_integer-row["initial_binary_variables"],
               initial_continuous_variables=row["initial_variables"]-total_integer,
               sgs_ub=ub, sgs_arc_sha256=pair["sgs_arc_sha256"],
               sgs_arc_count=pair["sgs_arc_count"],
               parameter_group=int(name.split("_")[0][3:]),
               replicate=int(name.split("_")[1]))
    row["run_id"] = run_id(name, gamma, "cor_witness34")
    atomic_json(RUNS / row["run_id"] / "result.json", row)
    return row


def audit_endpoints():
    rows = []
    problems = []
    for name in INSTANCES:
        results = {(gamma, method): valid_result(name, gamma, method)
                   for gamma in GAMMAS for method in METHODS}
        record = dict(instance=name, parameter_group=int(name.split("_")[0][3:]))
        for gamma in GAMMAS:
            cor = results[gamma, "cor_witness34"]
            cp = results[gamma, "ortools_cpsat"]
            record[f"cor_status_g{gamma}"] = cor["status"] if cor else None
            record[f"cp_status_g{gamma}"] = cp["status"] if cp else None
            record[f"cor_obj_g{gamma}"] = cor["objective"] if cor else None
            record[f"cp_obj_g{gamma}"] = cp["objective"] if cp else None
            record[f"same_optimum_g{gamma}"] = (
                abs(cor["objective"]-cp["objective"]) <= 1e-5
                if cor and cp and cor["status"] == GRB.OPTIMAL
                and cp["status"] == "OPTIMAL" else None)
            if record[f"same_optimum_g{gamma}"] is False:
                problems.append((name, gamma, "COR vs CP"))
        cp0, cp30 = results[0, "ortools_cpsat"], results[30, "ortools_cpsat"]
        record["cp_endpoints_scale_1p5"] = (
            abs(cp30["objective"]-1.5*cp0["objective"]) <= 1e-5
            if cp0 and cp30 and cp0["status"] == "OPTIMAL"
            and cp30["status"] == "OPTIMAL" else None)
        if record["cp_endpoints_scale_1p5"] is False:
            problems.append((name, "0/30", "CP scaling"))
        rows.append(record)
    target = HERE / "endpoint_audit.csv"
    temporary = target.with_name("endpoint_audit.csv.tmp")
    with temporary.open("w", encoding="utf-8-sig", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    os.replace(temporary, target)
    if problems:
        raise RuntimeError(f"Endpoint validation mismatches: {problems[:8]}")
    return rows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--instance", required=True, choices=INSTANCES)
    parser.add_argument("--gamma", required=True, type=int, choices=GAMMAS)
    parser.add_argument("--worker-id", required=True, type=int, choices=(1, 2, 3, 4))
    args = parser.parse_args()
    if gp.gurobi.version()[0] != 10:
        raise RuntimeError(f"Gurobi 10.x required; found {gp.gurobi.version()}")
    name, gamma = args.instance, args.gamma
    code_sha = fingerprint()
    common.core.RUNS = RUNS
    pool = common.dynamic_pool(name)
    instance, arcs, ub, prep = common.prepare_case(name, gamma)
    pair = pair_manifest(name, gamma, arcs, ub, code_sha)
    order = METHODS if (INSTANCES.index(name)+gamma) % 2 == 0 else METHODS[::-1]
    print(f"PAIR START {name} Gamma={gamma} SGS_UB={ub}", flush=True)
    for method in order:
        if valid_result(name, gamma, method, code_sha) is not None:
            print(f"SKIP {method} {name} g{gamma}", flush=True)
            continue
        print(f"RUN {method} {name} g{gamma}", flush=True)
        row = (run_main(name, gamma, instance, arcs, ub, prep, pool, pair, code_sha)
               if method == "cor_witness34"
               else run_cp(name, gamma, instance, arcs, ub, prep, pair, code_sha))
        if valid_result(name, gamma, method, code_sha) is None:
            raise RuntimeError(f"Invalid completed result: {name} g{gamma} {method}")
        print(f"DONE {method} status={row['status']} UB={row.get('objective')} "
              f"LB={row.get('best_bound')} time={row.get('solver_seconds')}", flush=True)
    cor = valid_result(name, gamma, "cor_witness34", code_sha)
    cp = valid_result(name, gamma, "ortools_cpsat", code_sha)
    if cor["status"] == GRB.OPTIMAL and cp["status"] == "OPTIMAL":
        if abs(cor["objective"]-cp["objective"]) > 1e-5:
            raise RuntimeError("Endpoint optimum mismatch between COR and CP")
    print(f"PAIR DONE {name} Gamma={gamma}", flush=True)


if __name__ == "__main__":
    main()
