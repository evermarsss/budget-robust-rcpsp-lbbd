"""Bold published code versus complete COR algorithm on paper parameters."""
from __future__ import annotations

import argparse
import csv
from dataclasses import replace
from functools import lru_cache
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import shutil
import statistics
import sys
import tempfile
from time import perf_counter

import gurobipy as gp
from gurobipy import GRB
import psutil


HERE = Path(__file__).resolve().parent
FRAGMENTS = HERE.parents[1]
HOLDOUT = FRAGMENTS / "mfs_size_holdout_j30"
sys.path.insert(0, str(HOLDOUT))
import run_cardinality_sweep as core  # noqa: E402
import run_mfs_cap_sweep as cap  # noqa: E402
import run_pilot as pilot  # noqa: E402


DATA = Path(__import__('os').environ['PSPLIB_ROOT']) / 'j30.sm'
INSTANCES = tuple(f"j30{group}_6" for group in range(1, 49))
GAMMAS = (5, 10, 15)
METHODS = ("cor_witness34", "bold_common_sgs")
DEVIATION_SCHEME = "exact_half_nominal"
SEED = 11
THREADS = 4
LIMIT = 1200
RUNS = HERE / "runs"
PAIRS = HERE / "pairs"


@lru_cache(maxsize=1)
def fingerprint():
    digest = hashlib.sha256()
    digest.update(core.code_fingerprint().encode("ascii"))
    for path in (Path(__file__), Path(pilot.__file__),
                 pilot.AUTHOR / "warmstart_model_trans.py",
                 pilot.AUTHOR / "warm_start.py"):
        digest.update(str(path).encode("utf-8"))
        digest.update(path.read_bytes())
    return digest.hexdigest()


@lru_cache(maxsize=None)
def input_hash(name):
    return hashlib.sha256((DATA / f"{name}.sm").read_bytes()).hexdigest()


def dynamic_pool(name):
    """The witness-local 3/4 strategy needs no global MFS enumeration.

    The shared research runner accepts a pool for its optional global-MFS
    diagnostic. An empty pool disables that diagnostic without changing cut
    selection or the resource-feasibility callback.
    """
    return dict(input_sha256=input_hash(name), candidates=[],
                counts_by_size={str(size): None for size in (3, 4, 5)},
                generation_seconds_by_size={str(size): 0.0 for size in (3, 4, 5)})


def prepare_case(name, gamma):
    started = perf_counter()
    project = pilot.load_instance(str(DATA / f"{name}.sm"))
    instance = pilot.as_instance(project, gamma)
    instance.activities = {i: replace(a, deviation=0.5*a.nominal_duration)
                           for i, a in instance.activities.items()}
    instance.validate()
    pairs = cap.construct_pairs(instance, sparse=False)
    sgs = cap.certified_warm_start(instance, pairs, time_limit=5.0)
    if sgs is None:
        raise RuntimeError(f"Certified SGS failed: {name} g{gamma}")
    arcs = cap.transitive_closure(set(instance.activities),
                                  set(instance.arcs) | set(sgs.extension_arcs))
    flow = cap.check_resource_flow(instance, set(instance.real_activity_ids), arcs)
    if not flow.feasible:
        raise RuntimeError("Certified SGS resource-flow check failed")
    ub = pilot.path_labels(instance, arcs)[instance.sink, gamma]
    if abs(ub-sgs.robust_value) > 1e-6:
        raise RuntimeError("Certified SGS objective mismatch")
    return instance, arcs, ub, dict(own_sgs_seconds=sgs.seconds,
        preparation_seconds=perf_counter()-started,
        own_sgs_ub=ub, own_sgs_arc_count=len(arcs))


def run_id(name, gamma, method):
    if method == "cor_witness34":
        return f"{name}_g{gamma}_witness34_s{SEED}_t{LIMIT}_v2"
    return f"{name}_g{gamma}_{method}_s{SEED}_t{LIMIT}_v1"


def folder(name, gamma, method):
    return RUNS / run_id(name, gamma, method)


def atomic_json(path, payload):
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_name(path.name + f".{os.getpid()}.tmp")
    temp.write_text(json.dumps(payload, ensure_ascii=False, indent=2),
                    encoding="utf-8")
    os.replace(temp, path)


def valid_result(name, gamma, method, code_sha=None):
    path = folder(name, gamma, method) / "result.json"
    try:
        row = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    if (row.get("instance") == name and row.get("gamma") == gamma
            and row.get("method") == method and row.get("seed") == SEED
            and row.get("threads") == THREADS and row.get("time_limit") == LIMIT
            and row.get("deviation_scheme") == DEVIATION_SCHEME
            and row.get("code_sha256") == (code_sha or fingerprint())
            and row.get("data_sha256") == input_hash(name)
            and row.get("gurobi_version") == list(gp.gurobi.version())
            and row.get("status") in (GRB.OPTIMAL, GRB.TIME_LIMIT)
            and row.get("callback_error") is None
            and row.get("mip_start_accepted") is True):
        return row
    return None


def pair_manifest(name, gamma, arcs, ub, prep, code_sha):
    encoded = json.dumps(sorted([list(pair) for pair in arcs]),
                         separators=(",", ":"))
    arc_hash = hashlib.sha256(encoded.encode("utf-8")).hexdigest()
    target = PAIRS / f"{name}_g{gamma}_s{SEED}.json"
    previous = None
    if target.exists():
        previous = json.loads(target.read_text(encoding="utf-8"))
        if (previous.get("deviation_scheme") != DEVIATION_SCHEME
                or previous.get("data_sha256") != input_hash(name)
                or previous.get("sgs_arc_sha256") != arc_hash
                or abs(previous.get("sgs_ub", -1) - ub) > 1e-6):
            raise RuntimeError(f"SGS changed on resume: {name} Gamma={gamma}")
    payload = dict(instance=name, gamma=gamma, seed=SEED,
                   deviation_scheme=DEVIATION_SCHEME,
                   data_sha256=input_hash(name), sgs_ub=ub,
                   sgs_arc_sha256=arc_hash, sgs_arc_count=len(arcs),
                   preparation_seconds=prep["preparation_seconds"],
                   own_sgs_seconds=prep["own_sgs_seconds"],
                   code_sha256=code_sha)
    if previous is None or previous.get("code_sha256") != code_sha:
        atomic_json(target, payload)
    return payload


def same_sgs_bold_start(project, instance, gamma, arcs, ub):
    """Published author's M formula, with this pair's common SGS UB and arcs."""
    started = perf_counter()
    V = list(project.V)
    K = list(range(len(project.R)))
    sink = project.n + 1
    Y = set(arcs) | {(0, sink)}
    if any(i == j for i, j in Y):
        raise RuntimeError("Common SGS precedence relation contains a self arc")
    labels = pilot.path_labels(instance, Y)
    if abs(labels[sink, gamma] - ub) > 1e-6:
        raise RuntimeError("SGS label/UB mismatch for Bold MIP start")
    y = [[int((i, j) in Y or (i == sink and j == sink))
          for j in V] for i in V]
    S = [[labels[i, g] for g in range(gamma + 1)] for i in V]
    f = [[[0.0 for _ in K] for _ in V] for _ in V]
    ordered = sorted(Y)
    for k in K:
        flow_model = gp.Model(f"common_sgs_flow_{k}")
        flow_model.Params.OutputFlag = 0
        flow_model.Params.Threads = 1
        flow = flow_model.addVars(ordered, lb=0, ub=project.R[k], name="f")
        for j in V:
            if j == 0:
                continue
            required = project.R[k] if j == sink else project.act[j].r[k]
            flow_model.addConstr(gp.quicksum(flow[i, h] for i, h in ordered
                                             if h == j) == required)
        for i in V:
            if i == sink:
                continue
            required = project.R[k] if i == 0 else project.act[i].r[k]
            flow_model.addConstr(gp.quicksum(flow[h, j] for h, j in ordered
                                             if h == i) == required)
        flow_model.optimize()
        if flow_model.Status != GRB.OPTIMAL:
            raise RuntimeError(f"Common SGS flow infeasible for resource {k}")
        for i, j in ordered:
            f[i][j][k] = float(flow[i, j].X)
        flow_model.dispose()
    rel_lf = [project.T - project.act[i].LF for i in V]
    M = [[ub - rel_lf[i] - project.act[j].ES for j in V] for i in V]
    warm = dict(M=M, S=S, y=y, f=f)
    return warm, perf_counter() - started


class RecordedBoldModel(pilot.TrackedModel):
    current_folder = None
    captured = None

    def __init__(self, name):
        super().__init__(name)
        self.Params.Seed = SEED
        self._last_sample = -1e9
        self._first_feasible = None
        self._recorded_disposed = False

    def optimize(self, callback=None):
        progress_path = self.current_folder / "progress.jsonl"
        with progress_path.open("w", encoding="utf-8") as progress:
            def sample(model, where):
                if where == GRB.Callback.MIPSOL and self._first_feasible is None:
                    self._first_feasible = float(model.cbGet(GRB.Callback.RUNTIME))
                if where == GRB.Callback.MIP:
                    elapsed = float(model.cbGet(GRB.Callback.RUNTIME))
                    if elapsed - self._last_sample >= 2:
                        self._last_sample = elapsed
                        progress.write(json.dumps(dict(
                            solver_seconds=elapsed,
                            incumbent=float(model.cbGet(GRB.Callback.MIP_OBJBST)),
                            best_bound=float(model.cbGet(GRB.Callback.MIP_OBJBND)),
                            nodes=float(model.cbGet(GRB.Callback.MIP_NODCNT)),
                            open_nodes=float(model.cbGet(GRB.Callback.MIP_NODLFT))),
                            ensure_ascii=False) + "\n")
                if callback:
                    callback(model, where)
            return super().optimize(sample)

    def dispose(self):
        if self._recorded_disposed:
            return
        self._recorded_disposed = True
        type(self).captured = dict(nonzeros=int(self.NumNZs),
                                   continuous_variables=int(self.NumVars-self.NumIntVars),
                                   first_feasible_seconds=self._first_feasible,
                                   simplex_iterations=float(self.IterCount),
                                   solution_count=int(self.SolCount),
                                   gurobi_parameters=dict(
                                       Threads=int(self.Params.Threads),
                                       TimeLimit=float(self.Params.TimeLimit),
                                       Seed=int(self.Params.Seed),
                                       Presolve=int(self.Params.Presolve),
                                       Cuts=int(self.Params.Cuts),
                                       MIPFocus=int(self.Params.MIPFocus),
                                       Heuristics=float(self.Params.Heuristics),
                                       LazyConstraints=int(self.Params.LazyConstraints)))
        super().dispose()


def run_bold(name, gamma, project, instance, arcs, ub, prep, pair, code_sha):
    target = folder(name, gamma, "bold_common_sgs")
    target.mkdir(parents=True, exist_ok=True)
    # The author code uses integer S and ceil(d/2).  Time units of 1/2 make
    # exact-half deviations integral without changing a line of author code.
    for activity in project.act.values():
        activity.d *= 2
    project.T *= 2
    project.forward_pass()
    project.backward_pass()
    scaled_instance = pilot.as_instance(project, gamma)
    if any(scaled_instance.activities[i].nominal_duration
           != 2 * instance.activities[i].nominal_duration
           or abs(scaled_instance.activities[i].deviation
                  - 2 * instance.activities[i].deviation) > 1e-9
           for i in instance.activities):
        raise RuntimeError("Bold time scaling did not preserve exact-half deviations")
    warm, flow_seconds = same_sgs_bold_start(
        project, scaled_instance, gamma, arcs, 2 * ub)
    original_class = pilot.TrackedModel
    old_cwd = Path.cwd()
    RecordedBoldModel.current_folder = target
    RecordedBoldModel.captured = None
    pilot.TrackedModel = RecordedBoldModel
    started = perf_counter()
    try:
        with tempfile.TemporaryDirectory(prefix="cor_bold_log_") as temp_dir:
            native_log = Path(temp_dir) / "gurobi.log"
            os.chdir(target)
            try:
                result = pilot.baseline(project, gamma, warm, LIMIT,
                                        log_file=native_log)
            finally:
                if native_log.exists():
                    shutil.copy2(native_log, target / "gurobi.log")
    finally:
        os.chdir(old_cwd)
        pilot.TrackedModel = original_class
    wall = perf_counter() - started
    (target / "parameters.prm").write_text(
        f"TimeLimit {LIMIT}\nThreads {THREADS}\nSeed {SEED}\n"
        "OutputFlag 1\nLogToConsole 0\n", encoding="ascii")
    log_path = target / "gurobi.log"
    text = log_path.read_text(encoding="utf-8", errors="replace")
    accepted = ("User MIP start produced solution" in text
                or "Loaded user MIP start with objective" in text)
    model_stats = RecordedBoldModel.captured or {}
    row = dict(result, method="bold_common_sgs", instance=name,
               gamma=gamma, seed=SEED, threads=THREADS, time_limit=LIMIT,
               deviation_scheme=DEVIATION_SCHEME, time_scale=2,
               dispatch_worker_limit=int(os.getenv("COR_WORKER_LIMIT", "3")),
               dispatch_active_workers=int(os.getenv("COR_ACTIVE_WORKERS", "1")),
               code_sha256=code_sha, data_sha256=input_hash(name),
               gurobi_version=list(gp.gurobi.version()),
               python_version=sys.version.split()[0], platform=platform.platform(),
               physical_cores=psutil.cpu_count(logical=False),
               logical_cores=psutil.cpu_count(logical=True),
               total_ram_bytes=psutil.virtual_memory().total,
               sgs_ub=ub, sgs_arc_sha256=pair["sgs_arc_sha256"],
               sgs_arc_count=pair["sgs_arc_count"],
               own_sgs_seconds=prep["own_sgs_seconds"],
               preparation_seconds=prep["preparation_seconds"],
               common_flow_seconds=flow_seconds,
               wall_seconds=wall,
               full_algorithm_seconds=(prep["preparation_seconds"]
                   + flow_seconds + wall - (result.get("root_lp_seconds") or 0.0)),
               diagnostic_root_lp_seconds=result.get("root_lp_seconds"),
               mip_start_accepted=accepted,
               callback_error=result.get("error"),
               **model_stats)
    row["raw_scaled_time_values"] = {
        key: row.get(key) for key in
        ("objective", "final_bound", "root_lp", "root_mip_bound")}
    for key in row["raw_scaled_time_values"]:
        if row[key] is not None:
            row[key] = float(row[key]) / 2
    all_m = [value for line in warm["M"] for value in line]
    row.update(author_m_min=min(all_m)/2,
               author_m_mean=statistics.mean(all_m)/2,
               author_m_max=max(all_m)/2,
               author_m_negative=sum(value < 0 for value in all_m))
    node_count = len(project.V)
    resource_count = len(project.R)
    row["constraint_families"] = dict(
        nominal_time=node_count**2*(gamma+1),
        deviated_time=node_count**2*gamma,
        source_time=1, original_precedence=len(project.E), sink_self_arc=1,
        resource_flow_link=(node_count-1)**2*resource_count,
        resource_inflow=(node_count-1)*resource_count,
        resource_outflow=(node_count-1)*resource_count,
        antisymmetry=(node_count-1)**2,
        transitivity=node_count*(node_count-1)*(node_count-2))
    if sum(row["constraint_families"].values()) != row["constraints"]:
        raise RuntimeError("Bold constraint-family counts do not sum to NumConstrs")
    row["run_id"] = run_id(name, gamma, "bold_common_sgs")
    row["best_bound"] = row.get("final_bound")
    row["root_search_bound"] = row.get("root_mip_bound")
    row["initial_nonzeros"] = row.get("nonzeros")
    row["initial_variables"] = row.get("variables")
    row["initial_constraints"] = row.get("constraints")
    row["initial_binary_variables"] = row.get("binary_vars")
    row["initial_integer_variables"] = row["integer_vars"]-row["binary_vars"]
    row["initial_continuous_variables"] = row["variables"]-row["integer_vars"]
    row["root_lp_gap_to_sgs"] = ((ub-row["root_lp"])/max(abs(ub), 1)
                                  if row.get("root_lp") is not None else None)
    atomic_json(target / "result.json", row)
    if result.get("error"):
        raise RuntimeError(f"Bold author function failed: {result['error']}")
    if not accepted:
        raise RuntimeError(f"Bold common SGS MIP start not accepted: {name} g{gamma}")
    return row


def run_main(name, gamma, instance, arcs, ub, prep, pool, pair, code_sha):
    core.RUNS = RUNS
    row = core.run_one(instance, arcs, ub, prep, "witness34", SEED,
                       LIMIT, pool, code_sha)
    row.update(method="cor_witness34", sgs_ub=ub,
               deviation_scheme=DEVIATION_SCHEME, time_scale=1,
               global_mfs_diagnostic_enabled=False,
               dispatch_worker_limit=int(os.getenv("COR_WORKER_LIMIT", "3")),
               dispatch_active_workers=int(os.getenv("COR_ACTIVE_WORKERS", "1")),
               full_algorithm_seconds=row["full_algorithm_seconds_equivalent"],
               sgs_arc_sha256=pair["sgs_arc_sha256"],
               sgs_arc_count=pair["sgs_arc_count"],
               physical_cores=psutil.cpu_count(logical=False),
               logical_cores=psutil.cpu_count(logical=True),
               total_ram_bytes=psutil.virtual_memory().total)
    total_integer = row["initial_integer_variables"]
    row["initial_integer_variables"] = total_integer-row["initial_binary_variables"]
    row["initial_continuous_variables"] = row["initial_variables"]-total_integer
    row["run_id"] = run_id(name, gamma, "cor_witness34")
    atomic_json(folder(name, gamma, "cor_witness34") / "result.json", row)
    return row


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--instance", required=True, choices=INSTANCES)
    parser.add_argument("--gamma", required=True, type=int, choices=GAMMAS)
    parser.add_argument("--worker-id", required=True, type=int, choices=(1, 2, 3, 4))
    args = parser.parse_args()
    if gp.gurobi.version()[0] != 10:
        raise RuntimeError(f"Gurobi 10.x required; found {gp.gurobi.version()}")
    name, gamma = args.instance, args.gamma
    source = DATA / f"{name}.sm"
    if not source.is_file():
        raise FileNotFoundError(source)
    code_sha = fingerprint()
    print(f"PAIR START {name} Gamma={gamma}", flush=True)
    instance, arcs, ub, prep = prepare_case(name, gamma)
    pair = pair_manifest(name, gamma, arcs, ub, prep, code_sha)
    project = pilot.load_instance(str(source))
    pool = dynamic_pool(name)
    position = INSTANCES.index(name) * len(GAMMAS) + GAMMAS.index(gamma)
    order = METHODS if position % 2 == 0 else METHODS[::-1]
    for method in order:
        if valid_result(name, gamma, method, code_sha) is not None:
            print(f"SKIP {method} {name} g{gamma}", flush=True)
            continue
        print(f"RUN START {method} {name} g{gamma} SGS_UB={ub}", flush=True)
        if method == "cor_witness34":
            row = run_main(name, gamma, instance, arcs, ub, prep,
                           pool, pair, code_sha)
        else:
            row = run_bold(name, gamma, project, instance, arcs, ub,
                           prep, pair, code_sha)
        print(f"DONE {method} {name} g{gamma} status={row['status']} "
              f"UB={row.get('objective')} LB={row.get('best_bound')} "
              f"time={row.get('solver_seconds')}", flush=True)
    print(f"PAIR DONE {name} Gamma={gamma}", flush=True)


if __name__ == "__main__":
    main()
