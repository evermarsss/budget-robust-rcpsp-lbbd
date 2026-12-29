"""Frozen J30 Gamma=15 mechanism experiments. Never edits the running v1 jobs."""
from __future__ import annotations

import argparse
from collections import Counter
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import psutil
import shutil
import sys
import tempfile
from time import perf_counter

import gurobipy as gp
from gurobipy import GRB

HERE = Path(__file__).resolve().parent
FRAGMENTS = HERE.parent
sys.path.insert(0, str(HERE / "batch01"))
import run_pair as base  # noqa: E402; frozen, read-only source
core, pilot, cap = base.core, base.pilot, base.cap
from br_rcpsp_as.algorithms.resource_flow import check_resource_flow  # noqa: E402
from layered_big_m_root_probe import graph_bounds, network_fixed_arcs  # noqa: E402

INSTANCES = base.INSTANCES
GAMMAS = (15,)
SEED, THREADS, LIMIT = 11, 4, 1200
DEVIATION_SCHEME = base.DEVIATION_SCHEME
RUN_VERSION = "mechanisms-v1"
CATALOG = {
    "ablation": ("no_fix", "no_static_pair", "no_sgs_start"),
    "bigm": ("layered_m_lp", "global_m_lp"),
    "nogood": ("full_nogood",),
    "sp2": ("delayed_sp2",),
    "sp2audit": ("embedded_sp2_path_lp",),
}
FOLDERS = {
    "ablation": HERE / "batch03",
    "bigm": HERE / "batch04",
    "nogood": HERE / "batch05",
    "sp2": HERE / "batch06",
    "sp2audit": HERE / "batch07",
}


def fingerprint():
    digest = hashlib.sha256()
    for value in (Path(__file__).read_bytes(), base.fingerprint().encode("ascii")):
        digest.update(value)
    return digest.hexdigest()


def input_hash(name):
    return base.input_hash(name)


def run_id(name, gamma, method):
    return f"{name}_g{gamma}_{method}_s{SEED}_t{LIMIT}_{RUN_VERSION}"


def folder(experiment, name, gamma, method):
    return FOLDERS[experiment] / "runs" / run_id(name, gamma, method)


def atomic_json(path, payload):
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_name(path.name + f".{os.getpid()}.tmp")
    temp.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
    os.replace(temp, path)


def valid_result(experiment, name, gamma, method):
    try:
        row = json.loads((folder(experiment, name, gamma, method) / "result.json")
                         .read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    if (row.get("experiment") == experiment and row.get("instance") == name
            and row.get("gamma") == gamma and row.get("method") == method
            and row.get("seed") == SEED and row.get("threads") == THREADS
            and row.get("time_limit") == LIMIT
            and row.get("run_version") == RUN_VERSION
            and row.get("code_sha256") == fingerprint()
            and row.get("data_sha256") == input_hash(name)
            and row.get("gurobi_version") == list(gp.gurobi.version())
            and (row.get("status") == GRB.OPTIMAL if method in
                 ("layered_m_lp", "global_m_lp", "embedded_sp2_path_lp")
                 else row.get("status") in (GRB.OPTIMAL, GRB.TIME_LIMIT))
            and row.get("callback_error") is None):
        return row
    return None


def build_model(instance, arcs, ub, method):
    """One explicit switch at a time; bounds and common SGS UB stay fixed."""
    started = perf_counter()
    nodes = sorted(instance.activities)
    real = list(instance.real_activity_ids)
    gamma = instance.gamma
    layers = range(gamma + 1)
    layered = method != "global_m_lp"
    fixed = method != "no_fix"
    static_pair = method != "no_static_pair"
    inject_start = method != "no_sgs_start"
    delayed = method == "delayed_sp2"
    lower, upper, p, dev, _ = graph_bounds(instance, ub)
    network_zero = network_fixed_arcs(instance, ub) if fixed else set()
    pairs = [(i, j) for i in nodes for j in nodes
             if i != j and (i, j) not in network_zero]
    model = gp.Model(f"{instance.name}_g{gamma}_{method}")
    model.Params.OutputFlag = 0
    model.Params.Threads = THREADS
    model.Params.Seed = SEED
    model.Params.TimeLimit = LIMIT
    model.Params.LazyConstraints = 1
    sigma = model.addVars(pairs, vtype=GRB.BINARY, name="sigma")

    def x(i, j):
        return sigma[i, j] if (i, j) in sigma else 0

    d = None if delayed else model.addVars(nodes, layers, lb=0, name="d")
    if d is not None:
        for i in nodes:
            for g in layers:
                d[i, g].LB = lower[i, g]
                d[i, g].UB = upper[i, g]
    lb0 = float(lower[instance.sink, gamma])
    eta = model.addVar(lb=lb0, ub=ub, name="eta")
    model.setObjective(eta, GRB.MINIMIZE)
    rows = Counter()
    if d is not None:
        for g in layers:
            model.addConstr(d[instance.source, g] == 0)
            rows["source"] += 1
        model.addConstr(eta >= d[instance.sink, gamma])
        rows["sink"] += 1
    for i, j in instance.arcs:
        model.addConstr(x(i, j) == 1)
        rows["precedence"] += 1
    for i in nodes:
        if i != instance.source:
            model.addConstr(x(instance.source, i) == 1)
            model.addConstr(x(i, instance.source) == 0)
            rows["source_order"] += 2
        if i != instance.sink:
            model.addConstr(x(i, instance.sink) == 1)
            model.addConstr(x(instance.sink, i) == 0)
            rows["sink_order"] += 2
    for a, i in enumerate(nodes):
        for j in nodes[a + 1:]:
            if (i, j) in sigma and (j, i) in sigma:
                model.addConstr(x(i, j) + x(j, i) <= 1)
                rows["antisymmetry"] += 1
    for i in nodes:
        for j in nodes:
            if i == j or (i, j) not in sigma:
                continue
            for h in nodes:
                if h in (i, j) or (j, h) not in sigma:
                    continue
                model.addConstr(x(i, h) >= x(i, j) + x(j, h) - 1)
                rows["transitivity"] += 1
    if static_pair:
        for a, i in enumerate(real):
            for j in real[a + 1:]:
                if any(instance.activities[i].demand[k] + instance.activities[j].demand[k]
                       > instance.capacities[k] for k in range(instance.resource_count)):
                    model.addConstr(x(i, j) + x(j, i) >= 1)
                    rows["static_pair"] += 1
    global_m = sum(p[i] + dev[i] for i in nodes)
    m_values = []
    if d is not None:
        for i, j in pairs:
            for g in layers:
                m0 = (max(0, upper[i, g] + p[i] - lower[j, g])
                      if layered else global_m)
                model.addConstr(d[j, g] >= d[i, g] + p[i] - m0 * (1-x(i, j)))
                rows["nominal_bellman"] += 1
                m_values.append(float(m0))
                if g < gamma:
                    m1 = (max(0, upper[i, g] + p[i] + dev[i] - lower[j, g+1])
                          if layered else global_m)
                    model.addConstr(d[j, g+1] >= d[i, g] + p[i] + dev[i]
                                    - m1 * (1-x(i, j)))
                    rows["deviation_bellman"] += 1
                    m_values.append(float(m1))
    labels = pilot.path_labels(instance, arcs)
    if inject_start:
        for i, j in pairs:
            sigma[i, j].Start = int((i, j) in arcs)
        if d is not None:
            for i in nodes:
                for g in layers:
                    d[i, g].Start = labels[i, g]
        eta.Start = labels[instance.sink, gamma]
    model.update()
    sorted_m = sorted(m_values)
    def percentile(q):
        return sorted_m[round(q*(len(sorted_m)-1))] if sorted_m else None
    meta = dict(build_seconds=perf_counter()-started,
                initial_variables=int(model.NumVars),
                initial_binary_variables=int(model.NumBinVars),
                initial_integer_variables=int(model.NumIntVars)-int(model.NumBinVars),
                initial_continuous_variables=int(model.NumVars)-int(model.NumIntVars),
                initial_constraints=int(model.NumConstrs),
                initial_nonzeros=int(model.NumNZs),
                network_fixed_zero=len(network_zero),
                row_families=dict(rows), objective_lb0=lb0,
                global_m=float(global_m), m_count=len(m_values),
                m_min=min(m_values) if m_values else None,
                m_max=max(m_values) if m_values else None,
                m_mean=sum(m_values)/len(m_values) if m_values else None,
                m_p10=percentile(0.10), m_p50=percentile(0.50),
                m_p90=percentile(0.90), m_p99=percentile(0.99),
                m_zero_count=sum(value == 0 for value in m_values),
                m_equal_global_count=sum(abs(value-global_m) <= 1e-8
                                         for value in m_values),
                m_strictly_below_global=sum(value < global_m-1e-8
                                            for value in m_values))
    return model, sigma, eta, meta


def critical_path(instance, selected_arcs):
    """Exact budgeted longest path and a maximizing directed path certificate."""
    nodes = sorted(instance.activities)
    succ = {i: [] for i in nodes}
    indeg = {i: 0 for i in nodes}
    for i, j in set(instance.arcs) | set(selected_arcs):
        succ[i].append(j)
        indeg[j] += 1
    stack = [i for i in nodes if indeg[i] == 0]
    labels = {(i, g): -math.inf for i in nodes for g in range(instance.gamma+1)}
    pred = {}
    for g in range(instance.gamma+1):
        labels[instance.source, g] = 0.0
    visited = 0
    while stack:
        i = stack.pop()
        visited += 1
        p = instance.activities[i].nominal_duration
        dev = instance.activities[i].deviation
        for j in succ[i]:
            for g in range(instance.gamma+1):
                candidate = labels[i, g] + p
                if candidate > labels[j, g]:
                    labels[j, g], pred[j, g] = candidate, (i, g)
                if g:
                    candidate = labels[i, g-1] + p + dev
                    if candidate > labels[j, g]:
                        labels[j, g], pred[j, g] = candidate, (i, g-1)
            indeg[j] -= 1
            if indeg[j] == 0:
                stack.append(j)
    if visited != len(nodes):
        raise RuntimeError("Cyclic integer ordering in SP2")
    value = labels[instance.sink, instance.gamma]
    state = (instance.sink, instance.gamma)
    path = []
    while state[0] != instance.source:
        previous = pred.get(state)
        if previous is None:
            raise RuntimeError("SP2 sink path not connected to source")
        path.append((previous[0], state[0]))
        state = previous
    path.reverse()
    return float(value), tuple(path)


def forced_order_arcs(instance):
    forced = set(instance.arcs)
    for i in instance.activities:
        if i != instance.source:
            forced.add((instance.source, i))
            forced.add((i, instance.source))
        if i != instance.sink:
            forced.add((i, instance.sink))
            forced.add((instance.sink, i))
    return forced


def root_lp(model, sigma=None, path=None, path_value=None, lb0=None,
            log_file=None, fixed_arcs=None):
    started = perf_counter()
    relaxed = model.relax()
    relaxed.Params.OutputFlag = 1 if log_file is not None else 0
    relaxed.Params.LogToConsole = 0
    if log_file is not None:
        relaxed.Params.LogFile = str(log_file)
    relaxed.Params.Threads = THREADS
    relaxed.Params.TimeLimit = LIMIT
    relaxed.optimize()
    result = dict(root_lp_seconds=perf_counter()-started,
                  root_lp_status=int(relaxed.Status),
                  root_lp=float(relaxed.ObjVal) if relaxed.Status == GRB.OPTIMAL else None,
                  root_lp_iterations=float(relaxed.IterCount))
    if path is not None and result["root_lp"] is not None:
        by_name = {var.VarName: var for var in relaxed.getVars()}
        support = [pair for pair in path if pair in sigma
                   and pair not in (fixed_arcs or ())]
        m = max(0.0, path_value-lb0)
        lhs = result["root_lp"] + m*sum(1-by_name[sigma[pair].VarName].X
                                        for pair in support)
        result.update(sp2_path_value=path_value, sp2_path_arcs=len(path),
                      sp2_path_optional_arcs=len(support),
                      sp2_path_cut_lhs=lhs,
                      sp2_path_cut_violation=max(0.0, path_value-lhs))
        if result["sp2_path_cut_violation"] > 1e-7:
            eta_relaxed = by_name[model.getVarByName("eta").VarName]
            relaxed.addConstr(eta_relaxed + m*gp.quicksum(
                1-by_name[sigma[pair].VarName] for pair in support) >= path_value)
            second_started = perf_counter()
            relaxed.optimize()
            result["root_lp_after_one_path_cut"] = (
                float(relaxed.ObjVal) if relaxed.Status == GRB.OPTIMAL else None)
            result["root_lp_path_cut_resolve_seconds"] = perf_counter()-second_started
            result["root_lp_path_cut_status"] = int(relaxed.Status)
    relaxed.dispose()
    return result


def run_method(experiment, method, name, gamma, prepared):
    cached = valid_result(experiment, name, gamma, method)
    if cached is not None:
        print("SKIP", experiment, name, gamma, method, flush=True)
        return cached
    instance, arcs, ub, prep, reference = prepared
    out = folder(experiment, name, gamma, method)
    out.mkdir(parents=True, exist_ok=True)
    model, sigma, eta, meta = build_model(instance, arcs, ub, method)
    temp_dir = tempfile.TemporaryDirectory(prefix="cor_mechanisms_")
    temp_path = Path(temp_dir.name)
    model.Params.OutputFlag = 1
    model.Params.LogToConsole = 0
    model.write(str(temp_path / "parameters.prm"))
    shutil.copy2(temp_path / "parameters.prm", out / "parameters.prm")
    model.Params.LogFile = str(temp_path / "gurobi.log")
    audit_path = None
    if method == "embedded_sp2_path_lp":
        value, path = critical_path(instance, arcs)
        if abs(value-ub) > 1e-6:
            raise RuntimeError("SGS SP2 path certificate disagrees with common UB")
        audit_path = (path, value)
    fixed_arcs = forced_order_arcs(instance)
    lp = root_lp(model, sigma, *(audit_path or (None, None)),
                 meta["objective_lb0"], temp_path / "root_lp.log", fixed_arcs)
    shutil.copy2(temp_path / "root_lp.log", out / "root_lp.log")
    if method in ("full_nogood", "no_sgs_start", "embedded_sp2_path_lp"):
        if (meta["initial_variables"] != reference["initial_variables"]
                or meta["initial_constraints"] != reference["initial_constraints"]
                or meta["initial_nonzeros"] != reference["initial_nonzeros"]
                or lp["root_lp"] is None
                or reference.get("root_lp") is None
                or abs(lp["root_lp"]-reference["root_lp"]) > 1e-5):
            raise RuntimeError(f"Unchanged master differs from experiment 1: {name} {method}")
    counts = Counter()
    callback_error = None
    root_search_bound = None
    root_callback_events = 0
    callback_file = (out / "callbacks.jsonl").open("w", encoding="utf-8")
    cut_file = (out / "cuts.jsonl").open("w", encoding="utf-8")
    progress_file = (out / "progress.jsonl").open("w", encoding="utf-8")
    last_progress = -2.0
    seen = set()
    real = set(instance.real_activity_ids)
    sigma_items = list(sigma.items())
    nogood_items = [(pair, var) for pair, var in sigma_items
                    if pair not in fixed_arcs]

    def callback(m, where):
        nonlocal callback_error, root_search_bound, root_callback_events, last_progress
        try:
            if where == GRB.Callback.MIPNODE:
                if m.cbGet(GRB.Callback.MIPNODE_NODCNT) < 0.5:
                    root_callback_events += 1
                    bound = float(m.cbGet(GRB.Callback.MIPNODE_OBJBND))
                    root_search_bound = bound if math.isfinite(bound) else None
                return
            if where == GRB.Callback.MIP:
                elapsed = float(m.cbGet(GRB.Callback.RUNTIME))
                if elapsed-last_progress >= 2:
                    last_progress = elapsed
                    progress_file.write(json.dumps(dict(
                        solver_seconds=elapsed,
                        incumbent=core.finite_or_none(m.cbGet(GRB.Callback.MIP_OBJBST)),
                        best_bound=core.finite_or_none(m.cbGet(GRB.Callback.MIP_OBJBND)),
                        nodes=float(m.cbGet(GRB.Callback.MIP_NODCNT)),
                        cuts_submitted=counts["cuts_submitted"]), ensure_ascii=False)+"\n")
                    progress_file.flush()
                return
            if where != GRB.Callback.MIPSOL:
                return
            counts["mipsol_calls"] += 1
            active = {(i, j) for (i, j), var in sigma_items
                      if m.cbGetSolution(var) > 0.5}
            check = check_resource_flow(instance, real, active)
            counts["sp1_calls"] += 1
            counts["sp1_seconds"] += check.seconds
            event = dict(call=counts["mipsol_calls"],
                         solver_seconds=float(m.cbGet(GRB.Callback.RUNTIME)),
                         candidate_objective=float(m.cbGet(GRB.Callback.MIPSOL_OBJ)),
                         resource_feasible=bool(check.feasible))
            if not check.feasible:
                if method == "full_nogood":
                    expression = gp.quicksum((1-var if pair in active else var)
                                             for pair, var in nogood_items)
                    m.cbLazy(expression >= 1)
                    counts["cuts_submitted"] += 1
                    counts["cut_nonzeros"] += len(nogood_items)
                    event.update(cut="nogood", support=len(nogood_items))
                    signature = hashlib.sha256(json.dumps(sorted(active),
                        separators=(",", ":")).encode("ascii")).hexdigest()
                    cut_file.write(json.dumps(dict(call=counts["mipsol_calls"],
                        type="nogood", support=len(nogood_items),
                        ordering_sha256=signature))+"\n")
                    cut_file.flush()
                else:
                    selected, stats = core.select_cuts(instance, real, check,
                                                       "witness34", seen)
                    counts["mfs_selection_seconds"] += stats["selection_seconds"]
                    for resource, group, source in selected:
                        terms = core.terms_for_group(sigma, group)
                        if not terms:
                            raise RuntimeError(f"MFS {group} has no ordering terms")
                        m.cbLazy(gp.quicksum(terms) >= 1)
                        seen.add(group)
                        counts["cuts_submitted"] += 1
                        counts["cut_nonzeros"] += len(terms)
                        counts[f"size_{len(group)}_cuts"] += 1
                        cut_file.write(json.dumps(dict(call=counts["mipsol_calls"],
                            resource=resource, activities=group, source=source,
                            support=len(terms)), ensure_ascii=False)+"\n")
                    cut_file.flush()
                    event.update(cut="mfs", cuts=len(selected))
            elif method == "delayed_sp2":
                started = perf_counter()
                value, path = critical_path(instance, active)
                counts["sp2_calls"] += 1
                counts["sp2_seconds"] += perf_counter()-started
                if abs(value-pilot.path_labels(instance, active)[instance.sink, gamma]) > 1e-6:
                    raise RuntimeError("SP2 certificate differs from independent DP")
                candidate_eta = m.cbGetSolution(eta)
                if candidate_eta + 1e-6 < value:
                    support = [pair for pair in path if pair in sigma
                               and pair not in fixed_arcs]
                    coefficient = max(0.0, value-meta["objective_lb0"])
                    m.cbLazy(eta + coefficient*gp.quicksum(1-sigma[pair]
                             for pair in support) >= value)
                    counts["sp2_path_cuts"] += 1
                    counts["cuts_submitted"] += 1
                    counts["cut_nonzeros"] += len(support)+1
                    event.update(cut="sp2_path", path_value=value,
                                 path_arcs=len(path), support=len(support))
                    cut_file.write(json.dumps(dict(call=counts["mipsol_calls"],
                        path=path, path_value=value, coefficient=coefficient,
                        support=len(support)), ensure_ascii=False)+"\n")
                    cut_file.flush()
            callback_file.write(json.dumps(event, ensure_ascii=False)+"\n")
            callback_file.flush()
        except Exception as exc:
            callback_error = f"{type(exc).__name__}: {exc}"
            m.terminate()

    result = dict(run_id=run_id(name, gamma, method), run_version=RUN_VERSION,
                  experiment=experiment, instance=name, gamma=gamma, method=method,
                  seed=SEED, threads=THREADS, time_limit=LIMIT,
                  deviation_scheme=DEVIATION_SCHEME,
                  data_sha256=input_hash(name), code_sha256=fingerprint(),
                  gurobi_version=list(gp.gurobi.version()),
                  python_version=sys.version.split()[0], platform=platform.platform(),
                  physical_cores=psutil.cpu_count(logical=False),
                  logical_cores=psutil.cpu_count(logical=True),
                  total_ram_bytes=psutil.virtual_memory().total,
                  available_ram_at_start_bytes=psutil.virtual_memory().available,
                  scheduler_worker_limit=os.environ.get("COR_WORKER_LIMIT"),
                  scheduler_active_workers_at_launch=os.environ.get("COR_ACTIVE_WORKERS"),
                  sgs_ub=ub, sgs_arc_count=len(arcs),
                  reference_full_run_id=reference["run_id"],
                  reference_full_root_lp=reference["root_lp"],
                  reference_full_root_search_bound=reference.get("root_search_bound"),
                  reference_full_initial_variables=reference["initial_variables"],
                  reference_full_initial_constraints=reference["initial_constraints"],
                  reference_full_initial_nonzeros=reference["initial_nonzeros"],
                  preparation_seconds=prep["preparation_seconds"],
                  own_sgs_seconds=prep["own_sgs_seconds"], **meta, **lp)
    result["root_lp_gap_to_sgs"] = ((ub-lp["root_lp"])/max(abs(ub), 1)
                                    if lp["root_lp"] is not None else None)
    result["delta_root_lp_vs_full"] = (
        lp["root_lp"]-reference["root_lp"]
        if lp["root_lp"] is not None and reference.get("root_lp") is not None else None)
    result["delta_variables_vs_full"] = (
        meta["initial_variables"]-reference["initial_variables"])
    result["delta_constraints_vs_full"] = (
        meta["initial_constraints"]-reference["initial_constraints"])
    if method in ("layered_m_lp", "global_m_lp", "embedded_sp2_path_lp"):
        lp_total_seconds = (lp["root_lp_seconds"]
                            + lp.get("root_lp_path_cut_resolve_seconds", 0.0))
        result.update(status=lp["root_lp_status"], callback_error=None,
                      solver_seconds=lp_total_seconds, objective=lp["root_lp"],
                      final_bound=lp["root_lp"],
                      full_algorithm_seconds=prep["preparation_seconds"]+meta["build_seconds"]+lp_total_seconds,
                      model_build_plus_solver_seconds=meta["build_seconds"]+lp_total_seconds)
        callback_file.close()
        cut_file.close()
        progress_file.close()
    else:
        started = perf_counter()
        try:
            model.optimize(callback)
            root_source = "MIPNODE_root" if root_search_bound is not None else None
            if (root_search_bound is None and model.Status == GRB.OPTIMAL
                    and model.NodeCount <= 1):
                root_search_bound = float(model.ObjBound)
                root_source = "final_bound_root_only"
            result.update(status=int(model.Status),
                          objective=float(model.ObjVal) if model.SolCount else None,
                          final_bound=float(model.ObjBound),
                          final_gap=float(model.MIPGap) if model.SolCount else None,
                          solver_seconds=float(model.Runtime),
                          solver_wall_seconds=perf_counter()-started,
                          node_count=float(model.NodeCount),
                          simplex_iterations=float(model.IterCount),
                          barrier_iterations=float(model.BarIterCount),
                          solution_count=int(model.SolCount),
                          root_search_bound=root_search_bound,
                          root_bound_source=root_source,
                          root_callback_events=root_callback_events,
                          callback_error=callback_error,
                          callback_counts=dict(counts))
            result["root_search_gap_to_sgs"] = ((ub-root_search_bound)/max(abs(ub), 1)
                                                if root_search_bound is not None else None)
        finally:
            callback_file.close()
            cut_file.close()
            progress_file.close()
        shutil.copy2(temp_path / "gurobi.log", out / "gurobi.log")
        log_text = (out / "gurobi.log").read_text(encoding="utf-8", errors="replace")
        result["mip_start_accepted"] = ("User MIP start produced solution" in log_text
                                       or "Loaded user MIP start with objective" in log_text)
        result["full_algorithm_seconds"] = (prep["preparation_seconds"]
            + meta["build_seconds"] + result["solver_wall_seconds"])
        result["model_build_plus_solver_seconds"] = (meta["build_seconds"]
            + result["solver_wall_seconds"])
        result["diagnostic_root_lp_seconds"] = lp["root_lp_seconds"]
        if method != "no_sgs_start" and not result["mip_start_accepted"]:
            raise RuntimeError(f"Gurobi rejected SGS MIP start: {name} {method}")
        if result["objective"] is not None and result["objective"] > ub+1e-5:
            raise RuntimeError("Computed objective worse than certified common SGS UB")
    model.dispose()
    temp_dir.cleanup()
    if callback_error is not None:
        raise RuntimeError(callback_error)
    if (method not in ("layered_m_lp", "global_m_lp", "embedded_sp2_path_lp")
            and result["status"] == GRB.OPTIMAL
            and reference["status"] == GRB.OPTIMAL
            and abs(result["objective"]-reference["objective"]) > 1e-5):
        raise RuntimeError(f"Optimal objective differs from full method: {name} {method}")
    atomic_json(out / "result.json", result)
    print("DONE", experiment, name, gamma, method, result["status"],
          result.get("objective"), result.get("root_lp"), flush=True)
    return result


def run_case(experiment, name, gamma):
    if experiment not in CATALOG or name not in INSTANCES or gamma != 15:
        raise ValueError("Case is outside the frozen experiment design")
    reference = base.valid_result(name, gamma, "cor_witness34")
    if reference is None:
        raise RuntimeError(f"Frozen full-method reference is missing: {name} g{gamma}")
    instance, arcs, ub, prep = base.prepare_case(name, gamma)
    encoded = json.dumps(sorted([list(pair) for pair in arcs]), separators=(",", ":"))
    arc_hash = hashlib.sha256(encoded.encode("utf-8")).hexdigest()
    pair_file = base.PAIRS / f"{name}_g{gamma}_s{SEED}.json"
    manifest = json.loads(pair_file.read_text(encoding="utf-8"))
    if (abs(reference["sgs_ub"]-ub) > 1e-6
            or manifest["sgs_arc_sha256"] != arc_hash
            or manifest["data_sha256"] != input_hash(name)):
        raise RuntimeError(f"Common SGS or input drifted from experiment 1: {name} g{gamma}")
    prepared = (instance, arcs, ub, prep, reference)
    outputs = {}
    for method in CATALOG[experiment]:
        outputs[method] = run_method(experiment, method, name, gamma, prepared)
    if experiment == "bigm":
        layered = outputs["layered_m_lp"]
        global_ = outputs["global_m_lp"]
        if (layered["initial_variables"] != global_["initial_variables"]
                or layered["initial_constraints"] != global_["initial_constraints"]):
            raise RuntimeError(f"M-only paired models differ in vars/rows: {name}")
        if (layered["m_max"] > global_["global_m"]+1e-6
                or (layered["root_lp"] is not None and global_["root_lp"] is not None
                    and layered["root_lp"]+1e-5 < global_["root_lp"])):
            raise RuntimeError(f"Layered M fails expected coefficient/LP ordering: {name}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--experiment", choices=CATALOG, required=True)
    parser.add_argument("--instance", choices=INSTANCES, required=True)
    parser.add_argument("--gamma", type=int, choices=GAMMAS, required=True)
    parser.add_argument("--worker-id", type=int, default=0)
    args = parser.parse_args()
    run_case(args.experiment, args.instance, args.gamma)


if __name__ == "__main__":
    main()
