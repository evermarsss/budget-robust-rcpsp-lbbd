"""J30 Γ=5/10 paired pilot. Author function is extracted unchanged by AST."""
from __future__ import annotations

import argparse
import ast
import json
import math
import sys
from pathlib import Path
from time import perf_counter

import gurobipy as gp
from gurobipy import GRB

HERE = Path(__file__).resolve().parent
FRAGMENTS = HERE.parent
AUTHOR = FRAGMENTS / "bold2021_author_source" / "two-stage-robust-RCPSP-master" / "code"
AS_CODE = FRAGMENTS / "lib"
DATA = Path(__import__('os').environ['PSPLIB_ROOT']) / 'j30.sm'
sys.path[:0] = [str(AUTHOR), str(AS_CODE), str(FRAGMENTS)]

from load_instance import load_instance
from warm_start import get_warm_start, init_Y
from br_rcpsp_as.schema import Activity, Instance
from br_rcpsp_as.algorithms.resource_flow import check_resource_flow
from br_rcpsp_as.algorithms.mfs import separate_mfs, maximum_weight_antichain
from br_rcpsp_as.algorithms.graph import transitive_closure
from layered_big_m_root_probe import graph_bounds, network_fixed_arcs


def as_instance(project, gamma):
    activities = {
        i: Activity(i, int(project.act[i].d), math.ceil(project.act[i].d / 2),
                    tuple(int(x) for x in project.act[i].r) if 0 < i <= project.n
                    else (0,) * len(project.R), mandatory=True)
        for i in project.V
    }
    instance = Instance(project.name, tuple(project.R), activities, tuple(map(tuple, project.E)),
                        0, project.n + 1, gamma=gamma)
    instance.validate()
    return instance


def path_labels(instance, selected_arcs):
    nodes = sorted(instance.activities)
    succ = {i: [] for i in nodes}
    indeg = {i: 0 for i in nodes}
    for i, j in set(instance.arcs) | set(selected_arcs):
        succ[i].append(j)
        indeg[j] += 1
    queue = [i for i in nodes if indeg[i] == 0]
    labels = {(i, g): -1e9 for i in nodes for g in range(instance.gamma + 1)}
    for g in range(instance.gamma + 1):
        labels[instance.source, g] = 0
    count = 0
    while queue:
        i = queue.pop()
        count += 1
        p = instance.activities[i].nominal_duration
        dev = instance.activities[i].deviation
        for j in succ[i]:
            for g in range(instance.gamma + 1):
                labels[j, g] = max(labels[j, g], labels[i, g] + p)
                if g:
                    labels[j, g] = max(labels[j, g], labels[i, g - 1] + p + dev)
            indeg[j] -= 1
            if indeg[j] == 0:
                queue.append(j)
    assert count == len(nodes), "SGS precedence graph has a cycle"
    return labels


class TrackedModel(gp.Model):
    def __init__(self, name):
        super().__init__(name)
        self.Params.OutputFlag = 0
        self._built_at = perf_counter()
        self._build_seconds = None
        self._root_bound = None
        self._root_lp = None
        self._root_lp_seconds = None

    def optimize(self, callback=None):
        self.update()
        self._build_seconds = perf_counter() - self._built_at
        started = perf_counter()
        relaxation = self.relax()
        relaxation.Params.OutputFlag = 0
        relaxation.Params.Threads = 4
        relaxation.optimize()
        self._root_lp_seconds = perf_counter() - started
        self._root_lp = relaxation.ObjVal if relaxation.Status == GRB.OPTIMAL else None
        relaxation.dispose()

        def watch(model, where):
            if where == GRB.Callback.MIPNODE:
                nodes = model.cbGet(GRB.Callback.MIPNODE_NODCNT)
                if nodes < 0.5:
                    self._root_bound = model.cbGet(GRB.Callback.MIPNODE_OBJBND)
            if callback:
                callback(model, where)

        return super().optimize(watch)


def author_function(log_file=None):
    path = AUTHOR / "warmstart_model_trans.py"
    tree = ast.parse(path.read_text())
    function = next(node for node in tree.body if isinstance(node, ast.FunctionDef)
                    and node.name == "warmstart_model_trans")
    capture = {}

    def factory(name):
        capture["model"] = TrackedModel(name)
        if log_file is not None:
            capture["model"].Params.OutputFlag = 1
            capture["model"].Params.LogToConsole = 0
            capture["model"].Params.LogFile = str(log_file)
        return capture["model"]

    namespace = {"Model": factory, "GRB": GRB, "quicksum": gp.quicksum, "math": math}
    exec(compile(ast.Module(body=[function], type_ignores=[]), str(path), "exec"), namespace)
    return namespace["warmstart_model_trans"], capture


def baseline(project, gamma, warm, limit, log_file=None):
    run, capture = author_function(log_file=log_file)
    started = perf_counter()
    try:
        run(project, gamma, warm, limit)
        error = None
    except Exception as exc:
        error = f"{type(exc).__name__}: {exc}"
    elapsed = perf_counter() - started
    if "model" not in capture:
        raise RuntimeError(f"Author model creation failed: {error}")
    model = capture["model"]
    result = dict(variant="bold_author_warm_trans", status=model.Status,
                  objective=model.ObjVal if model.SolCount else None,
                  final_bound=model.ObjBound if model.Status != GRB.LOADED else None,
                  gap=model.MIPGap if model.SolCount else None,
                  solver_seconds=model.Runtime, total_seconds=elapsed,
                  build_seconds=model._build_seconds, root_lp=model._root_lp,
                  root_lp_seconds=model._root_lp_seconds, root_mip_bound=model._root_bound,
                  variables=model.NumVars, constraints=model.NumConstrs,
                  binary_vars=model.NumBinVars, integer_vars=model.NumIntVars,
                  nodes=model.NodeCount if model.Status != GRB.LOADED else None, error=error)
    model.dispose()
    return result


def build_cor(instance, sgs_arcs, incumbent, variant):
    start = perf_counter()
    nodes = sorted(instance.activities)
    real = list(instance.real_activity_ids)
    gamma = instance.gamma
    G = range(gamma + 1)
    mfs_final = variant in {"mfs_raw", "mfs_min1", "mfs_min2", "mfs_min4"}
    bounded = variant not in {"static_global", "no_static_global"}
    fixed = variant in {"static_fixed", "static_layer"} or mfs_final
    layered = variant == "static_layer" or mfs_final
    L, U, p, dev, _ = graph_bounds(instance, incumbent)
    network_zero = network_fixed_arcs(instance, incumbent) if fixed else set()
    # An absent directed variable represents a certified zero. This reduces the
    # actual Gurobi model size; associated inactive rows are omitted as well.
    pairs = [(i, j) for i in nodes for j in nodes if i != j and (i, j) not in network_zero]
    model = gp.Model(f"{instance.name}_{gamma}_{variant}")
    model.Params.OutputFlag = 0
    model.Params.Threads = 4
    model.Params.LazyConstraints = 1
    sigma = model.addVars(pairs, vtype=GRB.BINARY, name="sigma")

    def x(i, j):
        return sigma[i, j] if (i, j) in sigma else 0

    d = model.addVars(nodes, G, lb=0, vtype=GRB.CONTINUOUS, name="d")
    if bounded:
        for i in nodes:
            for g in G:
                d[i, g].LB = L[i, g]
                d[i, g].UB = U[i, g]
    eta = model.addVar(lb=L[instance.sink, gamma], ub=incumbent, name="eta")
    model.setObjective(eta, GRB.MINIMIZE)
    for g in G:
        model.addConstr(d[instance.source, g] == 0)
    model.addConstr(eta >= d[instance.sink, gamma])
    for i, j in instance.arcs:
        model.addConstr(x(i, j) == 1)
    for i in nodes:
        if i != instance.source:
            model.addConstr(x(instance.source, i) == 1)
            model.addConstr(x(i, instance.source) == 0)
        if i != instance.sink:
            model.addConstr(x(i, instance.sink) == 1)
            model.addConstr(x(instance.sink, i) == 0)
    for a, i in enumerate(nodes):
        for j in nodes[a + 1:]:
            if (i, j) in sigma and (j, i) in sigma:
                model.addConstr(x(i, j) + x(j, i) <= 1)
    for i in nodes:
        for j in nodes:
            if i == j or (i, j) not in sigma:
                continue
            for h in nodes:
                if h in (i, j) or (j, h) not in sigma:
                    continue
                model.addConstr(x(i, h) >= x(i, j) + x(j, h) - 1)
    static_pairs = 0
    if variant != "no_static_global":
        for a, i in enumerate(real):
            for j in real[a + 1:]:
                if any(instance.activities[i].demand[k] + instance.activities[j].demand[k]
                       > instance.capacities[k] for k in range(instance.resource_count)):
                    model.addConstr(x(i, j) + x(j, i) >= 1)
                    static_pairs += 1
    global_m = sum(p[i] + dev[i] for i in nodes)
    for i, j in pairs:
        for g in G:
            m = max(0, U[i, g] + p[i] - L[j, g]) if layered else global_m
            model.addConstr(d[j, g] >= d[i, g] + p[i] - m * (1 - x(i, j)))
            if g < gamma:
                m = max(0, U[i, g] + p[i] + dev[i] - L[j, g + 1]) if layered else global_m
                model.addConstr(d[j, g + 1] >= d[i, g] + p[i] + dev[i] - m * (1 - x(i, j)))
    for i, j in pairs:
        sigma[i, j].Start = int((i, j) in sgs_arcs)
    labels = path_labels(instance, sgs_arcs)
    for i in nodes:
        for g in G:
            d[i, g].Start = labels[i, g]
    eta.Start = labels[instance.sink, gamma]
    model.update()
    build_seconds = perf_counter() - start
    return model, sigma, eta, dict(build_seconds=build_seconds,
                                   variables=model.NumVars, constraints=model.NumConstrs,
                                   binary_vars=model.NumBinVars, integer_vars=model.NumIntVars,
                                   network_zero=len(network_zero), static_pairs=static_pairs,
                                   global_m=global_m)


def _minimize_antichain(instance, raw, resource, descending=False):
    """Inclusion minimality needs only demand sums after one min-cut."""
    chosen = set(raw)
    capacity = instance.capacities[resource]
    weight = sum(instance.activities[i].demand[resource] for i in chosen)
    order = sorted(chosen, key=lambda i: (instance.activities[i].demand[resource], i),
                   reverse=descending)
    for i in order:
        demand = instance.activities[i].demand[resource]
        if weight - demand > capacity:
            chosen.remove(i)
            weight -= demand
    assert weight > capacity
    assert all(weight - instance.activities[i].demand[resource] <= capacity for i in chosen)
    return tuple(sorted(chosen))


def mfs_pool(instance, selected, reachability, failed_resource, limit, raw=False):
    """Bounded pool of distinct validated overloaded antichains.

    Tries the failed resource first, then other resources, then exclusions.
    One max-weight antichain call produces both deletion-order variants.
    """
    resources = [failed_resource] + [k for k in range(instance.resource_count)
                                     if k != failed_resource]
    pending = [(k, frozenset()) for k in resources]
    seen_exclusions = set()
    output = []
    attempts = 0
    max_attempts = max(8, 6 * limit)
    while pending and len(output) < limit and attempts < max_attempts:
        resource, excluded = pending.pop(0)
        if (resource, excluded) in seen_exclusions:
            continue
        seen_exclusions.add((resource, excluded))
        raw_set = maximum_weight_antichain(instance, selected, reachability,
                                           resource, set(excluded))
        attempts += 1
        capacity = instance.capacities[resource]
        weight = sum(instance.activities[i].demand[resource] for i in raw_set)
        if weight <= capacity:
            continue
        if raw:
            return [(resource, tuple(sorted(raw_set)))], attempts
        for descending in (False, True):
            activities = _minimize_antichain(instance, raw_set, resource, descending)
            if any(set(old).issubset(activities) for _, old in output):
                continue
            output = [(k, old) for k, old in output
                      if not set(activities).issubset(old)]
            output.append((resource, activities))
            if len(output) >= limit:
                break
        for activity in sorted(raw_set):
            pending.append((resource, excluded | {activity}))
    if not output:
        raise RuntimeError("failed resource yielded no overloaded antichain")
    return output[:limit], attempts


def cor_run(instance, sgs_arcs, incumbent, variant, limit, use_start=True, log_file=None):
    model, sigma, eta, meta = build_cor(instance, sgs_arcs, incumbent, variant)
    if not use_start:
        for variable in model.getVars():
            variable.Start = GRB.UNDEFINED
    if log_file is not None:
        model.Params.LogFile = str(log_file)
        model.Params.OutputFlag = 1
        model.Params.LogToConsole = 0
    all_real = set(instance.real_activity_ids)
    stats = dict(mipsol_calls=0, resource_checks=0, mfs_cuts=0, mfs_max_size=0,
                 resource_seconds=0.0, mfs_seconds=0.0, mfs_candidates=0,
                 mfs_cut_nnz=0, callback_error=None)
    root_bound = None
    model._seen_mfs = set()

    def callback(m, where):
        nonlocal root_bound
        if where == GRB.Callback.MIPNODE and m.cbGet(GRB.Callback.MIPNODE_NODCNT) < 0.5:
            root_bound = m.cbGet(GRB.Callback.MIPNODE_OBJBND)
        if where != GRB.Callback.MIPSOL:
            return
        try:
            stats["mipsol_calls"] += 1
            arcs = {(i, j) for (i, j), var in sigma.items() if m.cbGetSolution(var) > 0.5}
            check = check_resource_flow(instance, all_real, arcs)
            stats["resource_checks"] += 1
            stats["resource_seconds"] += check.seconds
            if not check.feasible:
                mfs_started = perf_counter()
                if variant.startswith("mfs_"):
                    limit_count = {"mfs_raw": 1, "mfs_min1": 1,
                                   "mfs_min2": 2, "mfs_min4": 4}[variant]
                    certificates, candidate_count = mfs_pool(
                        instance, all_real, set(check.reachability),
                        int(check.failed_resource), limit_count,
                        raw=(variant == "mfs_raw"))
                    stats["mfs_candidates"] += candidate_count
                else:
                    cert = separate_mfs(instance, all_real, set(check.reachability), check.failed_resource)
                    certificates = [(cert.resource, cert.activities)]
                    stats["mfs_candidates"] += 1
                stats["mfs_seconds"] += perf_counter() - mfs_started
                for key in certificates:
                    resource, activities = key
                    terms = [sigma[a, b]
                             for q, i in enumerate(activities)
                             for j in activities[q + 1:]
                             for a, b in ((i, j), (j, i))
                             if (a, b) in sigma]
                    if not terms:
                        raise RuntimeError(f"MFS {key} has no available ordering variable")
                    m.cbLazy(gp.quicksum(terms) >= 1)
                    model._seen_mfs.add(key)
                    stats["mfs_cuts"] += 1
                    stats["mfs_cut_nnz"] += len(terms)
                    stats["mfs_max_size"] = max(stats["mfs_max_size"], len(activities))
        except Exception as exc:
            stats["callback_error"] = f"{type(exc).__name__}: {exc}"
            m.terminate()

    relax_start = perf_counter()
    relaxation = model.relax()
    relaxation.Params.OutputFlag = 0
    relaxation.Params.Threads = 4
    relaxation.optimize()
    root_lp = relaxation.ObjVal if relaxation.Status == GRB.OPTIMAL else None
    root_lp_seconds = perf_counter() - relax_start
    relaxation.dispose()
    model.Params.TimeLimit = limit
    model.optimize(callback)
    result = dict(variant=variant, status=model.Status,
                  objective=model.ObjVal if model.SolCount else None,
                  final_bound=model.ObjBound if model.Status != GRB.LOADED else None,
                  gap=model.MIPGap if model.SolCount else None,
                  solver_seconds=model.Runtime, total_seconds=meta["build_seconds"] + root_lp_seconds + model.Runtime,
                  root_lp=root_lp, root_lp_seconds=root_lp_seconds,
                  root_mip_bound=root_bound, nodes=model.NodeCount,
                  unique_mfs=len(model._seen_mfs), **meta, **stats)
    model.dispose()
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--first", type=int, default=1)
    parser.add_argument("--last", type=int, default=10)
    parser.add_argument("--gammas", type=int, nargs="+", default=[5, 10])
    parser.add_argument("--limit", type=float, default=30)
    parser.add_argument("--variants", nargs="+", default=["bold_author_warm_trans", "static_global",
                                                      "static_bounds", "static_fixed", "static_layer"])
    args = parser.parse_args()
    output = HERE / "results.jsonl"
    previous = set()
    if output.exists():
        for line in output.read_text().splitlines():
            row = json.loads(line)
            if row.get("status") is not None and not row.get("error") and not row.get("callback_error"):
                previous.add((row["instance"], row["gamma"], row["variant"], row["time_limit"]))
    for idx in range(args.first, args.last + 1):
        path = DATA / f"j301_{idx}.sm"
        project = load_instance(str(path))
        for gamma in args.gammas:
            started = perf_counter()
            warm = get_warm_start(project, gamma)
            warm_seconds = perf_counter() - started
            ins = as_instance(project, gamma)
            sgs_arcs = set(init_Y(project, gamma))
            reach = transitive_closure(set(ins.activities), sgs_arcs)
            check = check_resource_flow(ins, set(ins.real_activity_ids), reach)
            assert check.feasible, f"Author SGS infeasible: {path.name}, Γ={gamma}"
            labels = path_labels(ins, sgs_arcs)
            incumbent = labels[ins.sink, gamma]
            assert incumbent <= warm["S"][ins.sink][gamma] + 1e-6
            for variant in args.variants:
                key = (path.stem, gamma, variant, args.limit)
                if key in previous:
                    continue
                print(f"START {path.stem} Γ={gamma} {variant}", flush=True)
                started = perf_counter()
                try:
                    if variant == "bold_author_warm_trans":
                        result = baseline(project, gamma, warm, args.limit)
                    else:
                        result = cor_run(ins, sgs_arcs, incumbent, variant, args.limit)
                    result.update(instance=path.stem, gamma=gamma, time_limit=args.limit,
                                  warm_seconds=warm_seconds, common_sgs_ub=incumbent,
                                  author_warm_ub=warm["S"][ins.sink][gamma],
                                  wall_seconds=perf_counter() - started)
                except Exception as exc:
                    result = dict(instance=path.stem, gamma=gamma, variant=variant,
                                  time_limit=args.limit, error=f"{type(exc).__name__}: {exc}")
                with output.open("a", encoding="utf-8") as stream:
                    stream.write(json.dumps(result, ensure_ascii=False) + "\n")
                print("DONE", json.dumps({k: result.get(k) for k in
                      ("instance", "gamma", "variant", "status", "objective", "final_bound", "root_lp", "solver_seconds", "error")},
                      ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
