"""Root-LP ablation for the submitted layered master (not a full solver run).

Variants isolate label bounds from arc/layer-specific M coefficients.
"""
import json
import sys
from pathlib import Path
from time import perf_counter

import gurobipy as gp
from gurobipy import GRB

sys.path.insert(0, str(Path(__file__).resolve().parent / "lib"))
from br_rcpsp_as.io.psplib import load_psplib_sm
from br_rcpsp_as.algorithms.sparsify import construct_pairs
from br_rcpsp_as.algorithms.warm_start import certified_warm_start


def graph_bounds(ins, incumbent):
    nodes = sorted(ins.activities)
    successors = {i: [] for i in nodes}
    predecessors = {i: [] for i in nodes}
    for i, j in ins.arcs:
        successors[i].append(j)
        predecessors[j].append(i)
    order = []
    indegree = {i: len(predecessors[i]) for i in nodes}
    queue = [i for i in nodes if indegree[i] == 0]
    while queue:
        i = queue.pop()
        order.append(i)
        for j in successors[i]:
            indegree[j] -= 1
            if indegree[j] == 0:
                queue.append(j)
    assert len(order) == len(nodes)
    p = {i: ins.activities[i].nominal_duration for i in nodes}
    dev = {i: ins.activities[i].deviation for i in nodes}
    gamma = ins.gamma
    lower = {(i, g): 0.0 for i in nodes for g in range(gamma + 1)}
    for j in order:
        if j == ins.source:
            continue
        for g in range(gamma + 1):
            terms = [lower[i, g] + p[i] for i in predecessors[j]]
            if g:
                terms += [lower[i, g - 1] + p[i] + dev[i] for i in predecessors[j]]
            lower[j, g] = max(terms)
    tail = {(i, g): 0.0 for i in nodes for g in range(gamma + 1)}
    for i in reversed(order):
        if i == ins.sink:
            continue
        for g in range(gamma + 1):
            terms = [p[j] + tail[j, g] for j in successors[i]]
            if g:
                terms += [p[j] + dev[j] + tail[j, g - 1] for j in successors[i]]
            tail[i, g] = max(terms)
    descendants = {i: set() for i in nodes}
    for i in reversed(order):
        for j in successors[i]:
            descendants[i].add(j)
            descendants[i].update(descendants[j])
    upper = {}
    for i in nodes:
        allowed = [h for h in nodes if h not in descendants[i] and h != i and h not in (ins.source, ins.sink)]
        base = sum(p[h] for h in allowed)
        extras = sorted((dev[h] for h in allowed), reverse=True)
        for g in range(gamma + 1):
            structural = base + sum(extras[:g])
            cutoff = incumbent - p[i] - tail[i, gamma - g]
            if g < gamma:
                cutoff = min(cutoff, incumbent - p[i] - dev[i] - tail[i, gamma - g - 1])
            upper[i, g] = min(structural, cutoff)
            if i == ins.source:
                upper[i, g] = 0.0
            assert lower[i, g] <= upper[i, g] + 1e-8, (i, g, lower[i, g], upper[i, g])
    return lower, upper, p, dev, tail


def conditional_network_lb(ins, extra_arc):
    """Robust longest-path bound after forcing one candidate precedence arc."""
    V = sorted(ins.activities)
    successors = {i: [] for i in V}
    indegree = {i: 0 for i in V}
    for i, j in list(ins.arcs) + [extra_arc]:
        successors[i].append(j)
        indegree[j] += 1
    queue = [i for i in V if indegree[i] == 0]
    order = []
    while queue:
        i = queue.pop()
        order.append(i)
        for j in successors[i]:
            indegree[j] -= 1
            if indegree[j] == 0:
                queue.append(j)
    if len(order) != len(V):
        return float("inf")
    gamma = ins.gamma
    label = {(i, g): float("-inf") for i in V for g in range(gamma + 1)}
    for g in range(gamma + 1):
        label[ins.source, g] = 0.0
    for i in order:
        p = ins.activities[i].nominal_duration
        dev = ins.activities[i].deviation
        for j in successors[i]:
            for g in range(gamma + 1):
                label[j, g] = max(label[j, g], label[i, g] + p)
                if g < gamma:
                    label[j, g + 1] = max(label[j, g + 1], label[i, g] + p + dev)
    return label[ins.sink, gamma]


def network_fixed_arcs(ins, incumbent):
    V = [i for i in sorted(ins.activities) if i not in (ins.source, ins.sink)]
    successors = {i: [] for i in ins.activities}
    for i, j in ins.arcs:
        successors[i].append(j)
    reach = {i: set() for i in ins.activities}
    for i in ins.activities:
        stack = list(successors[i])
        while stack:
            j = stack.pop()
            if j not in reach[i]:
                reach[i].add(j)
                stack.extend(successors[j])
    fixed = set()
    for i in V:
        for j in V:
            if i != j and j not in reach[i] and i not in reach[j]:
                if conditional_network_lb(ins, (i, j)) > incumbent + 1e-7:
                    fixed.add((i, j))
    return fixed


def root_lp(ins, incumbent, variant):
    start = perf_counter()
    V = sorted(ins.activities)
    G = range(ins.gamma + 1)
    L, U, p, dev, tail = graph_bounds(ins, incumbent)
    global_m = sum(p[i] + dev[i] for i in V)
    model = gp.Model(variant)
    model.Params.OutputFlag = 0
    model.Params.Threads = 1
    model.Params.Method = 1
    sigma = model.addVars(((i, j) for i in V for j in V if i != j), lb=0, ub=1, name="sigma")
    fixed = network_fixed_arcs(ins, incumbent) if variant == "layered_m_network_fix" else set()
    for i, j in fixed:
        sigma[i, j].UB = 0.0
    if variant == "global_original":
        d = model.addVars(V, G, lb=0, name="d")
    else:
        d = model.addVars(V, G, lb=0, name="d")
        for i in V:
            for g in G:
                d[i, g].LB = L[i, g]
                d[i, g].UB = U[i, g]
    eta = model.addVar(lb=L[ins.sink, ins.gamma], ub=incumbent, name="eta")
    model.setObjective(eta, GRB.MINIMIZE)
    model.addConstrs(d[ins.source, g] == 0 for g in G)
    model.addConstr(eta >= d[ins.sink, ins.gamma])
    model.addConstrs(sigma[i, j] == 1 for i, j in ins.arcs)
    model.addConstrs(sigma[ins.source, i] == 1 for i in V if i != ins.source)
    model.addConstrs(sigma[i, ins.sink] == 1 for i in V if i != ins.sink)
    model.addConstrs(sigma[i, ins.source] == 0 for i in V if i != ins.source)
    model.addConstrs(sigma[ins.sink, i] == 0 for i in V if i != ins.sink)
    model.addConstrs(sigma[i, j] + sigma[j, i] <= 1 for i in V for j in V if i < j)
    model.addConstrs(sigma[i, h] >= sigma[i, j] + sigma[j, h] - 1
                     for i in V for j in V for h in V if i != j and j != h and i != h)
    real = [i for i in V if i not in (ins.source, ins.sink)]
    conflict = 0
    for ix, i in enumerate(real):
        for j in real[ix + 1:]:
            if any(ins.activities[i].demand[k] + ins.activities[j].demand[k] > ins.capacities[k]
                   for k in range(len(ins.capacities))):
                model.addConstr(sigma[i, j] + sigma[j, i] >= 1)
                conflict += 1
    coeffs = []
    bold_coeffs = []
    for i in V:
        for j in V:
            if i == j:
                continue
            for g in G:
                m = global_m if variant not in ("layered_m", "layered_m_network_fix") else max(0, U[i, g] + p[i] - L[j, g])
                model.addConstr(d[j, g] >= d[i, g] + p[i] - m * (1 - sigma[i, j]))
                coeffs.append(m)
                bold_coeffs.append(incumbent - tail[i, 0] - L[j, 0])
                if g < ins.gamma:
                    m = global_m if variant not in ("layered_m", "layered_m_network_fix") else max(0, U[i, g] + p[i] + dev[i] - L[j, g + 1])
                    model.addConstr(d[j, g + 1] >= d[i, g] + p[i] + dev[i] - m * (1 - sigma[i, j]))
                    coeffs.append(m)
                    bold_coeffs.append(incumbent - tail[i, 0] - L[j, 0])
    model.update()
    build = perf_counter() - start
    solve_start = perf_counter()
    model.optimize()
    assert model.Status == GRB.OPTIMAL, model.Status
    return dict(variant=variant, root_lp=model.ObjVal, build_seconds=build,
                lp_seconds=perf_counter() - solve_start, variables=model.NumVars,
                constraints=model.NumConstrs, static_pairs=conflict,
                network_fixed_zero=len(fixed),
                max_m=max(coeffs), mean_m=sum(coeffs) / len(coeffs),
                mean_bold_m=sum(bold_coeffs) / len(bold_coeffs),
                max_bold_m=max(bold_coeffs),
                m_exceeds_bold=sum(a > b + 1e-7 for a, b in zip(coeffs, bold_coeffs)) if variant in ("layered_m", "layered_m_network_fix") else None,
                global_m=global_m, incumbent=incumbent,
                root_gap_pct=100 * (incumbent - model.ObjVal) / incumbent)


def main():
    data = Path(__import__('os').environ['PSPLIB_ROOT']) / 'j30.sm'
    rows = []
    for k in range(1, 11):
        name = f"j301_{k}.sm"
        ins = load_psplib_sm(data / name, alpha=0.5, rho=0.1)
        warm = certified_warm_start(ins, construct_pairs(ins, sparse=True), time_limit=5.0)
        assert warm is not None
        incumbent = warm.robust_value
        for variant in ("global_original", "global_with_bounds", "layered_m", "layered_m_network_fix"):
            row = dict(instance=name, gamma=ins.gamma, **root_lp(ins, incumbent, variant))
            rows.append(row)
            print(json.dumps(row), flush=True)
    out = Path(__file__).with_name("layered_big_m_root_probe_results.json")
    out.write_text(json.dumps(rows, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
