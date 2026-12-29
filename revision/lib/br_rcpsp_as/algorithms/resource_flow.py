from __future__ import annotations

from dataclasses import dataclass
from time import perf_counter

from br_rcpsp_as.algorithms.graph import topological_order, transitive_closure
from br_rcpsp_as.algorithms.maxflow import Dinic
from br_rcpsp_as.schema import Instance


@dataclass(frozen=True)
class ResourceCheck:
    feasible: bool
    failed_resource: int | None
    flow_value: int | None
    required_value: int | None
    reachability: frozenset[tuple[int, int]]
    seconds: float


def active_graph(
    instance: Instance, selected: set[int], extension_arcs: set[tuple[int, int]]
) -> tuple[set[int], set[tuple[int, int]]]:
    nodes = {instance.source, instance.sink} | set(selected)
    arcs = {
        (i, j) for i, j in instance.arcs if i in nodes and j in nodes
    } | {
        (i, j) for i, j in extension_arcs if i in nodes and j in nodes
    }
    topological_order(nodes, arcs)
    return nodes, arcs


def _dinic_resource(
    instance: Instance,
    selected: set[int],
    reachability: set[tuple[int, int]],
    resource: int,
) -> tuple[int, int]:
    capacity = instance.capacities[resource]
    demand = {i: instance.activities[i].demand[resource] for i in selected}
    required = capacity + sum(demand.values())
    left = [instance.source] + sorted(i for i in selected if demand[i] > 0)
    right = sorted(i for i in selected if demand[i] > 0) + [instance.sink]

    def q(i: int) -> int:
        return capacity if i in {instance.source, instance.sink} else demand[i]

    network = Dinic()
    source, sink = ("s",), ("t",)
    for i in left:
        if q(i) > 0:
            network.add_edge(source, ("L", i), q(i))
    for j in right:
        if q(j) > 0:
            network.add_edge(("R", j), sink, q(j))
    for i in left:
        for j in right:
            if (i, j) in reachability:
                network.add_edge(("L", i), ("R", j), min(q(i), q(j)))
    return network.max_flow(source, sink), required


def _lp_resource(
    instance: Instance,
    selected: set[int],
    reachability: set[tuple[int, int]],
    resource: int,
) -> tuple[int, int]:
    """LP-SP1 ablation. The feasible region is the same bipartite flow network."""
    try:
        import gurobipy as gp
        from gurobipy import GRB
    except ImportError as exc:  # pragma: no cover - depends on licensed optional package
        raise RuntimeError("LP-SP1 requires gurobipy") from exc
    capacity = instance.capacities[resource]
    demand = {i: instance.activities[i].demand[resource] for i in selected}
    required = capacity + sum(demand.values())
    left = [instance.source] + sorted(i for i in selected if demand[i] > 0)
    right = sorted(i for i in selected if demand[i] > 0) + [instance.sink]

    def q(i: int) -> int:
        return capacity if i in {instance.source, instance.sink} else demand[i]

    transfer = [(i, j) for i in left for j in right if (i, j) in reachability]
    model = gp.Model("P1_LP")
    model.Params.OutputFlag = 0
    flow = model.addVars(transfer, lb=0.0, name="f")
    for i in left:
        model.addConstr(gp.quicksum(flow[i, j] for u, j in transfer if u == i) <= q(i))
    for j in right:
        model.addConstr(gp.quicksum(flow[i, j] for i, v in transfer if v == j) <= q(j))
    model.setObjective(gp.quicksum(flow[pair] for pair in transfer), GRB.MAXIMIZE)
    model.optimize()
    return int(round(model.ObjVal)), required


def check_resource_flow(
    instance: Instance,
    selected: set[int],
    extension_arcs: set[tuple[int, int]],
    oracle: str = "dinic",
) -> ResourceCheck:
    """Algorithm P1; resources are checked in ascending index order."""
    started = perf_counter()
    nodes, arcs = active_graph(instance, selected, extension_arcs)
    reachability = transitive_closure(nodes, arcs)
    for k in range(instance.resource_count):
        if not any(instance.activities[i].demand[k] > 0 for i in selected):
            continue
        if oracle == "dinic":
            value, required = _dinic_resource(instance, selected, reachability, k)
        elif oracle == "lp":
            value, required = _lp_resource(instance, selected, reachability, k)
        else:
            raise ValueError(f"unknown P1 oracle: {oracle}")
        if value < required:
            return ResourceCheck(
                feasible=False,
                failed_resource=k,
                flow_value=value,
                required_value=required,
                reachability=frozenset(reachability),
                seconds=perf_counter() - started,
            )
    return ResourceCheck(
        feasible=True,
        failed_resource=None,
        flow_value=None,
        required_value=None,
        reachability=frozenset(reachability),
        seconds=perf_counter() - started,
    )
