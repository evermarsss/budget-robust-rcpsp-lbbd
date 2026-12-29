from __future__ import annotations

from dataclasses import dataclass
from collections import Counter
from itertools import product
from time import perf_counter

from br_rcpsp_as.algorithms.graph import adjacency, topological_order, transitive_closure
from br_rcpsp_as.algorithms.resource_flow import check_resource_flow
from br_rcpsp_as.algorithms.robust_path import robust_longest_path
from br_rcpsp_as.algorithms.sparsify import SparseArcResult
from br_rcpsp_as.schema import Instance


@dataclass(frozen=True)
class WarmStart:
    chosen_alternatives: frozenset[str]
    selected: frozenset[int]
    extension_arcs: frozenset[tuple[int, int]]
    robust_value: float
    start_times: dict[int, int]
    resource_flow: dict[tuple[int, int, int], int]
    layered_labels: dict[tuple[int, int], float]
    seconds: float


def _structure_candidates(instance: Instance, limit: int = 8) -> list[tuple[frozenset[str], set[int]]]:
    mandatory = set(instance.mandatory_activities())
    if not instance.choice_blocks:
        return [(frozenset(), mandatory)]
    combinations = product(*(block.alternatives for block in instance.choice_blocks))
    scored = []
    for choice in combinations:
        chosen = {alt.id for alt in choice}
        if any(not set(alt.implies).issubset(chosen) for alt in choice):
            continue
        selected = mandatory | {i for alt in choice for i in alt.activities}
        duration = sum(
            instance.activities[i].nominal_duration + instance.activities[i].deviation
            for i in selected
        )
        energy = sum(
            (instance.activities[i].nominal_duration + instance.activities[i].deviation)
            * sum(
                demand / capacity
                for demand, capacity in zip(instance.activities[i].demand, instance.capacities)
            )
            for i in selected
        )
        bottleneck = max(
            (
                sum(
                    (instance.activities[i].nominal_duration + instance.activities[i].deviation)
                    * instance.activities[i].demand[k]
                    / instance.capacities[k]
                    for i in selected
                )
                for k in range(instance.resource_count)
            ),
            default=0.0,
        )
        scored.append(((duration, energy, bottleneck, len(selected), tuple(sorted(chosen))), frozenset(chosen), selected))
        if len(scored) > 100_000:
            raise ValueError("warm-start structure enumeration exceeds 100,000 combinations")
    if not scored:
        raise ValueError("no selection-feasible project structure")
    orders = [
        sorted(scored, key=lambda row, p=p: (row[0][p], row[0][-1]))
        for p in range(4)
    ]
    result: list[tuple[frozenset[str], set[int]]] = []
    seen: set[frozenset[str]] = set()
    for rank in range(max(len(values) for values in orders)):
        for values in orders:
            if rank >= len(values):
                continue
            _, chosen, selected = values[rank]
            if chosen not in seen:
                seen.add(chosen)
                result.append((chosen, set(selected)))
                if len(result) == limit:
                    return result
    return result


def _serial_schedule(instance: Instance, selected: set[int], rule: int) -> dict[int, int]:
    active = {instance.source, instance.sink} | selected
    arcs = {(i, j) for i, j in instance.arcs if i in active and j in active}
    topological_order(active, arcs)
    predecessors = {i: set() for i in active}
    successors = adjacency(active, arcs)
    for i, j in arcs:
        predecessors[j].add(i)
    reach = transitive_closure(active, arcs)
    successor_count = {i: sum(1 for u, _ in reach if u == i) for i in active}
    adjusted = {
        i: instance.activities[i].nominal_duration + instance.activities[i].deviation
        for i in active
    }
    rank = {i: adjusted[i] for i in active}
    order = topological_order(active, arcs)
    for i in reversed(order):
        if successors[i]:
            rank[i] = adjusted[i] + max(rank[j] for j in successors[i])
    resource_score = {
        i: sum(
            demand / capacity
            for demand, capacity in zip(instance.activities[i].demand, instance.capacities)
        )
        for i in active
    }
    earliest = {i: 0.0 for i in active}
    for i in order:
        if predecessors[i]:
            earliest[i] = max(earliest[j] + adjusted[j] for j in predecessors[i])
    project_length = earliest[instance.sink]
    latest = {i: project_length - adjusted[i] for i in active}
    for i in reversed(order):
        if successors[i]:
            latest[i] = min(latest[j] - adjusted[i] for j in successors[i])
    slack = {i: latest[i] - earliest[i] for i in active}
    scheduled = {instance.source}
    starts = {instance.source: 0}
    finishes = {instance.source: 0}
    horizon = sum(instance.activities[i].nominal_duration for i in selected) + 1
    usage = [[0] * (horizon + 1) for _ in range(instance.resource_count)]
    while len(scheduled) < len(active):
        eligible = [i for i in active - scheduled if predecessors[i].issubset(scheduled)]
        if not eligible:
            raise ValueError("selected original graph is cyclic or disconnected")

        def key(i: int):
            activity = instance.activities[i]
            if rule == 0:
                return (-rank[i], -successor_count[i], i)
            if rule == 1:
                return (-successor_count[i], -rank[i], i)
            if rule == 2:
                return (slack[i], -rank[i], i)
            return (-resource_score[i], -rank[i], i)

        i = min(eligible, key=key)
        earliest = max((finishes[p] for p in predecessors[i]), default=0)
        duration = instance.activities[i].nominal_duration
        start = earliest
        while duration > 0:
            feasible = all(
                usage[k][t] + instance.activities[i].demand[k] <= instance.capacities[k]
                for k in range(instance.resource_count)
                for t in range(start, start + duration)
            )
            if feasible:
                break
            start += 1
        starts[i] = start
        finishes[i] = start + duration
        for k in range(instance.resource_count):
            for t in range(start, start + duration):
                usage[k][t] += instance.activities[i].demand[k]
        scheduled.add(i)
    return starts


def _orient_from_schedule(
    instance: Instance,
    selected: set[int],
    starts: dict[int, int],
    pair_result: SparseArcResult,
) -> tuple[set[tuple[int, int]], dict[tuple[int, int, int], int]]:
    extension: set[tuple[int, int]] = set()
    finishes = {
        i: starts[i] + instance.activities[i].nominal_duration for i in selected
    }
    tokens_by_resource = [
        [{"last": instance.source, "available": 0} for _ in range(capacity)]
        for capacity in instance.capacities
    ]
    jobs = sorted(selected, key=lambda i: (starts[i], finishes[i], i))
    resource_arcs: set[tuple[int, int]] = set()
    resource_flow: Counter[tuple[int, int, int]] = Counter()
    for k, tokens in enumerate(tokens_by_resource):
        for i in jobs:
            demand = instance.activities[i].demand[k]
            available = [
                p for p, token in enumerate(tokens) if token["available"] <= starts[i]
            ]
            available.sort(
                key=lambda p: (-int(tokens[p]["available"]), int(tokens[p]["last"]), p)
            )
            if len(available) < demand:
                raise RuntimeError("SGS/resource-flow decomposition mismatch")
            for p in available[:demand]:
                predecessor = int(tokens[p]["last"])
                resource_flow[k, predecessor, i] += 1
                if predecessor != instance.source:
                    resource_arcs.add((predecessor, i))
                tokens[p]["last"] = i
                tokens[p]["available"] = finishes[i]
        for token in tokens:
            resource_flow[k, int(token["last"]), instance.sink] += 1
    pair_arcs = set(pair_result.directed_arcs)
    active = {instance.source, instance.sink} | selected
    base_arcs = {(i, j) for i, j in instance.arcs if i in active and j in active}
    base_reach = transitive_closure(active, base_arcs)
    for arc in resource_arcs:
        if arc in pair_arcs:
            extension.add(arc)
        elif arc not in base_reach:
            raise RuntimeError(f"resource-flow arc {arc} has no retained or fixed relation")
    for i, j in pair_result.pairs:
        if i not in selected or j not in selected:
            continue
        overloaded = any(
            instance.activities[i].demand[k] + instance.activities[j].demand[k]
            > instance.capacities[k]
            for k in range(instance.resource_count)
        )
        if not overloaded:
            continue
        if finishes[i] <= starts[j]:
            extension.add((i, j))
            extension.discard((j, i))
        elif finishes[j] <= starts[i]:
            extension.add((j, i))
            extension.discard((i, j))
        else:
            raise RuntimeError("SGS overlaps a static binary MFS pair")
    return extension, dict(resource_flow)


def certified_warm_start(
    instance: Instance,
    pair_result: SparseArcResult,
    time_limit: float = 5.0,
    structure_limit: int = 8,
) -> WarmStart | None:
    """Build a certified incumbent with the Appendix SSGS construction.

    ``structure_limit=8`` reproduces the reported paper setting.  A larger
    limit is useful only for small diagnostic instances, where evaluating every
    admissible alternative structure can tighten the safe upper bound used by
    preprocessing.
    """
    started = perf_counter()
    best: WarmStart | None = None
    for chosen, selected in _structure_candidates(instance, limit=structure_limit):
        for rule in range(4):
            if perf_counter() - started > time_limit:
                return best
            starts = _serial_schedule(instance, selected, rule)
            extension, resource_flow = _orient_from_schedule(instance, selected, starts, pair_result)
            check = check_resource_flow(instance, selected, extension)
            if not check.feasible:
                continue
            robust = robust_longest_path(instance, selected, extension)
            candidate = WarmStart(
                chosen_alternatives=chosen,
                selected=frozenset(selected),
                extension_arcs=frozenset(extension),
                robust_value=robust.value,
                start_times=starts,
                resource_flow=resource_flow,
                layered_labels=robust.at_most_labels,
                seconds=perf_counter() - started,
            )
            if best is None or candidate.robust_value < best.robust_value:
                best = candidate
    return best


def apply_warm_start(artifacts, warm_start: WarmStart | None) -> None:
    if warm_start is None:
        return
    for alt_id, variable in artifacts.z.items():
        variable.Start = 1.0 if alt_id in warm_start.chosen_alternatives else 0.0
    for i, variable in artifacts.x.items():
        variable.Start = 1.0 if i in warm_start.selected else 0.0
    for arc, variable in artifacts.sigma.items():
        variable.Start = 1.0 if arc in warm_start.extension_arcs else 0.0
    for key, variable in artifacts.labels.items():
        value = warm_start.layered_labels.get(key, 0.0)
        variable.Start = 0.0 if value == float("-inf") else value
    for key, variable in artifacts.flow.items():
        variable.Start = float(warm_start.resource_flow.get(key, 0))
    artifacts.eta.Start = warm_start.robust_value
