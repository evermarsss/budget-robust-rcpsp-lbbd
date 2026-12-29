from __future__ import annotations

from dataclasses import dataclass

from br_rcpsp_as.algorithms.graph import adjacency, topological_order
from br_rcpsp_as.schema import Instance


@dataclass(frozen=True)
class RobustPathResult:
    value: float
    path: tuple[int, ...]
    deviated_activities: tuple[int, ...]
    exact_labels: dict[tuple[int, int], float]
    at_most_labels: dict[tuple[int, int], float]


def robust_longest_path(
    instance: Instance,
    selected: set[int],
    extension_arcs: set[tuple[int, int]],
    gamma: int | None = None,
) -> RobustPathResult:
    """Algorithm P2: exact-budget DP plus at-most layered labels."""
    gamma = instance.gamma if gamma is None else int(gamma)
    active = {instance.source, instance.sink} | set(selected)
    arcs = {
        (i, j)
        for i, j in instance.arcs
        if i in active and j in active
    } | {
        (i, j)
        for i, j in extension_arcs
        if i in active and j in active
    }
    order = topological_order(active, arcs)
    out = adjacency(active, arcs)
    neg_inf = float("-inf")
    labels = {(i, g): neg_inf for i in active for g in range(gamma + 1)}
    predecessor: dict[tuple[int, int], tuple[int, int, bool]] = {}
    labels[(instance.source, 0)] = 0.0
    for i in order:
        activity = instance.activities[i]
        for j in out[i]:
            for g in range(gamma + 1):
                base = labels[(i, g)]
                if base == neg_inf:
                    continue
                nominal = base + activity.nominal_duration
                if nominal > labels[(j, g)]:
                    labels[(j, g)] = nominal
                    predecessor[(j, g)] = (i, g, False)
                if i not in {instance.source, instance.sink} and g < gamma:
                    deviated = nominal + activity.deviation
                    if deviated > labels[(j, g + 1)]:
                        labels[(j, g + 1)] = deviated
                        predecessor[(j, g + 1)] = (i, g, True)
    best_g = max(range(gamma + 1), key=lambda g: labels[(instance.sink, g)])
    value = labels[(instance.sink, best_g)]
    if value == neg_inf:
        raise ValueError("sink is unreachable in the selected graph")
    path_rev = [instance.sink]
    deviated_ids: list[int] = []
    state = (instance.sink, best_g)
    while state != (instance.source, 0):
        previous = predecessor.get(state)
        if previous is None:
            raise RuntimeError("incomplete robust-path predecessor certificate")
        i, g, used_deviation = previous
        if used_deviation:
            deviated_ids.append(i)
        path_rev.append(i)
        state = (i, g)
    at_most: dict[tuple[int, int], float] = {}
    for i in active:
        running = neg_inf
        for g in range(gamma + 1):
            running = max(running, labels[(i, g)])
            at_most[(i, g)] = running
    return RobustPathResult(
        value=value,
        path=tuple(reversed(path_rev)),
        deviated_activities=tuple(reversed(deviated_ids)),
        exact_labels=labels,
        at_most_labels=at_most,
    )
