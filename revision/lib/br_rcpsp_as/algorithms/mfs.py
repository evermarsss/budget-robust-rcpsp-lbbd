from __future__ import annotations

from dataclasses import dataclass

from br_rcpsp_as.algorithms.maxflow import Dinic
from br_rcpsp_as.schema import Instance


@dataclass(frozen=True)
class MFSCertificate:
    resource: int
    activities: tuple[int, ...]
    weight: int


def is_antichain(activities: set[int], reachability: set[tuple[int, int]]) -> bool:
    ordered = sorted(activities)
    return all(
        (i, j) not in reachability and (j, i) not in reachability
        for p, i in enumerate(ordered)
        for j in ordered[p + 1 :]
    )


def maximum_weight_antichain(
    instance: Instance,
    selected: set[int],
    reachability: set[tuple[int, int]],
    resource: int,
    excluded: set[int] | None = None,
) -> set[int]:
    excluded = excluded or set()
    positive = sorted(
        i for i in selected if i not in excluded and instance.activities[i].demand[resource] > 0
    )
    total = sum(instance.activities[i].demand[resource] for i in positive)
    large = total + 1
    network = Dinic()
    source, sink = ("s",), ("t",)
    for i in positive:
        weight = instance.activities[i].demand[resource]
        network.add_edge(source, ("L", i), weight)
        network.add_edge(("R", i), sink, weight)
    for i in positive:
        for j in positive:
            if (i, j) in reachability:
                network.add_edge(("L", i), ("R", j), large)
    network.max_flow(source, sink)
    source_side = network.source_side(source)
    return {
        i
        for i in positive
        if ("L", i) in source_side and ("R", i) not in source_side
    }


def separate_mfs(
    instance: Instance,
    selected: set[int],
    reachability: set[tuple[int, int]],
    resource: int,
    excluded: set[int] | None = None,
) -> MFSCertificate:
    """Recover and inclusion-minimize an overloaded weighted antichain.

    A validation failure is an implementation error. The main algorithm never
    substitutes a complete no-good; that cut belongs only to the No-MFS ablation.
    """
    current = maximum_weight_antichain(instance, selected, reachability, resource, excluded)
    capacity = instance.capacities[resource]
    weight = sum(instance.activities[i].demand[resource] for i in current)
    if weight <= capacity or not is_antichain(current, reachability):
        raise RuntimeError("P1 infeasibility and weighted-antichain recovery disagree")
    order = sorted(current, key=lambda i: (instance.activities[i].demand[resource], i))
    for i in order:
        demand = instance.activities[i].demand[resource]
        if weight - demand > capacity:
            current.remove(i)
            weight -= demand
    for i in current:
        if weight - instance.activities[i].demand[resource] > capacity:
            raise RuntimeError("MFS minimalization failed")
    if not is_antichain(current, reachability):
        raise RuntimeError("MFS is not an antichain")
    return MFSCertificate(resource, tuple(sorted(current)), weight)


def diverse_mfs(
    instance: Instance,
    selected: set[int],
    reachability: set[tuple[int, int]],
    resource: int,
    limit: int = 8,
) -> tuple[MFSCertificate, ...]:
    """Return a small, validated pool of distinct MFS certificates.

    Full MFS enumeration can be exponential.  This deliberately bounded
    routine obtains diversity by excluding one member of each certificate and
    recomputing the maximum-weight antichain; every returned set is separately
    checked and inclusion-minimized by :func:`separate_mfs`.
    """
    pending: list[set[int]] = [set()]
    seen_exclusions: set[frozenset[int]] = set()
    seen_certificates: set[tuple[int, ...]] = set()
    certificates: list[MFSCertificate] = []
    while pending and len(certificates) < limit:
        excluded = pending.pop(0)
        key = frozenset(excluded)
        if key in seen_exclusions:
            continue
        seen_exclusions.add(key)
        candidate = maximum_weight_antichain(instance, selected, reachability, resource, excluded)
        if sum(instance.activities[i].demand[resource] for i in candidate) <= instance.capacities[resource]:
            continue
        certificate = separate_mfs(instance, selected, reachability, resource, excluded)
        if certificate.activities in seen_certificates:
            continue
        seen_certificates.add(certificate.activities)
        certificates.append(certificate)
        for activity in certificate.activities:
            pending.append(set(excluded) | {activity})
    return tuple(certificates)


def static_binary_mfs(instance: Instance, pairs: tuple[tuple[int, int], ...]) -> tuple[tuple[int, int], ...]:
    result = []
    for i, j in pairs:
        if any(
            instance.activities[i].demand[k] + instance.activities[j].demand[k]
            > instance.capacities[k]
            for k in range(instance.resource_count)
        ):
            result.append((i, j))
    return tuple(result)
