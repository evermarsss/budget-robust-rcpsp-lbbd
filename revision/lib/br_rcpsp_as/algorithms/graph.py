from __future__ import annotations

from collections import deque
from collections.abc import Iterable


def adjacency(nodes: Iterable[int], arcs: Iterable[tuple[int, int]]) -> dict[int, list[int]]:
    out = {i: [] for i in nodes}
    for i, j in arcs:
        out.setdefault(i, []).append(j)
        out.setdefault(j, [])
    for values in out.values():
        values.sort()
    return out


def topological_order(nodes: Iterable[int], arcs: Iterable[tuple[int, int]]) -> list[int]:
    nodes = list(dict.fromkeys(nodes))
    out = adjacency(nodes, arcs)
    indegree = {i: 0 for i in out}
    for i in out:
        for j in out[i]:
            indegree[j] += 1
    ready = deque(sorted(i for i, degree in indegree.items() if degree == 0))
    order: list[int] = []
    while ready:
        i = ready.popleft()
        order.append(i)
        for j in out[i]:
            indegree[j] -= 1
            if indegree[j] == 0:
                ready.append(j)
    if len(order) != len(indegree):
        raise ValueError("the active precedence graph contains a directed cycle")
    return order


def transitive_closure(nodes: Iterable[int], arcs: Iterable[tuple[int, int]]) -> set[tuple[int, int]]:
    nodes = list(dict.fromkeys(nodes))
    out = adjacency(nodes, arcs)
    closure: set[tuple[int, int]] = set()
    for start in nodes:
        stack = list(reversed(out[start]))
        seen: set[int] = set()
        while stack:
            current = stack.pop()
            if current in seen:
                continue
            seen.add(current)
            closure.add((start, current))
            stack.extend(reversed(out[current]))
    return closure


def path_exists(
    nodes: Iterable[int], arcs: Iterable[tuple[int, int]], start: int, target: int
) -> bool:
    if start == target:
        return True
    out = adjacency(nodes, arcs)
    stack = [start]
    seen = {start}
    while stack:
        i = stack.pop()
        for j in out.get(i, []):
            if j == target:
                return True
            if j not in seen:
                seen.add(j)
                stack.append(j)
    return False
