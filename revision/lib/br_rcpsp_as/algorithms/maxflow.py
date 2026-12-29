from __future__ import annotations

from collections import deque
from dataclasses import dataclass
from typing import Hashable

Node = Hashable


@dataclass
class _Edge:
    to: int
    rev: int
    capacity: int


class Dinic:
    """Integral Dinic maximum flow with a source-side min-cut certificate."""

    def __init__(self) -> None:
        self.index: dict[Node, int] = {}
        self.nodes: list[Node] = []
        self.graph: list[list[_Edge]] = []

    def _node(self, value: Node) -> int:
        if value not in self.index:
            self.index[value] = len(self.nodes)
            self.nodes.append(value)
            self.graph.append([])
        return self.index[value]

    def add_edge(self, start: Node, end: Node, capacity: int) -> None:
        if capacity < 0:
            raise ValueError("capacity must be nonnegative")
        u, v = self._node(start), self._node(end)
        forward = _Edge(v, len(self.graph[v]), int(capacity))
        reverse = _Edge(u, len(self.graph[u]), 0)
        self.graph[u].append(forward)
        self.graph[v].append(reverse)

    def max_flow(self, source: Node, sink: Node) -> int:
        s, t = self._node(source), self._node(sink)
        total = 0
        infinity = 10**30
        while True:
            level = [-1] * len(self.nodes)
            level[s] = 0
            queue = deque([s])
            while queue:
                u = queue.popleft()
                for edge in self.graph[u]:
                    if edge.capacity > 0 and level[edge.to] < 0:
                        level[edge.to] = level[u] + 1
                        queue.append(edge.to)
            if level[t] < 0:
                break
            it = [0] * len(self.nodes)

            def send(u: int, amount: int) -> int:
                if u == t:
                    return amount
                while it[u] < len(self.graph[u]):
                    edge = self.graph[u][it[u]]
                    if edge.capacity > 0 and level[edge.to] == level[u] + 1:
                        pushed = send(edge.to, min(amount, edge.capacity))
                        if pushed:
                            edge.capacity -= pushed
                            self.graph[edge.to][edge.rev].capacity += pushed
                            return pushed
                    it[u] += 1
                return 0

            while True:
                pushed = send(s, infinity)
                if pushed == 0:
                    break
                total += pushed
        return total

    def source_side(self, source: Node) -> set[Node]:
        start = self.index[source]
        seen = {start}
        stack = [start]
        while stack:
            u = stack.pop()
            for edge in self.graph[u]:
                if edge.capacity > 0 and edge.to not in seen:
                    seen.add(edge.to)
                    stack.append(edge.to)
        return {self.nodes[i] for i in seen}
