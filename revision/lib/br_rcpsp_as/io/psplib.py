"""Reader for single-mode PSPLIB ``.sm`` RCPSP instances."""

from __future__ import annotations

from math import ceil
from pathlib import Path

from br_rcpsp_as.schema import Activity, Instance


def _section(lines: list[str], heading: str) -> list[str]:
    start = lines.index(heading) + 1
    while start < len(lines) and not lines[start].lstrip().startswith("jobnr."):
        start += 1
    if start < len(lines):
        start += 1
    while start < len(lines) and set(lines[start].strip()) <= {"-"}:
        start += 1
    end = start
    while end < len(lines) and not lines[end].startswith("***"):
        end += 1
    return lines[start:end]


def load_psplib_sm(
    path: str | Path,
    *,
    name: str | None = None,
    alpha: float = 0.5,
    rho: float = 0.5,
) -> Instance:
    """Load a standard single-mode, renewable-resource PSPLIB instance."""
    path = Path(path)
    lines = path.read_text(encoding="utf-8").splitlines()
    precedence = _section(lines, "PRECEDENCE RELATIONS:")
    requests = _section(lines, "REQUESTS/DURATIONS:")
    availability_index = lines.index("RESOURCEAVAILABILITIES:")
    capacities = tuple(map(int, lines[availability_index + 2].split()))
    arcs: list[tuple[int, int]] = []
    for line in precedence:
        values = line.split()
        if not values or not values[0].isdigit():
            continue
        job, _, successor_count, *successors = map(int, values)
        if len(successors) != successor_count:
            raise ValueError(f"malformed precedence row in {path}: {line}")
        arcs.extend((job - 1, successor - 1) for successor in successors)
    activities: dict[int, Activity] = {}
    for line in requests:
        values = line.split()
        if not values or not values[0].isdigit():
            continue
        job, mode, duration, *demand = map(int, values)
        if mode != 1 or len(demand) != len(capacities):
            raise ValueError(f"unsupported PSPLIB mode/resource row in {path}: {line}")
        activities[job - 1] = Activity(
            id=job - 1,
            nominal_duration=duration,
            deviation=float(alpha) * duration,
            demand=tuple(demand),
            mandatory=True,
        )
    if not activities:
        raise ValueError(f"no activities read from {path}")
    source, sink = min(activities), max(activities)
    gamma = 0 if rho <= 0 else min(len(activities) - 2, ceil(rho * (len(activities) - 2)))
    instance = Instance(
        name=name or path.stem,
        capacities=capacities,
        activities=activities,
        arcs=tuple(arcs),
        source=source,
        sink=sink,
        gamma=gamma,
        metadata={"format": "PSPLIB-sm", "file": path.name, "alpha": alpha, "rho": rho},
    )
    instance.validate()
    return instance
