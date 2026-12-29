from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
import json
from typing import Any


@dataclass(frozen=True)
class Activity:
    id: int
    nominal_duration: int
    deviation: float
    demand: tuple[int, ...]
    mandatory: bool = False


@dataclass(frozen=True)
class Alternative:
    id: str
    activities: frozenset[int]
    implies: frozenset[str] = frozenset()


@dataclass(frozen=True)
class ChoiceBlock:
    id: str
    alternatives: tuple[Alternative, ...]


@dataclass
class Instance:
    name: str
    capacities: tuple[int, ...]
    activities: dict[int, Activity]
    arcs: tuple[tuple[int, int], ...]
    source: int
    sink: int
    choice_blocks: tuple[ChoiceBlock, ...] = ()
    gamma: int = 0
    metadata: dict[str, Any] = field(default_factory=dict)

    @property
    def real_activity_ids(self) -> tuple[int, ...]:
        return tuple(i for i in sorted(self.activities) if i not in {self.source, self.sink})

    @property
    def resource_count(self) -> int:
        return len(self.capacities)

    def validate(self) -> None:
        if self.source == self.sink:
            raise ValueError("source and sink must differ")
        if self.source not in self.activities or self.sink not in self.activities:
            raise ValueError("source and sink must be listed as activities")
        if self.gamma < 0:
            raise ValueError("gamma must be nonnegative")
        for activity in self.activities.values():
            if len(activity.demand) != self.resource_count:
                raise ValueError(f"activity {activity.id}: demand dimension mismatch")
            if activity.nominal_duration < 0 or activity.deviation < 0:
                raise ValueError(f"activity {activity.id}: durations must be nonnegative")
            if any(v < 0 for v in activity.demand):
                raise ValueError(f"activity {activity.id}: demands must be nonnegative")
            if any(v > cap for v, cap in zip(activity.demand, self.capacities)):
                raise ValueError(f"activity {activity.id}: individual demand exceeds capacity")
        for i, j in self.arcs:
            if i not in self.activities or j not in self.activities:
                raise ValueError(f"unknown endpoint in arc {(i, j)}")
            if i == j:
                raise ValueError("self-arcs are not allowed")
        seen_alt_ids: set[str] = set()
        owner: dict[int, str] = {}
        for block in self.choice_blocks:
            if not block.alternatives:
                raise ValueError(f"choice block {block.id} has no alternatives")
            for alt in block.alternatives:
                if alt.id in seen_alt_ids:
                    raise ValueError(f"duplicate alternative id {alt.id}")
                seen_alt_ids.add(alt.id)
                for i in alt.activities:
                    if i not in self.activities:
                        raise ValueError(f"alternative {alt.id}: unknown activity {i}")
                    if i in {self.source, self.sink}:
                        raise ValueError("dummy activities cannot belong to an alternative")
                    if i in owner and owner[i] != block.id:
                        raise ValueError(
                            f"activity {i} belongs to multiple choice blocks; "
                            "the public schema requires disjoint ASLIB-0-style blocks"
                        )
                    owner[i] = block.id
        alt_ids = seen_alt_ids
        for block in self.choice_blocks:
            for alt in block.alternatives:
                unknown = set(alt.implies) - alt_ids
                if unknown:
                    raise ValueError(f"alternative {alt.id}: unknown implications {sorted(unknown)}")

    def mandatory_activities(self) -> frozenset[int]:
        optional = {
            i
            for block in self.choice_blocks
            for alt in block.alternatives
            for i in alt.activities
        }
        explicit = {
            i
            for i, a in self.activities.items()
            if a.mandatory and i not in {self.source, self.sink}
        }
        implicit = set(self.real_activity_ids) - optional
        return frozenset(explicit | implicit)

    def to_dict(self) -> dict[str, Any]:
        return {
            "name": self.name,
            "capacities": list(self.capacities),
            "source": self.source,
            "sink": self.sink,
            "gamma": self.gamma,
            "activities": [
                {
                    "id": a.id,
                    "nominal_duration": a.nominal_duration,
                    "deviation": a.deviation,
                    "demand": list(a.demand),
                    "mandatory": a.mandatory,
                }
                for a in sorted(self.activities.values(), key=lambda x: x.id)
            ],
            "arcs": [list(a) for a in self.arcs],
            "choice_blocks": [
                {
                    "id": b.id,
                    "alternatives": [
                        {
                            "id": a.id,
                            "activities": sorted(a.activities),
                            "implies": sorted(a.implies),
                        }
                        for a in b.alternatives
                    ],
                }
                for b in self.choice_blocks
            ],
            "metadata": self.metadata,
        }


def instance_from_dict(data: dict[str, Any]) -> Instance:
    activities = {
        int(item["id"]): Activity(
            id=int(item["id"]),
            nominal_duration=int(item["nominal_duration"]),
            deviation=float(item.get("deviation", 0)),
            demand=tuple(int(v) for v in item["demand"]),
            mandatory=bool(item.get("mandatory", False)),
        )
        for item in data["activities"]
    }
    blocks = tuple(
        ChoiceBlock(
            id=str(block["id"]),
            alternatives=tuple(
                Alternative(
                    id=str(alt["id"]),
                    activities=frozenset(int(v) for v in alt["activities"]),
                    implies=frozenset(str(v) for v in alt.get("implies", [])),
                )
                for alt in block["alternatives"]
            ),
        )
        for block in data.get("choice_blocks", [])
    )
    instance = Instance(
        name=str(data["name"]),
        capacities=tuple(int(v) for v in data["capacities"]),
        activities=activities,
        arcs=tuple((int(i), int(j)) for i, j in data["arcs"]),
        source=int(data["source"]),
        sink=int(data["sink"]),
        choice_blocks=blocks,
        gamma=int(data.get("gamma", 0)),
        metadata=dict(data.get("metadata", {})),
    )
    instance.validate()
    return instance


def load_instance(path: str | Path) -> Instance:
    path = Path(path)
    if path.suffix.lower() != ".json":
        raise ValueError(
            f"unsupported instance file {path}; convert it to the documented canonical JSON schema"
        )
    with path.open("r", encoding="utf-8") as handle:
        return instance_from_dict(json.load(handle))


def save_instance(instance: Instance, path: str | Path) -> None:
    with Path(path).open("w", encoding="utf-8") as handle:
        json.dump(instance.to_dict(), handle, indent=2, sort_keys=False)
        handle.write("\n")
