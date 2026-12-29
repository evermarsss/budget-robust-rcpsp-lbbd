from __future__ import annotations

from dataclasses import dataclass

from br_rcpsp_as.algorithms.graph import path_exists
from br_rcpsp_as.schema import Instance


@dataclass(frozen=True)
class SparseArcResult:
    pairs: tuple[tuple[int, int], ...]
    directed_arcs: tuple[tuple[int, int], ...]
    eliminated_fixed_precedence: int
    eliminated_zero_duration_pair: int
    eliminated_mutually_exclusive: int
    eliminated_no_shared_resource: int
    eliminated_global_selection_precedence: int = 0


class BranchCertificates:
    """Sound ASLIB-0-style exclusion and implication certificates."""

    def __init__(self, instance: Instance) -> None:
        self.instance = instance
        self.mandatory = set(instance.mandatory_activities())
        self.alt_by_id = {
            alt.id: alt
            for block in instance.choice_blocks
            for alt in block.alternatives
        }
        self.block_by_alt = {
            alt.id: block.id
            for block in instance.choice_blocks
            for alt in block.alternatives
        }
        self.alts_by_activity: dict[int, set[str]] = {}
        for alt_id, alt in self.alt_by_id.items():
            for i in alt.activities:
                self.alts_by_activity.setdefault(i, set()).add(alt_id)
        self.implied_alts = {alt_id: self._close(alt_id) for alt_id in self.alt_by_id}

    def _close(self, alt_id: str) -> frozenset[str]:
        seen: set[str] = set()
        stack = [alt_id]
        while stack:
            current = stack.pop()
            if current in seen:
                continue
            seen.add(current)
            stack.extend(sorted(self.alt_by_id[current].implies, reverse=True))
        return frozenset(seen)

    def implied_by_activity(self, activity: int) -> set[str]:
        implied: set[str] = set()
        for alt in self.alts_by_activity.get(activity, set()):
            implied.update(self.implied_alts[alt])
        return implied

    def exclusive(self, i: int, j: int) -> bool:
        labels_i = self.implied_by_activity(i)
        labels_j = self.implied_by_activity(j)
        selected = labels_i | labels_j
        owners: dict[str, str] = {}
        for alt_id in selected:
            block = self.block_by_alt[alt_id]
            previous = owners.get(block)
            if previous is not None and previous != alt_id:
                return True
            owners[block] = alt_id
        return False

    def certified_activities(self, i: int, j: int) -> set[int]:
        result = self.mandatory | {i, j}
        for alt_id in self.implied_by_activity(i) | self.implied_by_activity(j):
            result.update(self.alt_by_id[alt_id].activities)
        return result


def _share_resource(instance: Instance, i: int, j: int) -> bool:
    left = instance.activities[i].demand
    right = instance.activities[j].demand
    return any(a > 0 and b > 0 for a, b in zip(left, right))


def construct_pairs(
    instance: Instance,
    sparse: bool = True,
    global_selection_closure: bool = False,
) -> SparseArcResult:
    """Construct candidate resource-ordering pairs.

    ``global_selection_closure`` is an exact flat-ASLIB0 presolve: it removes
    pairs already ordered by original precedence in every complete structure
    where the two activities coexist.  It may enumerate structures, so callers
    must enable it deliberately; it is not a general polynomial procedure.
    """
    certificates = BranchCertificates(instance)
    pairs: list[tuple[int, int]] = []
    eliminated_fixed = eliminated_zero = eliminated_exclusive = eliminated_resource = 0
    real = instance.real_activity_ids
    for p, i in enumerate(real):
        for j in real[p + 1 :]:
            if certificates.exclusive(i, j):
                eliminated_exclusive += 1
                continue
            if (
                instance.activities[i].nominal_duration == 0
                and instance.activities[j].nominal_duration == 0
            ):
                eliminated_zero += 1
                continue
            certified = certificates.certified_activities(i, j)
            certified_arcs = {
                (u, v) for u, v in instance.arcs if u in certified and v in certified
            }
            if path_exists(certified, certified_arcs, i, j) or path_exists(
                certified, certified_arcs, j, i
            ):
                eliminated_fixed += 1
                continue
            if sparse and not _share_resource(instance, i, j):
                eliminated_resource += 1
                continue
            pairs.append((i, j))
    global_fixed = set()
    if global_selection_closure and pairs:
        from br_rcpsp_as.algorithms.selection_presolve import universally_precedent_pairs

        global_fixed = universally_precedent_pairs(instance, tuple(pairs))
        pairs = [pair for pair in pairs if pair not in global_fixed]
    directed = tuple((i, j) for pair in pairs for i, j in (pair, tuple(reversed(pair))))
    return SparseArcResult(
        pairs=tuple(pairs),
        directed_arcs=directed,
        eliminated_fixed_precedence=eliminated_fixed,
        eliminated_zero_duration_pair=eliminated_zero,
        eliminated_mutually_exclusive=eliminated_exclusive,
        eliminated_no_shared_resource=eliminated_resource,
        eliminated_global_selection_precedence=len(global_fixed),
    )
