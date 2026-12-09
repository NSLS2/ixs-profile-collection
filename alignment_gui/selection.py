"""Procedure selection logic (no Qt)."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable, Optional

from .steps import PREREQUISITES, StepInfo


@dataclass(frozen=True)
class Problem:
    step_id: str
    text: str
    hard: bool


class Selection:
    """Set of selected step ids over a catalog. Optional scans start deselected."""

    def __init__(self, catalog: Iterable[StepInfo]):
        self.catalog = list(catalog)
        self._by_id = {s.id: s for s in self.catalog}
        self.selected: set[str] = set()

    def _ids(self, phase=None, optional=None):
        return {s.id for s in self.catalog
                if (phase is None or s.phase == phase)
                and (optional is None or s.optional == optional)}

    def full_sequence(self, include_optional=False):
        self.selected = self._ids(optional=False) | (self._ids(optional=True) if include_optional else set())

    def phase(self, phase: int, include_optional=False):
        self.selected = self._ids(phase, False) | (self._ids(phase, True) if include_optional else set())

    def select_all(self):
        self.selected = self._ids()

    def clear(self):
        self.selected = set()

    def set_optional(self, on: bool):
        opt = self._ids(optional=True)
        self.selected = (self.selected | opt) if on else (self.selected - opt)

    def set(self, step_id: str, on: bool):
        if step_id not in self._by_id:
            raise KeyError(step_id)
        (self.selected.add if on else self.selected.discard)(step_id)

    def ordered(self) -> list[StepInfo]:
        """Selected steps in the predefined Beamline_Setup order."""
        return [s for s in self.catalog if s.id in self.selected]


def check_prerequisites(selected: list[StepInfo], conditions: Optional[dict] = None) -> list[Problem]:
    """Report unmet prerequisites. Never adds unselected steps.

    A prerequisite is met if all its ``steps`` are selected *earlier* in the order,
    or its hardware ``condition`` currently holds (``conditions``: device -> state,
    e.g. ``{"crl": "IN", "hrm": "OUT"}``). Prerequisites without a condition need
    the steps. Unknown hardware state counts as not met.
    """
    conditions = conditions or {}
    position = {s.id: i for i, s in enumerate(selected)}
    problems = []
    for pre in PREREQUISITES:
        if pre.step_id not in position:
            continue
        steps_ok = bool(pre.steps) and all(
            sid in position and position[sid] < position[pre.step_id] for sid in pre.steps)
        hw_ok = pre.condition is not None and conditions.get(pre.condition[0]) == pre.condition[1]
        if steps_ok or hw_ok:
            continue
        text = pre.text
        if pre.condition and conditions.get(pre.condition[0]) not in (None, pre.condition[1]):
            text += f" ({pre.condition[0].upper()} is {conditions.get(pre.condition[0])})"
        problems.append(Problem(pre.step_id, text, pre.hard))
    return problems
