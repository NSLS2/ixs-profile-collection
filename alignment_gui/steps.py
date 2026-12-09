"""Step catalog, phases and prerequisites.

The catalog mirrors the ``Beamline_Setup`` step table: ids 1..24, optional scans
``6a, 14a, 16a, 18a, 19a, 23a``. Phase I is steps 1-20 (HRM OUT), Phase II is
steps 21-24 (HRM IN). Nothing here touches hardware.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Callable, Optional

PHASE_FIRST_BASE = {1: 1, 2: 21}
PHASE_TITLES = {1: "Phase I \u2013 HRM OUT", 2: "Phase II \u2013 HRM IN"}

KIND_AUTO, KIND_OPTIONAL, KIND_MANUAL = "auto", "optional", "manual"

#: (id, display name, kind) as defined by Beamline_Setup (docs/beamline_setup_scope.md).
REFERENCE_STEPS = [
    ("1", "XBPM1 foil out", "auto"), ("2", "HRM out", "auto"), ("3", "CRL out", "auto"),
    ("4", "DCM warm-up wait", "auto"), ("5", "DCM setup", "auto"),
    ("6", "ID gap setup", "auto"), ("6a", "DCM alignment scan", "optional"),
    ("7", "E-beam local bump, XBPM1 on YAG", "auto"), ("8", "Orbit settle wait", "auto"),
    ("9", "XBPM1 orbit readback and image", "auto"), ("10", "XBPM1 foil out", "auto"),
    ("11", "CRL in", "auto"), ("12", "CRL warm-up wait", "auto"),
    ("13", "DCM setup", "auto"), ("14", "CRL y setup", "auto"),
    ("14a", "DCM alignment scan (CRL in)", "optional"),
    ("15", "XBPM1 image with CRL in", "auto"),
    ("16", "MCM alignment (HRM-out)", "auto"), ("16a", "MCM alignment scan", "optional"),
    ("17", "Analyzer slits setup", "auto"), ("18", "C crystal setup", "auto"),
    ("18a", "CCR alignment scan", "optional"), ("19", "W crystal setup", "auto"),
    ("19a", "WCR alignment scan", "optional"),
    ("20", "Lambda detector Y setup", "auto"), ("21", "HRM in", "auto"),
    ("22", "HRM warm-up wait", "auto"), ("23", "HRM setup", "auto"),
    ("23a", "HRM alignment scan", "optional"), ("24", "MCM alignment (HRM-in)", "auto"),
]

#: Steps that only wait. Value: setting name holding the duration (seconds).
WAIT_STEPS = {"4": "dcm_warmup_s", "8": "orbit_settle_s",
              "12": "crl_warmup_s", "22": "hrm_warmup_s"}


@dataclass(frozen=True)
class StepInfo:
    id: str
    name: str
    kind: str
    phase: int
    number: int                      # base step number (6a -> 6)
    factory: Optional[Callable[[], Any]] = None

    @property
    def optional(self) -> bool:
        return self.kind == KIND_OPTIONAL

    @property
    def label(self) -> str:
        return f"{self.id} {self.name}"


def phase_of(step_id: str) -> int:
    return 2 if int(step_id.rstrip("a")) >= PHASE_FIRST_BASE[2] else 1


def reference_catalog() -> list[StepInfo]:
    """Catalog without factories (used for display and the mock backend)."""
    return [StepInfo(i, n, k, phase_of(i), int(i.rstrip("a"))) for i, n, k in REFERENCE_STEPS]


def catalog_from_table(table) -> list[StepInfo]:
    """Catalog from the production ``Step`` table, with factories attached.

    Raises ValueError if ids/kinds differ from the reference catalog, so a changed
    Beamline_Setup table is noticed instead of silently mis-displayed.
    """
    got = [(s.id, s.kind) for s in table]
    want = [(i, k) for i, _, k in REFERENCE_STEPS]
    if got != want:
        extra = sorted(set(got) ^ set(want))
        raise ValueError(f"Beamline_Setup step table differs from the GUI catalog: {extra}")
    return [StepInfo(s.id, s.name, s.kind, phase_of(s.id), int(s.id.rstrip("a")), s.factory)
            for s in table]


# ---------------------------------------------------------------------------
# Prerequisites
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class Prerequisite:
    """Step ``step_id`` expects either ``condition`` to hold on the hardware
    (device -> state, e.g. ``("crl", "IN")``) or one of ``steps`` to run earlier
    in the same selection. ``hard`` prerequisites block Start; the others warn."""
    step_id: str
    text: str
    steps: tuple = ()
    condition: Optional[tuple] = None
    hard: bool = False


PREREQUISITES = [
    Prerequisite("4", "CRL out (step 3) is not selected: the DCM warm-up uses its full wait.",
                 steps=("3",)),
    Prerequisite("8", "Local bump (step 7) is not selected.", steps=("7",)),
    Prerequisite("9", "XBPM1 image needs the YAG in the beam from step 7.",
                 steps=("7",), hard=True),
    Prerequisite("12", "CRL in (step 11) is not selected and the CRL is not IN.",
                 steps=("11",), condition=("crl", "IN")),
    Prerequisite("13", "DCM setup with the CRL in needs the CRL IN.",
                 steps=("11",), condition=("crl", "IN")),
    Prerequisite("14", "CRL y setup needs the CRL IN.",
                 steps=("11",), condition=("crl", "IN"), hard=True),
    Prerequisite("14a", "The CRL-in DCM scan needs the CRL IN.",
                 steps=("11",), condition=("crl", "IN"), hard=True),
    Prerequisite("15", "XBPM1 image with CRL in needs the CRL IN.",
                 steps=("11",), condition=("crl", "IN"), hard=True),
    Prerequisite("22", "HRM in (step 21) is not selected and the HRM is not IN.",
                 steps=("21",), condition=("hrm", "IN")),
    Prerequisite("23", "HRM setup needs the HRM IN.",
                 steps=("21",), condition=("hrm", "IN"), hard=True),
    Prerequisite("23a", "The HRM scan needs the HRM IN.",
                 steps=("21",), condition=("hrm", "IN"), hard=True),
    Prerequisite("24", "MCM alignment (HRM-in) needs the HRM IN.",
                 steps=("21",), condition=("hrm", "IN"), hard=True),
]
