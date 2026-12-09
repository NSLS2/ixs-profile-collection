"""Beamline condition monitor: ring current, CRL and HRM state (no Qt).

Readbacks come from injected callables so the same code serves hardware and the
mock backend. Failures never raise; they become explicit UNKNOWN/UNAVAILABLE states.
"""

from __future__ import annotations

import time
from dataclasses import dataclass, field
from typing import Callable, Optional

IN, OUT, MOVING, UNKNOWN, UNAVAILABLE = "IN", "OUT", "MOVING", "UNKNOWN", "UNAVAILABLE"


@dataclass
class Conditions:
    ring_current: Optional[float] = None
    ring_state: str = UNAVAILABLE
    crl: str = UNAVAILABLE
    hrm: str = UNAVAILABLE
    crl_position: Optional[float] = None
    hrm_positions: tuple = ()
    timestamp: float = field(default_factory=time.time)

    def as_dict(self):
        return {"ring_current_mA": self.ring_current, "crl": self.crl, "hrm": self.hrm,
                "crl_position": self.crl_position, "hrm_positions": list(self.hrm_positions),
                "time": self.timestamp}

    def states(self) -> dict:
        return {"crl": self.crl, "hrm": self.hrm}


def classify_position(pos, in_pos, out_pos, tol, moving=False):
    """IN/OUT/MOVING/UNKNOWN from a position (None -> UNAVAILABLE)."""
    if pos is None:
        return UNAVAILABLE
    if abs(pos - in_pos) <= tol:
        return IN
    if abs(pos - out_pos) <= tol:
        return OUT
    return MOVING if moving else UNKNOWN


class BeamlineMonitor:
    def __init__(self, settings, read_current: Callable, read_crl: Callable,
                 read_hrm: Callable, crl_moving: Optional[Callable] = None,
                 hrm_moving: Optional[Callable] = None):
        """read_current() -> mA; read_crl() -> position (mm); read_hrm() -> tuple of
        positions (ux, dx). *_moving() -> bool (optional)."""
        self.settings = settings
        self._rc, self._rcrl, self._rhrm = read_current, read_crl, read_hrm
        self._mcrl, self._mhrm = crl_moving, hrm_moving
        self.last = Conditions()

    @staticmethod
    def _safe(fn, default=None):
        if fn is None:
            return default
        try:
            return fn()
        except Exception:
            return None if default is None else default

    def read(self) -> Conditions:
        s = self.settings
        cur = self._safe(self._rc)
        try:
            cur = None if cur is None else float(cur)
        except (TypeError, ValueError):
            cur = None
        if cur is None or cur != cur:
            ring_state, cur = UNAVAILABLE, None
        else:
            ring_state = IN if cur >= s.ring_current_min_ma else "LOW"
        crl_pos = self._safe(self._rcrl)
        try:
            crl_pos = None if crl_pos is None else float(crl_pos)
        except (TypeError, ValueError):
            crl_pos = None
        crl = classify_position(crl_pos, s.crl_in_pos, s.crl_out_pos, s.position_tol,
                                bool(self._safe(self._mcrl, False)))
        hpos = self._safe(self._rhrm)
        try:
            hpos = tuple(float(p) for p in hpos) if hpos is not None else ()
        except (TypeError, ValueError):
            hpos = ()
        if not hpos:
            hrm = UNAVAILABLE
        else:
            states = {classify_position(p, s.hrm_in_pos, s.hrm_out_pos, s.hrm_tol,
                                        False) for p in hpos}
            if states == {IN}:
                hrm = IN
            elif states == {OUT}:
                hrm = OUT
            else:
                hrm = MOVING if self._safe(self._mhrm, False) else UNKNOWN
        self.last = Conditions(cur, ring_state, crl, hrm, crl_pos, hpos)
        return self.last
