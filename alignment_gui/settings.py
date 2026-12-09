"""Persistent application settings."""

from __future__ import annotations

import json
import os
from dataclasses import asdict, dataclass, fields

DEFAULT_PATH = os.path.expanduser("~/.config/ixs_alignment_gui/settings.json")


@dataclass
class Settings:
    report_dir: str = "/nsls2/data/ixs/legacy/beamline_setup_reports"
    db_path: str = ""                  # empty: <report_dir>/alignment_gui.sqlite
    dcm_warmup_s: float = 150
    crl_warmup_s: float = 150
    orbit_settle_s: float = 120
    hrm_warmup_s: float = 1800
    # Beamline_Setup refuses silent runs while first_run is True; keep that policy.
    first_run: bool = True
    confirm_each_step: bool = False    # ask "Proceed?" before every step
    poll_ms: int = 1000                # beamline condition refresh
    crl_in_pos: float = 0.427
    crl_out_pos: float = 35.17
    position_tol: float = 0.5          # mm, for IN/OUT state decisions
    hrm_tol: float = 2.0               # mm (same window as 98-alignment _read_hrm_state)
    hrm_in_pos: float = 0.0
    hrm_out_pos: float = -20.0
    ring_current_min_ma: float = 50.0  # below this the beam indicator is red

    def database(self) -> str:
        return self.db_path or os.path.join(self.report_dir, "alignment_gui.sqlite")

    @classmethod
    def load(cls, path: str = DEFAULT_PATH) -> "Settings":
        s = cls()
        try:
            with open(path, encoding="utf-8") as fh:
                data = json.load(fh)
        except (OSError, ValueError):
            return s
        names = {f.name for f in fields(cls)}
        for k, v in data.items():
            if k in names:
                setattr(s, k, v)
        return s

    def save(self, path: str = DEFAULT_PATH):
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "w", encoding="utf-8") as fh:
            json.dump(asdict(self), fh, indent=2)
