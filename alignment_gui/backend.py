"""Execution backends: the real beamline (IPython namespace) and a simulated one.

A backend supplies the RunEngine, the Beamline_Setup step table (with factories),
the failure/abort exception classes, beamline readbacks and document subscription.
The GUI core never imports hardware code directly.
"""

from __future__ import annotations

from typing import Callable

import bluesky.plan_stubs as bps

from .monitor import BeamlineMonitor
from .steps import StepInfo, catalog_from_table, reference_catalog


class Backend:
    RE = None
    failure_types: tuple = ()
    abort_types: tuple = ()
    report_dir: str = ""

    def build_catalog(self, interactive: bool, settings) -> list[StepInfo]:
        raise NotImplementedError

    def monitor(self, settings) -> BeamlineMonitor:
        raise NotImplementedError

    def expected_wait(self, step_id: str, settings, conditions) -> float:
        from .steps import WAIT_STEPS
        if step_id == "4" and conditions.crl == "OUT":
            return 0.0  # Beamline_Setup: DCM warm-up is 0 s when the CRL was already out
        return float(getattr(settings, WAIT_STEPS[step_id]))

    def tiled_client(self):
        return None

    def subscribe(self, callback: Callable):
        return self.RE.subscribe(callback)

    def unsubscribe(self, token):
        self.RE.unsubscribe(token)


class HardwareBackend(Backend):
    """Uses the objects already defined by the IPython startup files."""

    def __init__(self, RE, ns: dict):
        self.RE, self.ns = RE, ns
        fw = ns.get("AlignmentFailure"), ns.get("OperatorAbort")
        try:
            from utils.beamline_setup import AlignmentFailure as FwFail, OperatorAbort as FwAbort
        except Exception:
            FwFail = FwAbort = None
        self.failure_types = tuple(t for t in (fw[0], FwFail) if isinstance(t, type))
        self.abort_types = tuple(t for t in (fw[1], FwAbort) if isinstance(t, type))
        self.report_dir = ns.get("BEAMLINE_SETUP_REPORT_DIR", "")

    def build_catalog(self, interactive, settings):
        make = self.ns["beamline_setup_step_table"]
        table = make(settings.report_dir or self.report_dir, interactive,
                     settings.dcm_warmup_s, settings.crl_warmup_s,
                     settings.orbit_settle_s, settings.hrm_warmup_s)
        return catalog_from_table(table)

    def tiled_client(self):
        return self.ns.get("tiled_reading_client")

    def monitor(self, settings):
        ns = self.ns
        return BeamlineMonitor(
            settings,
            read_current=lambda: ns["sr_curr"].get(),
            read_crl=lambda: ns["crl"].y.position,
            read_hrm=lambda: (ns["hrm2"].ux.position, ns["hrm2"].dx.position),
            crl_moving=lambda: bool(ns["crl"].y.moving),
            hrm_moving=lambda: bool(ns["hrm2"].ux.moving or ns["hrm2"].dx.moving),
        )


class MockBackend(Backend):
    """Simulated beamline for offline use and tests. Uses a real RunEngine.

    ``script`` maps step id -> behaviour: ``"fail"``, ``"ask"`` (yes/no prompt),
    ``"abort"`` (operator abort) or ``"error"``.
    """

    def __init__(self, RE=None, step_time: float = 0.05, script: dict | None = None,
                 wait_time: float | None = None):
        from bluesky import RunEngine
        self.RE = RE or RunEngine({})
        self.step_time = step_time
        self.wait_time = step_time if wait_time is None else wait_time
        self.script = dict(script or {})
        self.state = {"crl": 35.17, "hrm": -20.0, "current": 500.3}
        self.executed: list[str] = []

        class AlignmentFailure(RuntimeError):
            pass

        class OperatorAbort(RuntimeError):
            pass

        self.AlignmentFailure, self.OperatorAbort = AlignmentFailure, OperatorAbort
        self.failure_types, self.abort_types = (AlignmentFailure,), (OperatorAbort,)

    def _factory(self, info: StepInfo, interactive: bool):
        def factory():
            yield from bps.checkpoint()
            how = self.script.get(info.id)
            if info.optional:
                import bluesky.plans as bp
                from ophyd.sim import SynAxis, SynGauss
                mot = SynAxis(name="mcmx", delay=0)
                det = SynGauss("det", mot, "mcmx", center=-0.941, Imax=9600, sigma=0.05,
                               labels={"detectors"})
                yield from bp.scan([det], mot, -1.14, -0.74, 25)
            elif info.id in ("4", "8", "12", "22"):
                print(f"{info.name}: waiting")
                yield from bps.sleep(self.wait_time)
            else:
                yield from bps.sleep(self.step_time)
            yield from bps.checkpoint()
            self._apply_motion(info.id)
            self.executed.append(info.id)
            print(f"{info.name}: done")
            if how == "ask":
                ans = input(f"Step {info.id}: result ok. Accept? (yes/no): ")
                if ans != "yes":
                    raise self.OperatorAbort("result rejected")
            elif how == "fail":
                raise self.AlignmentFailure(f"simulated failure in step {info.id}")
            elif how == "abort":
                raise self.OperatorAbort("simulated operator abort")
            elif how == "error":
                raise ValueError("simulated unexpected error")
            elif how == "warn":
                print("WARNING: simulated warning")
            return {"status": "completed", "step": info.id, "peak": -0.941, "fwhm": 0.116}
        return factory

    def _apply_motion(self, sid):
        moves = {"2": ("hrm", -20.0), "3": ("crl", 35.17), "11": ("crl", 0.427),
                 "21": ("hrm", 0.0)}
        if sid in moves:
            self.state[moves[sid][0]] = moves[sid][1]

    def build_catalog(self, interactive, settings):
        import dataclasses
        return [dataclasses.replace(s, factory=self._factory(s, interactive))
                for s in reference_catalog()]

    def monitor(self, settings):
        st = self.state
        return BeamlineMonitor(settings, lambda: st["current"], lambda: st["crl"],
                               lambda: (st["hrm"], st["hrm"]))

    def expected_wait(self, step_id, settings, conditions):
        return self.wait_time
