"""Scan data collection for the Scan Viewer (no Qt).

Subscribes to RunEngine documents and keeps the measured points of every scan run
during a session, plus XBPM1 images reported in step results. Statistics shown here
are informational only (computed from the measured points); alignment pass/fail
criteria stay in the existing plans.
"""

from __future__ import annotations

import os
import threading
from dataclasses import dataclass, field
from typing import Optional

import numpy as np


@dataclass
class ScanData:
    uid: str
    scan_id: Optional[int]
    plan: str
    step_id: Optional[str]
    started: float
    x_name: str = ""
    y_names: list = field(default_factory=list)
    xs: list = field(default_factory=list)
    ys: dict = field(default_factory=dict)
    done: bool = False
    exit_status: str = ""
    fit: Optional[tuple] = None        # (x array, y array, label)
    unavailable: bool = False          # rebuilt from Tiled but the data could not be read
    saved_stats: Optional[dict] = None  # statistics stored with the session (archived scans)

    @property
    def title(self) -> str:
        sid = f"Step {self.step_id}, " if self.step_id else ""
        return f"{self.plan} ({sid}#{self.scan_id})"

    def curve(self, y_name: Optional[str] = None):
        name = y_name or (self.y_names[0] if self.y_names else None)
        if name is None or name not in self.ys:
            return np.array([]), np.array([])
        n = min(len(self.xs), len(self.ys[name]))
        return np.asarray(self.xs[:n], float), np.asarray(self.ys[name][:n], float)


@dataclass
class ImageData:
    step_id: str
    path: str
    note: str = ""


def scan_statistics(x, y) -> dict:
    """Peak position, centre of mass, FWHM and extrema of measured points."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    if len(x) == 0:
        return {}
    order = np.argsort(x)
    x, y = x[order], y[order]
    imax = int(np.argmax(y))
    out = {"points": int(len(x)), "peak": float(x[imax]), "max": float(y[imax]),
           "min": float(y.min())}
    base = float(y.min())
    w = y - base
    if w.sum() > 0:
        out["com"] = float((x * w).sum() / w.sum())
    half = base + (y[imax] - base) / 2.0
    if y[imax] > base and len(x) >= 3:
        def cross(i, step):
            j = i
            while 0 <= j + step < len(y) and y[j + step] >= half:
                j += step
            k = j + step
            if not 0 <= k < len(y):
                return None
            return x[j] + (half - y[j]) * (x[k] - x[j]) / (y[k] - y[j])
        lo, hi = cross(imax, -1), cross(imax, +1)
        if lo is not None and hi is not None:
            out["fwhm"] = float(abs(hi - lo))
    return out


def display_fit(x, y):
    """Gaussian display curve through measured points (informational). None if
    lmfit is missing or the fit fails."""
    try:
        from lmfit.models import GaussianModel, ConstantModel
        x, y = np.asarray(x, float), np.asarray(y, float)
        if len(x) < 5:
            return None
        model = GaussianModel() + ConstantModel()
        params = model.make_params(amplitude=float(y.max() - y.min()) * (np.ptp(x) / 4 or 1),
                                   center=float(x[np.argmax(y)]), sigma=float(np.ptp(x) / 6 or 1),
                                   c=float(y.min()))
        res = model.fit(y, params, x=x)
        xf = np.linspace(x.min(), x.max(), 200)
        return xf, model.eval(res.params, x=xf), "Gaussian (display)"
    except Exception:
        return None


def _stats_of(sc) -> dict:
    x, y = sc.curve()
    return scan_statistics(x, y)


def scans_from_tiled(client, refs, timeout=10.0):
    """Rebuild :class:`ScanData` for saved scan references from a Tiled client.

    Read-only. A run that cannot be fetched in ``timeout`` seconds (or at all) yields
    a ScanData with ``unavailable=True`` and the saved statistics. Never raises.
    """
    out = []
    for ref in refs:
        sc = ScanData(ref.get("uid", ""), ref.get("scan_id"), ref.get("plan", "scan"),
                      ref.get("step_id"), ref.get("started") or 0, ref.get("x_name", ""),
                      [ref["y_name"]] if ref.get("y_name") else [], done=True,
                      exit_status=ref.get("exit_status", ""), saved_stats=ref.get("stats") or {})
        result = {}

        def work(ref=ref, result=result):
            try:
                run = client[ref["uid"]]
                df = run["primary"]["data"].read()
                result["df"] = df
            except Exception as exc:  # noqa: BLE001
                result["err"] = exc

        if client is not None:
            th = threading.Thread(target=work, daemon=True)
            th.start()
            th.join(timeout)
        df = result.get("df")
        try:
            if df is None or sc.x_name not in df or not sc.y_names or sc.y_names[0] not in df:
                raise KeyError("data not available")
            sc.xs = [float(v) for v in df[sc.x_name]]
            sc.ys = {sc.y_names[0]: [float(v) for v in df[sc.y_names[0]]]}
            if len(sc.xs) >= 5 and sc.exit_status == "success":
                sc.fit = display_fit(*sc.curve())
        except Exception:  # noqa: BLE001
            sc.unavailable = True
        out.append(sc)
    return out


class ScanCollector:
    """RunEngine document callback. Thread-safe; read from the GUI thread."""

    def __init__(self, current_step=lambda: None):
        self._lock = threading.RLock()
        self._current_step = current_step
        self.scans: list[ScanData] = []
        self.images: list[ImageData] = []
        self._by_uid: dict[str, ScanData] = {}
        self._desc: dict[str, str] = {}

    def clear(self):
        with self._lock:
            self.scans, self.images = [], []
            self._by_uid, self._desc = {}, {}

    def __call__(self, name, doc):
        try:
            getattr(self, "_" + name, lambda d: None)(doc)
        except Exception:
            pass    # a display problem must never disturb the plan

    def _start(self, doc):
        sc = ScanData(doc["uid"], doc.get("scan_id"), doc.get("plan_name", "scan"),
                      self._current_step(), doc.get("time", 0))
        motors = doc.get("motors") or []
        dims = (doc.get("hints") or {}).get("dimensions") or []
        if motors:
            sc.x_name = motors[0]
        elif dims and dims[0][0]:
            sc.x_name = dims[0][0][0]
        with self._lock:
            self.scans.append(sc)
            self._by_uid[sc.uid] = sc

    def _descriptor(self, doc):
        with self._lock:
            sc = self._by_uid.get(doc["run_start"])
            if sc is None or doc.get("name", "primary") != "primary":
                return
            self._desc[doc["uid"]] = sc.uid
            fields = []
            for dev, h in (doc.get("hints") or {}).items():
                fields += list(h.get("fields", []))
            if not fields:
                fields = [k for k in doc["data_keys"] if k != sc.x_name][:1]
            sc.y_names = [f for f in fields if f != sc.x_name]
            if not sc.x_name:
                sc.x_name = next(iter(doc["data_keys"]), "")
            for f in sc.y_names:
                sc.ys.setdefault(f, [])

    def _event(self, doc):
        with self._lock:
            uid = self._desc.get(doc["descriptor"])
            sc = self._by_uid.get(uid)
            if sc is None:
                return
            data = doc["data"]
            sc.xs.append(data.get(sc.x_name, doc.get("seq_num")))
            for f in sc.y_names:
                sc.ys[f].append(data.get(f, np.nan))

    def _stop(self, doc):
        with self._lock:
            sc = self._by_uid.get(doc["run_start"])
            if sc is None:
                return
            sc.done, sc.exit_status = True, doc.get("exit_status", "")
            x, y = sc.curve()
            if len(x) >= 5 and sc.exit_status == "success":
                sc.fit = display_fit(x, y)

    def add_result(self, step_id, result, report_dir=""):
        """Register XBPM1 images named in a step result."""
        if not isinstance(result, dict):
            return
        rel = result.get("image_png_relative")
        if rel:
            path = rel if os.path.isabs(rel) else os.path.join(report_dir, rel)
            with self._lock:
                self.images.append(ImageData(step_id, path, str(result.get("image_note") or "")))
        elif result.get("image_path"):
            with self._lock:
                self.images.append(ImageData(step_id, str(result["image_path"]),
                                             str(result.get("image_note") or "")))

    def references(self) -> list:
        """Serialisable scan references (uid, ids, plan, time, names, stats) for storage."""
        with self._lock:
            out = []
            for sc in self.scans:
                out.append({"uid": sc.uid, "scan_id": sc.scan_id, "step_id": sc.step_id,
                            "plan": sc.plan, "started": sc.started, "x_name": sc.x_name,
                            "y_name": sc.y_names[0] if sc.y_names else "",
                            "exit_status": sc.exit_status, "points": len(sc.xs),
                            "fit": sc.fit is not None, "stats": _stats_of(sc)})
            return out

    def image_references(self) -> list:
        with self._lock:
            return [{"step_id": i.step_id, "path": i.path, "note": i.note} for i in self.images]

    def snapshot(self):
        with self._lock:
            return list(self.scans), list(self.images)
