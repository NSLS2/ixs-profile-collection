"""Main window and launcher."""

import sys
import threading
import time

from PySide6.QtCore import Qt, QTimer
from PySide6.QtWidgets import (QApplication, QMainWindow, QMessageBox, QSplitter, QVBoxLayout, QWidget)

from .. import session as S
from ..backend import HardwareBackend, MockBackend
from ..controller import SessionController, SessionError
from ..scans import ScanCollector
from ..settings import Settings
from ..store import SessionStore
from . import theme
from .conditions import BeamConditionBar
from .header import HeaderBar
from .dialogs import ReportWindow, SettingsDialog
from .execution import ControlsPanel, ProgressPanel
from .notifications import NotificationArea
from .operator import LogPanel, OperatorPanel
from .procedures import ProcedurePanel
from .scanviewer import ScanViewer, ScanWindow

STATE_TEXT = {S.IDLE: ("Idle", theme.TEXT2), S.S_RUNNING: ("Running", theme.CYAN),
              S.S_PAUSED: ("Paused", theme.AMBER), S.STOPPING: ("Stopping", theme.AMBER),
              S.ABORTING: ("Aborting", theme.RED), S.FINISHED: ("Finished", theme.GREEN)}


class MainWindow(QMainWindow):
    def __init__(self, backend, settings, store=None):
        super().__init__()
        self.setWindowTitle("IXS Beamline Alignment Manager")
        self.resize(1920, 1080)
        self.setMinimumSize(1280, 800)
        self.settings, self.backend, self.store = settings, backend, store
        self.controller = SessionController(backend, settings, store)
        self.collector = ScanCollector(lambda: self.controller._current)
        self.controller.collector = self.collector
        self._token = backend.subscribe(self.collector)
        self.controller.on_result = lambda sid, res: self.collector.add_result(
            sid, res, settings.report_dir)
        self._windows = []
        self._shown_prompt = None
        self._last_session = None

        catalog = backend.build_catalog(True, settings)
        self.header = HeaderBar()
        self.status = BeamConditionBar()
        self.procs = ProcedurePanel(catalog)
        self.progress = ProgressPanel()
        self.controls = ControlsPanel()
        self.operator = OperatorPanel()
        self.log = LogPanel()
        self._viewer_kw = dict(store=store, get_current=lambda: self.controller.record,
                               tiled_client=backend.tiled_client)
        self.viewer = ScanViewer(self.collector, detach=self.open_scan_window, **self._viewer_kw)
        self.notes = NotificationArea()
        self.report_win = ReportWindow(store, self.collector, lambda: self.controller.record, settings)

        self.progress.setMaximumHeight(210)
        self.controls.setMaximumHeight(120)
        centre_top = QWidget()
        v = QVBoxLayout(centre_top)
        v.setContentsMargins(0, 0, 0, 0)
        v.addWidget(self.progress)
        v.addWidget(self.controls)
        centre = QSplitter(Qt.Vertical)
        centre.addWidget(centre_top)
        centre.setChildrenCollapsible(False)
        low = QSplitter(Qt.Vertical)
        low.addWidget(self.operator)
        low.addWidget(self.log)
        low.setSizes([220, 300])
        centre.addWidget(low)
        right = QWidget()
        rv = QVBoxLayout(right)
        rv.setContentsMargins(0, 0, 0, 0)
        rv.addWidget(self.viewer, 1)
        rv.addWidget(self.notes)
        main = QSplitter(Qt.Horizontal)
        for w in (self.procs, centre, right):
            main.addWidget(w)
        main.setSizes([30, 38, 32])
        main.setChildrenCollapsible(False)
        root = QWidget()
        root.setObjectName("root")
        rl = QVBoxLayout(root)
        rl.setContentsMargins(10, 0, 10, 10)
        rl.setSpacing(12)
        rl.addWidget(self.header)
        rl.addWidget(self.status)
        rl.addWidget(main, 1)
        self.setCentralWidget(root)

        self.status.mode_changed.connect(self._mode_changed)
        self.header.scan_viewer_clicked.connect(self.open_scan_window)
        self.header.report_clicked.connect(self.open_report)
        self.header.settings_clicked.connect(self.open_settings)
        self.controls.start.connect(self.on_start)
        self.controls.pause.connect(lambda: self._call(self.controller.pause))
        self.controls.resume.connect(lambda: self._call(self.controller.resume))
        self.controls.stop.connect(lambda: self._call(self.controller.stop))
        self.controls.abort.connect(self.on_abort)
        self.operator.submitted.connect(self.on_submit)

        self.latest = None
        self._monitor_stop = threading.Event()
        threading.Thread(target=self._monitor_loop, daemon=True, name="alignment-monitor").start()
        self.timer = QTimer(self)
        self.timer.timeout.connect(self.tick)
        self.timer.start(250)
        self.tick()

    # -- background readbacks -------------------------------------------
    def _monitor_loop(self):
        while not self._monitor_stop.is_set():
            try:
                self.latest = self.controller.monitor.read()
            except Exception:
                pass
            self._monitor_stop.wait(max(0.2, self.settings.poll_ms / 1000))

    # -- periodic refresh ------------------------------------------------
    def tick(self):
        c = self.controller
        while not c.events.empty():
            c.events.get_nowait()
        if self.latest is not None:
            self.status.update_conditions(self.latest)
        text, colour = STATE_TEXT[c.state]
        self.controls.set_state(text, colour)
        self.controls.apply(c.available_controls(), c.state == S.S_PAUSED)
        busy = c.active
        self.procs.set_locked(busy)
        self.status.set_mode_enabled(not busy)
        rec = c.record
        self.procs.show_statuses(rec)
        if rec is None:      # idle preview: progress of the current selection
            sel = self.procs.selection.ordered()
            n = [sum(1 for s in sel if s.phase == ph) for ph in (1, 2)]
            self.progress.update_progress(S.Progress(0, len(sel), (0, n[0]), (0, n[1]), None, 0.0))
        if rec is not None:
            self.log.sync(rec.log)
            p = S.compute_progress(rec)
            cur = rec.steps[p.current].label if p.current else ""
            self.progress.update_progress(p, cur, c.countdown(p.current) if p.current else None)
            self._sync_prompt()
            if c.state == S.FINISHED and self._last_session != rec.id:
                self._last_session = rec.id
                level = "ok" if rec.outcome == "completed" else "warn"
                if rec.outcome in ("failed", "error", "aborted"):
                    level = "error"
                self.notes.notify(f"Session {rec.outcome}",
                                  f"{p.completed} of {p.total} procedures completed. "
                                  "Open Alignment Report for the full report.", level)
                self.operator.clear()
                c.reset()
                self.viewer._fill_picker()

    def _sync_prompt(self):
        req = self.controller.broker.pending
        if req is not None and req is not self._shown_prompt:
            self._shown_prompt = req
            rec = self.controller.record
            r = rec.steps.get(req.step_id) if req.step_id else None
            self.operator.show_request(req, r.label if r else "")
        elif req is None and self._shown_prompt is not None:
            answered = self._shown_prompt
            self._shown_prompt = None
            self.operator.clear()
            if answered.answer is not None:
                self.notes.notify("Response Executed", f"Your response \u201c{answered.answer}\u201d "
                                  "was sent to the active procedure.")

    # -- actions ---------------------------------------------------------
    def _call(self, fn):
        try:
            fn()
        except SessionError as exc:
            QMessageBox.warning(self, "Alignment", str(exc))

    def _mode_changed(self, mode):
        if mode == "silent" and self.settings.first_run:
            QMessageBox.information(
                self, "Silent mode",
                "Silent mode is disabled while 'First run' is set in Settings "
                "(Beamline_Setup requires confirmation of every step on the first runs).")
            self.status.set_mode("interactive")

    def on_start(self):
        c = self.controller
        steps = self.procs.selection.ordered()
        if not steps:
            QMessageBox.information(self, "Alignment", "No procedures selected.")
            return
        soft = [p for p in c.preflight(steps) if not p.hard]
        if soft:
            msg = "\n".join(f"Step {p.step_id}: {p.text}" for p in soft)
            if QMessageBox.question(self, "Prerequisites",
                                    f"Prerequisite warnings:\n\n{msg}\n\nStart anyway?") != QMessageBox.Yes:
                return
        self.collector.clear()
        self.viewer.show_live()
        self.log.reset([s.id for s in steps])
        self._call(lambda: c.start(steps, interactive=self.status.mode() == "interactive"))

    def on_abort(self):
        if QMessageBox.question(self, "Abort", "Abort the alignment now? Plan cleanup will run."
                                ) == QMessageBox.Yes:
            self._call(self.controller.abort)

    def on_submit(self, value):
        try:
            self.controller.submit_response(value)
        except ValueError as exc:
            self.operator.error.setText(str(exc))

    def open_scan_window(self):
        w = ScanWindow(self.collector, **self._viewer_kw)
        self._windows.append(w)
        w.show()

    def open_report(self):
        self.report_win.populate()
        self.report_win.show()
        self.report_win.raise_()

    def open_settings(self):
        SettingsDialog(self.settings, self, locked=self.controller.active).exec()

    def closeEvent(self, event):
        if self.controller.active:
            QMessageBox.warning(self, "Alignment", "A session is active. Stop or abort it first.")
            event.ignore()
            return
        self._monitor_stop.set()
        try:
            self.backend.unsubscribe(self._token)
        except Exception:
            pass
        for w in self._windows + [self.report_win]:
            w.close()
        event.accept()


def launch(RE, ns=None, mock=False, settings=None):
    app = QApplication.instance() or QApplication(sys.argv)
    app.setStyleSheet(theme.stylesheet())
    settings = settings or Settings.load()
    backend = MockBackend(RE) if mock else HardwareBackend(RE, ns or {})
    try:
        store = SessionStore(settings.database())
    except Exception as exc:
        print(f"alignment_gui: session database unavailable ({exc}); reports of past sessions disabled")
        store = None
    win = MainWindow(backend, settings, store)
    win.show()
    return win
