"""Data Viewer panel: Scan Plot / XBPM1 Image modes (native PyQtGraph plot)."""

import os
import threading
import time

import pyqtgraph as pg
from PySide6.QtCore import Qt, QTimer
from PySide6.QtGui import QPixmap
from PySide6.QtWidgets import (QCheckBox, QComboBox, QFileDialog, QFrame, QHBoxLayout, QLabel,
                               QMainWindow, QStackedWidget, QVBoxLayout)

from ..scans import ImageData, scan_statistics, scans_from_tiled
from . import theme
from .base import Panel, Segmented, button, label

pg.setConfigOptions(antialias=True, background=theme.PLOT_BG, foreground=theme.TEXT2)


class _Stat(QFrame):
    def __init__(self, title):
        super().__init__()
        self.setProperty("card", True)
        v = QVBoxLayout(self)
        v.setContentsMargins(12, 6, 12, 6)
        v.setSpacing(0)
        v.addWidget(label(title))
        self.value = label("\u2013", "value")
        self.value.setStyleSheet(f"color:{theme.GREEN}; font-size:23px; font-weight:600;")
        v.addWidget(self.value)

    def set(self, text):
        self.value.setText(text)


class ScanViewer(Panel):
    """``collector`` is a :class:`alignment_gui.scans.ScanCollector`."""

    def __init__(self, collector, detach=None, store=None, get_current=None,
                 tiled_client=None, timeout=10.0):
        super().__init__("Data Viewer", "wave")
        self.collector = collector
        self.store, self.get_current = store, get_current or (lambda: None)
        self.tiled_client, self.timeout = tiled_client or (lambda: None), timeout
        self._arch = None            # None = live; else dict(rec, scans, images, loading)
        self._all = []
        self._items = []
        self.follow = QCheckBox("Follow")
        self.follow.setChecked(True)
        self.follow.setToolTip("Automatically follow the active scan")
        self.head.addWidget(self.follow)
        if detach:
            b = button("", "tool", "external", "Open in a separate window")
            b.setFixedSize(34, 30)
            b.clicked.connect(detach)
            self.head.addWidget(b)
        bar = QHBoxLayout()
        self.session_label = label("")
        self.session_label.setStyleSheet("font-size:13px; font-weight:600;")
        self.picker = QComboBox()
        self.picker.setMinimumWidth(150)
        self.picker.setToolTip("Show the live session or one of the 10 latest stored sessions")
        self.live_btn = button("Back to live", "tool")
        self.live_btn.clicked.connect(self.show_live)
        bar.addWidget(self.session_label, 1)
        bar.addWidget(self.picker)
        bar.addWidget(self.live_btn)
        self.body.addLayout(bar)
        self.mode = Segmented(["Scan Plot", "XBPM1 Image"])
        self.mode.set_checked(0)
        self.mode.clicked.connect(lambda _: self._rebuild(force=True))
        self.body.addWidget(self.mode)
        nav = QHBoxLayout()
        nav.addWidget(label("Scan:"))
        self.combo = QComboBox()
        self.combo.setMinimumWidth(160)
        self.prev = button("", "tool", "prev", "Previous scan")
        self.next = button("", "tool", "next", "Next scan")
        for b in (self.prev, self.next):
            b.setFixedSize(42, 34)
        self.export = button("Export", "tool")
        nav.addWidget(self.combo, 1)
        nav.addWidget(self.prev)
        nav.addWidget(self.next)
        nav.addWidget(self.export)
        self.body.addLayout(nav)

        self.stack = QStackedWidget()
        self.plot = pg.PlotWidget()
        self.plot.showGrid(x=True, y=True, alpha=0.5)
        self.plot.getPlotItem().getAxis("left").setPen(pg.mkPen(theme.GRID))
        self.plot.getPlotItem().getAxis("bottom").setPen(pg.mkPen(theme.GRID))
        self.plot.addLegend(offset=(-10, 10))
        self.measured = self.plot.plot([], [], pen=None, symbol="o", symbolSize=8,
                                       symbolBrush=theme.DATA, symbolPen=pg.mkPen(theme.DATA),
                                       name="Measured")
        self.fitcurve = self.plot.plot([], [], pen=pg.mkPen(theme.FIT, width=2.5), name="Fit")
        self.peakline = pg.InfiniteLine(angle=90, pen=pg.mkPen("#ffffff", style=Qt.DashLine))
        self.plot.addItem(self.peakline)
        self.image = QLabel("No image")
        self.image.setAlignment(Qt.AlignCenter)
        self.stack.addWidget(self.plot)
        self.stack.addWidget(self.image)
        self.body.addWidget(self.stack, 1)
        stats = QHBoxLayout()
        self.stat = {}
        for key, title in (("peak", "Peak"), ("fwhm", "FWHM"), ("max", "Max Intensity")):
            card = _Stat(title)
            stats.addWidget(card)
            self.stat[key] = card
        self.body.addLayout(stats)
        self.note = label("", "muted")
        self.body.addWidget(self.note)
        self.combo.currentIndexChanged.connect(self._draw)
        self.prev.clicked.connect(lambda: self._step(-1))
        self.next.clicked.connect(lambda: self._step(+1))
        self.export.clicked.connect(self._export)
        self.picker.activated.connect(self._picked)
        self._fill_picker()
        self._update_label()
        self.timer = QTimer(self)
        self.timer.timeout.connect(self.refresh)
        self.timer.start(500)

    # -- live / archived sessions ---------------------------------------------
    def is_archived(self):
        return self._arch is not None

    def _fill_picker(self):
        self.picker.blockSignals(True)
        self.picker.clear()
        self.picker.addItem("Current session", None)
        if self.store is not None:
            cur = self.get_current()
            for sid, mode, started, finished, outcome in self.store.list_sessions(10):
                if cur is not None and sid == cur.id:
                    continue
                self.picker.addItem(f"{time.strftime('%m-%d %H:%M', time.localtime(started))}  "
                                    f"{sid[-6:]}  {outcome}", sid)
        self.picker.blockSignals(False)

    def _picked(self, i):
        sid = self.picker.itemData(i)
        self.show_live() if sid is None else self.show_archived(sid)

    def show_live(self):
        self._arch = None
        self.follow.setEnabled(True)
        self.follow.setChecked(True)
        self.picker.blockSignals(True)
        self.picker.setCurrentIndex(0)
        self.picker.blockSignals(False)
        self._update_label()
        self._rebuild(force=True)

    def show_archived(self, session_id):
        """Load a stored session; scan data are rebuilt from Tiled on a worker thread."""
        rec = self.store.load(session_id) if self.store else None
        if rec is None:
            return
        arch = {"rec": rec, "scans": [], "images": [], "loading": True}
        self._arch = arch
        self.follow.setChecked(False)
        self.follow.setEnabled(False)
        images = [ImageData(d["step_id"], d["path"], d.get("note", "")) for d in rec.images]
        arch["images"] = images
        client = self.tiled_client()

        def work():
            try:
                arch["scans"] = scans_from_tiled(client, rec.scans, self.timeout)
            finally:
                arch["loading"] = False

        threading.Thread(target=work, daemon=True, name="alignment-tiled").start()
        j = self.picker.findData(session_id)
        if j >= 0:
            self.picker.blockSignals(True)
            self.picker.setCurrentIndex(j)
            self.picker.blockSignals(False)
        self._update_label()
        self._rebuild(force=True)

    def _update_label(self):
        if self._arch is None:
            rec = self.get_current()
            txt = "Session: none yet" if rec is None else (
                f"Session {rec.id} \u00b7 {rec.outcome} \u00b7 "
                f"{time.strftime('%b %d %H:%M', time.localtime(rec.started))} \u00b7 LIVE")
            colour = theme.CYAN
        else:
            rec = self._arch["rec"]
            txt = (f"Session {rec.id} \u00b7 {rec.outcome} \u00b7 "
                   f"{time.strftime('%b %d %H:%M', time.localtime(rec.started))} \u00b7 ARCHIVED"
                   + (" \u00b7 loading from Tiled\u2026" if self._arch["loading"] else ""))
            colour = theme.AMBER
        self.session_label.setText(txt)
        self.session_label.setStyleSheet(f"font-size:13px; font-weight:600; color:{colour};")
        self.live_btn.setEnabled(self._arch is not None)

    def _snapshot(self):
        if self._arch is not None:
            return list(self._arch["scans"]), list(self._arch["images"])
        return self.collector.snapshot()

    def _is_images(self):
        return self.mode.checked() == 1

    def _step(self, d):
        self.follow.setChecked(False)
        self.combo.setCurrentIndex(max(0, min(self.combo.count() - 1, self.combo.currentIndex() + d)))

    @staticmethod
    def _title(kind, o):
        if kind == "image":
            return f"XBPM1 image (Step {o.step_id})"
        import time
        return f"{o.title}, {time.strftime('%H:%M:%S', time.localtime(o.started))}" if o.started else o.title

    def refresh(self):
        self._rebuild(force=False)

    def _rebuild(self, force):
        self._update_label()
        scans, images = self._snapshot()
        items = ([("image", i) for i in images] if self._is_images() else [("scan", s) for s in scans])
        key = [id(o) for _, o in items]
        if force or key != [id(o) for _, o in self._items]:
            self._items = items
            self.combo.blockSignals(True)
            cur = self.combo.currentIndex()
            self.combo.clear()
            for kind, o in items:
                self.combo.addItem(self._title(kind, o))
            self.combo.setCurrentIndex(len(items) - 1 if (self.follow.isChecked() or cur < 0) else cur)
            self.combo.blockSignals(False)
        elif self.follow.isChecked() and items:
            active = [i for i, (k, o) in enumerate(items) if k == "scan" and not o.done]
            if active and self.combo.currentIndex() != active[-1]:
                self.combo.blockSignals(True)
                self.combo.setCurrentIndex(active[-1])
                self.combo.blockSignals(False)
        self._draw()

    def _draw(self):
        i = self.combo.currentIndex()
        if not (0 <= i < len(self._items)):
            self.measured.setData([], [])
            self.fitcurve.setData([], [])
            self.peakline.hide()
            for s in self.stat.values():
                s.set("\u2013")
            if self._is_images():
                self.stack.setCurrentWidget(self.image)
                self.image.setText("No XBPM1 image")
            else:
                self.stack.setCurrentWidget(self.plot)
            return
        kind, o = self._items[i]
        if kind == "image":
            self.stack.setCurrentWidget(self.image)
            if os.path.exists(o.path) and o.path.lower().endswith((".png", ".jpg")):
                self.image.setPixmap(QPixmap(o.path).scaled(self.image.size(), Qt.KeepAspectRatio,
                                                            Qt.SmoothTransformation))
            else:
                self.image.setText(f"Image: {o.path}\n{o.note}")
            for s in self.stat.values():
                s.set("\u2013")
            return
        self.stack.setCurrentWidget(self.plot)
        x, y = o.curve()
        self.measured.setData(x, y)
        self.plot.setLabel("bottom", o.x_name, color=theme.TEXT2, **{"font-size": "13px"})
        self.plot.setLabel("left", "Intensity (a.u.)", color=theme.TEXT2, **{"font-size": "13px"})
        if o.fit is not None:
            self.fitcurve.setData(o.fit[0], o.fit[1])
        else:
            self.fitcurve.setData([], [])
        archived = self.is_archived()
        st = (o.saved_stats or {}) if archived else scan_statistics(x, y)
        self.note.setText(
            ("Archived: saved statistics. " + ("Scan data unavailable in Tiled." if o.unavailable else
                                               "Points rebuilt from Tiled."))
            if archived else "Statistics are computed from the measured points (informational).")
        fmt = {"peak": "{:.3f}", "fwhm": "{:.3f}", "max": "{:,.0f}"}
        for k, card in self.stat.items():
            card.set(fmt[k].format(st[k]) if k in st else "\u2013")
        if "peak" in st:
            self.peakline.setValue(st["peak"])
            self.peakline.show()
        else:
            self.peakline.hide()

    def _export(self):
        path, _ = QFileDialog.getSaveFileName(self, "Export plot", "scan.png", "PNG (*.png);;SVG (*.svg)")
        if path:
            self.export_to(path)

    def export_to(self, path):
        from pyqtgraph.exporters import ImageExporter, SVGExporter
        exp = SVGExporter(self.plot.plotItem) if path.endswith(".svg") else ImageExporter(self.plot.plotItem)
        exp.export(path)
        return path


class ScanWindow(QMainWindow):
    """Independent, resizable scan plotting window (for a second monitor)."""

    def __init__(self, collector, **kw):
        super().__init__()
        self.setWindowTitle("Scan Viewer")
        self.viewer = ScanViewer(collector, **kw)
        self.setCentralWidget(self.viewer)
        self.resize(800, 600)
