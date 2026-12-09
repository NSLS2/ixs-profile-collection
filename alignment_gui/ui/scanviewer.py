"""Data Viewer panel: Scan Plot / XBPM1 Image modes (native PyQtGraph plot)."""

import os

import pyqtgraph as pg
from PySide6.QtCore import Qt, QTimer
from PySide6.QtGui import QPixmap
from PySide6.QtWidgets import (QCheckBox, QComboBox, QFileDialog, QFrame, QHBoxLayout, QLabel,
                               QMainWindow, QStackedWidget, QVBoxLayout)

from ..scans import scan_statistics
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

    def __init__(self, collector, detach=None):
        super().__init__("Data Viewer", "wave")
        self.collector = collector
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
        self.combo.currentIndexChanged.connect(self._draw)
        self.prev.clicked.connect(lambda: self._step(-1))
        self.next.clicked.connect(lambda: self._step(+1))
        self.export.clicked.connect(self._export)
        self.timer = QTimer(self)
        self.timer.timeout.connect(self.refresh)
        self.timer.start(500)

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
        scans, images = self.collector.snapshot()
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
        st = scan_statistics(x, y)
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

    def __init__(self, collector):
        super().__init__()
        self.setWindowTitle("Scan Viewer")
        self.viewer = ScanViewer(collector)
        self.setCentralWidget(self.viewer)
        self.resize(800, 600)
