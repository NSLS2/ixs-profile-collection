"""Report window and settings dialog."""

import os
import time

from PySide6.QtWidgets import (QLabel, QCheckBox, QComboBox, QDialog, QDialogButtonBox, QDoubleSpinBox,
                               QFileDialog, QFormLayout, QHBoxLayout, QLineEdit, QMainWindow,
                               QMessageBox, QPushButton, QSpinBox, QTextBrowser, QVBoxLayout, QWidget)

from .. import report


class ReportWindow(QMainWindow):
    def __init__(self, store, collector, get_current, settings):
        super().__init__()
        self.setWindowTitle("Alignment Report")
        self.resize(900, 700)
        self.store, self.collector, self.get_current, self.settings = store, collector, get_current, settings
        self.rec = None
        w = QWidget()
        lay = QVBoxLayout(w)
        row = QHBoxLayout()
        self.combo = QComboBox()
        self.combo.setMinimumWidth(320)
        b_html, b_pdf = QPushButton("Export HTML"), QPushButton("Export PDF")
        row.addWidget(self.combo, 1)
        row.addWidget(b_html)
        row.addWidget(b_pdf)
        lay.addLayout(row)
        self.session_label = QLabel("")
        lay.addWidget(self.session_label)
        self.view = QTextBrowser()
        lay.addWidget(self.view)
        self.setCentralWidget(w)
        self.combo.currentIndexChanged.connect(self._load)
        b_html.clicked.connect(lambda: self.export("html"))
        b_pdf.clicked.connect(lambda: self.export("pdf"))

    def populate(self):
        self.combo.blockSignals(True)
        self.combo.clear()
        cur = self.get_current()
        if cur is not None:
            self.combo.addItem(f"Current session {cur.id} ({cur.outcome})", cur.id)
        for sid, mode, started, finished, outcome in (self.store.list_sessions(10) if self.store else []):
            if cur is None or sid != cur.id:
                self.combo.addItem(f"{time.strftime('%Y-%m-%d %H:%M', time.localtime(started))}  "
                                   f"{sid}  {outcome}", sid)
        self.combo.blockSignals(False)
        self._load()

    def _record(self):
        sid = self.combo.currentData()
        cur = self.get_current()
        if cur is not None and cur.id == sid:
            return cur
        return self.store.load(sid) if (self.store and sid) else None

    def _kw(self, rec):
        scans, images = self.collector.snapshot()
        cur = self.get_current()
        if cur is None or rec.id != cur.id:
            scans, images = [], []     # live scan data belongs to the current session
        return dict(scans=scans, images=images, report_dir=self.settings.report_dir)

    def _load(self):
        self.rec = self._record()
        if self.rec is None:
            self.view.setHtml("<p>No session recorded yet.</p>")
        else:
            self.view.setHtml(report.build_html(self.rec, **self._kw(self.rec), pdf=True))
            cur = self.get_current()
            live = cur is not None and cur.id == self.rec.id
            self.session_label.setText(
                f"Session {self.rec.id} \u00b7 {self.rec.outcome} \u00b7 "
                f"{time.strftime('%b %d %H:%M', time.localtime(self.rec.started))} \u00b7 "
                + ("LIVE" if live else "ARCHIVED"))
            self.session_label.setStyleSheet(
                f"font-weight:600; color:{'#28D9FF' if live else '#FFD24A'};")

    def export(self, kind):
        if self.rec is None:
            return
        default = os.path.join(self.settings.report_dir, f"alignment_{self.rec.id}.{kind}")
        path, _ = QFileDialog.getSaveFileName(self, f"Export {kind.upper()}", default,
                                              f"{kind.upper()} (*.{kind})")
        if not path:
            return
        try:
            (report.export_html if kind == "html" else report.export_pdf)(self.rec, path,
                                                                          **self._kw(self.rec))
            QMessageBox.information(self, "Report", f"Saved {path}")
        except Exception as exc:
            QMessageBox.critical(self, "Report", f"Export failed: {exc}")


class SettingsDialog(QDialog):
    def __init__(self, settings, parent=None, locked=False):
        super().__init__(parent)
        self.setWindowTitle("Settings")
        self.settings = settings
        form = QFormLayout(self)
        self.w = {}

        def add(name, widget, label):
            self.w[name] = widget
            form.addRow(label, widget)

        add("report_dir", QLineEdit(settings.report_dir), "Report directory")
        add("db_path", QLineEdit(settings.db_path), "Session database (blank = report dir)")
        for name, label in (("dcm_warmup_s", "DCM warm-up wait (s)"), ("crl_warmup_s", "CRL warm-up wait (s)"),
                            ("orbit_settle_s", "Orbit settle wait (s)"), ("hrm_warmup_s", "HRM warm-up wait (s)")):
            sb = QDoubleSpinBox()
            sb.setRange(0, 86400)
            sb.setValue(getattr(settings, name))
            add(name, sb, label)
        cb = QCheckBox("First run: confirm every step (silent mode disabled)")
        cb.setChecked(settings.first_run)
        add("first_run", cb, "Beamline_Setup policy")
        cb2 = QCheckBox("Ask before each procedure")
        cb2.setChecked(settings.confirm_each_step)
        add("confirm_each_step", cb2, "Interactive mode")
        sp = QSpinBox()
        sp.setRange(200, 60000)
        sp.setValue(settings.poll_ms)
        add("poll_ms", sp, "Readback refresh (ms)")
        if locked:
            for w in self.w.values():
                w.setEnabled(False)
            form.addRow(QDialogButtonBox(QDialogButtonBox.Close, accepted=self.accept, rejected=self.reject))
            return
        box = QDialogButtonBox(QDialogButtonBox.Save | QDialogButtonBox.Cancel)
        box.accepted.connect(self._save)
        box.rejected.connect(self.reject)
        form.addRow(box)

    def _save(self):
        for name, w in self.w.items():
            if isinstance(w, QLineEdit):
                setattr(self.settings, name, w.text().strip())
            elif isinstance(w, QCheckBox):
                setattr(self.settings, name, w.isChecked())
            else:
                setattr(self.settings, name, w.value())
        try:
            self.settings.save()
        except OSError as exc:
            QMessageBox.warning(self, "Settings", f"Could not save: {exc}")
        self.accept()
