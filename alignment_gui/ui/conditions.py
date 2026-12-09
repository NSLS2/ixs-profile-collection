"""Beam condition bar: banner, beam indicator, ring current, CRL, HRM, mode selector."""

import os

from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QColor, QLinearGradient, QPainter, QPixmap
from PySide6.QtWidgets import QFrame, QHBoxLayout, QLabel, QVBoxLayout, QWidget

from . import theme
from .base import Panel, Segmented, label

STATE_COLOUR = {"IN": theme.GREEN, "OUT": theme.CYAN, "MOVING": theme.AMBER, "LOW": theme.AMBER,
                "UNKNOWN": theme.AMBER, "UNAVAILABLE": theme.RED}
CRL_TEXT = {"IN": "IN (Focus)", "OUT": "OUT (Bypass)", "MOVING": "MOVING",
            "UNKNOWN": "UNKNOWN", "UNAVAILABLE": "DISCONNECTED"}
HRM_TEXT = {"UNAVAILABLE": "DISCONNECTED"}


class Banner(QWidget):
    """Decorative strip, faded into the panel colour on its right edge."""

    def __init__(self):
        super().__init__()
        self.pm = QPixmap(os.path.join(theme.ASSETS, "beamline_banner.png"))
        self.setMinimumWidth(120)

    def paintEvent(self, _):
        p = QPainter(self)
        p.setRenderHint(QPainter.SmoothPixmapTransform)
        if not self.pm.isNull():
            s = self.pm.scaled(self.size(), Qt.KeepAspectRatioByExpanding, Qt.SmoothTransformation)
            p.drawPixmap(0, 0, s, 0, 0, self.width(), self.height())
        g = QLinearGradient(self.width() * .55, 0, self.width(), 0)
        g.setColorAt(0, QColor(13, 32, 55, 0))
        g.setColorAt(1, QColor(13, 32, 55, 255))
        p.fillRect(self.rect(), g)


class _Equip(QWidget):
    def __init__(self, name, icon_file):
        super().__init__()
        lay = QHBoxLayout(self)
        lay.setContentsMargins(6, 0, 6, 0)
        lay.setSpacing(10)
        pic = QLabel()
        pm = QPixmap(os.path.join(theme.ASSETS, icon_file))
        pic.setPixmap(pm.scaledToHeight(48, Qt.SmoothTransformation))
        lay.addWidget(pic)
        box = QVBoxLayout()
        box.setSpacing(0)
        self.name = label(name)
        self.name.setProperty("role", "muted")
        self.name.setStyleSheet("font-size:16px; font-weight:500;")
        self.value = label("--", "value")
        box.addStretch(1)
        box.addWidget(self.name)
        box.addWidget(self.value)
        box.addStretch(1)
        lay.addLayout(box)

    def show_state(self, text, colour):
        self.value.setText(text)
        self.value.setStyleSheet(f"color:{colour};")


class BeamConditionBar(Panel):
    mode_changed = Signal(str)

    def __init__(self):
        super().__init__(margins=(0, 0, 14, 0))
        self.setFixedHeight(100)
        row = QHBoxLayout()
        row.setSpacing(18)
        self.body.addLayout(row)
        self.banner = Banner()
        row.addWidget(self.banner, 3)
        beam = QHBoxLayout()
        beam.addWidget(label("Beam Condition"))
        beam.itemAt(0).widget().setStyleSheet("font-size:17px; font-weight:500;")
        self.dot = QLabel("\u25cf")
        beam.addWidget(self.dot)
        w = QWidget(); w.setLayout(beam)
        row.addWidget(w, 2)
        ring = QHBoxLayout()
        ic = QLabel()
        ic.setPixmap(theme.icon("ring", theme.GREEN, 44).pixmap(44, 44))
        ring.addWidget(ic)
        rb = QVBoxLayout(); rb.setSpacing(0)
        rl = label("Ring Current", "muted"); rl.setStyleSheet("font-size:16px;")
        self.ring_value = label("--", "value")
        rb.addStretch(1); rb.addWidget(rl); rb.addWidget(self.ring_value); rb.addStretch(1)
        ring.addLayout(rb)
        w = QWidget(); w.setLayout(ring)
        row.addWidget(w, 3)
        row.addWidget(self._vsep())
        self.crl = _Equip("CRL", "crl_icon.png")
        row.addWidget(self.crl, 3)
        row.addWidget(self._vsep())
        self.hrm = _Equip("HRM", "hrm_icon.png")
        row.addWidget(self.hrm, 3)
        row.addWidget(self._vsep())
        mode = QVBoxLayout()
        mh = label("Execution Mode")
        mh.setStyleSheet("font-size:17px; font-weight:500;")
        mode.addWidget(mh)
        self.mode_ctl = Segmented(["Silent", "Interactive"])
        self.mode_ctl.setMinimumWidth(240)
        self.mode_ctl.set_checked(1)
        self.mode_ctl.clicked.connect(lambda i: self.mode_changed.emit(("silent", "interactive")[i]))
        mode.addWidget(self.mode_ctl)
        w = QWidget(); w.setLayout(mode)
        row.addWidget(w, 3)

    @staticmethod
    def _vsep():
        s = QFrame(); s.setProperty("sep", True); s.setFixedHeight(56)
        return s

    def set_mode(self, mode):
        self.mode_ctl.set_checked(0 if mode == "silent" else 1)

    def mode(self):
        return "silent" if self.mode_ctl.checked() == 0 else "interactive"

    def set_mode_enabled(self, on):
        self.mode_ctl.setEnabled(on)

    def update_conditions(self, c):
        if c.ring_current is None:
            self.ring_value.setText("DISCONNECTED")
            self.ring_value.setStyleSheet(f"color:{theme.RED}; font-size:18px;")
            col = theme.DISABLED
        else:
            col = theme.GREEN if c.ring_state == "IN" else theme.AMBER
            self.ring_value.setText(f"{c.ring_current:.1f} mA")
            self.ring_value.setStyleSheet(f"color:{col};")
        self.dot.setStyleSheet(f"color:{col}; font-size:18px;")
        self.crl.show_state(CRL_TEXT.get(c.crl, c.crl), STATE_COLOUR.get(c.crl, theme.TEXT2))
        self.hrm.show_state(HRM_TEXT.get(c.hrm, c.hrm), STATE_COLOUR.get(c.hrm, theme.TEXT2))
