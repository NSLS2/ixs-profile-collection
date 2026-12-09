"""Application header: NSLS-II placeholder, IXS logo, title, toolbar."""

import os

from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QPixmap
from PySide6.QtWidgets import QFrame, QHBoxLayout, QLabel

from . import theme
from .base import button, label


def _sep():
    s = QFrame()
    s.setProperty("sep", True)
    s.setFixedHeight(44)
    return s


class HeaderBar(QFrame):
    scan_viewer_clicked = Signal()
    report_clicked = Signal()
    settings_clicked = Signal()

    def __init__(self):
        super().__init__()
        self.setProperty("panel", "header")
        self.setFixedHeight(64)
        lay = QHBoxLayout(self)
        lay.setContentsMargins(14, 4, 14, 4)
        lay.setSpacing(14)
        # Text-only placeholder until the approved NSLS-II artwork is supplied.
        ns = QLabel("NSLS-II")
        ns.setStyleSheet("font-size:30px; font-weight:700; letter-spacing:1px;")
        ns.setToolTip("Placeholder: approved NSLS-II graphical logo to be added")
        lay.addWidget(ns)
        lay.addWidget(_sep())
        logo = QLabel()
        pm = QPixmap(os.path.join(theme.ASSETS, "ixs_logo.png"))
        logo.setPixmap(pm.scaledToHeight(52, Qt.SmoothTransformation))
        lay.addWidget(logo)
        lay.addWidget(_sep())
        lay.addWidget(label("IXS Beamline Alignment Manager", "app-title"))
        lay.addStretch(1)
        for text, ic, sig in (("Scan Viewer", "chart", self.scan_viewer_clicked),
                              ("Alignment Report", "doc", self.report_clicked),
                              ("Settings", "gear", self.settings_clicked)):
            b = button(text, "tool", ic)
            b.clicked.connect(sig)
            lay.addWidget(b)
