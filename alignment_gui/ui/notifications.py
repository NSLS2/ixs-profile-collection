"""Execution notification cards."""

from PySide6.QtWidgets import QHBoxLayout, QLabel, QVBoxLayout, QWidget

from . import theme
from .base import Panel, button, label, set_prop

LEVELS = {"ok": (theme.GREEN, "check", "#0e4a22"), "warn": (theme.AMBER, "warn", "#4a3a00"),
          "error": (theme.RED, "x", "#4a1220")}


class _Note(Panel):
    def __init__(self, title, text, level, on_close):
        super().__init__(margins=(14, 10, 14, 10))
        colour, ic, bg = LEVELS[level]
        self.setProperty("panel", False)
        self.setProperty("note", True)
        self.setStyleSheet(f"QFrame[note=\"true\"]{{background:{bg}; border:1px solid {colour};"
                           "border-radius:10px;}")
        row = QHBoxLayout()
        pic = QLabel()
        pic.setPixmap(theme.icon(ic, colour, 26, 2.4).pixmap(26, 26))
        t = label(title)
        t.setStyleSheet("font-size:19px; font-weight:600;")
        x = button("", "tool", "x")
        x.setFixedSize(30, 30)
        x.setStyleSheet("border:none; background:transparent;")
        x.clicked.connect(lambda: on_close(self))
        row.addWidget(pic)
        row.addWidget(t)
        row.addStretch(1)
        row.addWidget(x)
        self.body.addLayout(row)
        body = label(text)
        body.setWordWrap(True)
        self.body.addWidget(body)


class NotificationArea(QWidget):
    MAX = 2

    def __init__(self):
        super().__init__()
        self.lay = QVBoxLayout(self)
        self.lay.setContentsMargins(0, 0, 0, 0)

    def _close(self, w):
        self.lay.removeWidget(w)
        w.deleteLater()

    def notify(self, title, text, level="ok"):
        while self.lay.count() >= self.MAX:
            self._close(self.lay.itemAt(0).widget())
        self.lay.addWidget(_Note(title, text, level, self._close))
