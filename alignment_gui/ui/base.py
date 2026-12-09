"""Small shared widget helpers."""

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (QButtonGroup, QFrame, QHBoxLayout, QLabel, QPushButton,
                               QVBoxLayout, QWidget)

from . import theme


def set_prop(w, name, value):
    w.setProperty(name, value)
    w.style().unpolish(w)
    w.style().polish(w)


def label(text="", role=None):
    l = QLabel(text)
    if role:
        l.setProperty("role", role)
    return l


def button(text, kind=None, icon=None, tooltip=None):
    b = QPushButton(text)
    if kind:
        b.setProperty("kind", kind)
    if icon:
        b.setIcon(theme.icon(icon))
    if tooltip:
        b.setToolTip(tooltip)
    return b


class Panel(QFrame):
    """Rounded, bordered panel with an optional icon + heading row (``self.head``)."""

    def __init__(self, title="", icon=None, margins=(14, 12, 14, 12)):
        super().__init__()
        self.setProperty("panel", True)
        self.body = QVBoxLayout(self)
        self.body.setContentsMargins(*margins)
        self.body.setSpacing(8)
        self.head = QHBoxLayout()
        if title:
            if icon:
                ic = QLabel()
                ic.setPixmap(theme.icon(icon, theme.CYAN, 24).pixmap(24, 24))
                self.head.addWidget(ic)
            self.title = label(title, "heading")
            self.head.addWidget(self.title)
            self.head.addStretch(1)
            self.body.addLayout(self.head)


class Segmented(QWidget):
    """Mutually exclusive button row. Emits the clicked index."""
    clicked = Signal(int)

    def __init__(self, labels, exclusive=True):
        super().__init__()
        lay = QHBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(0)
        self.group = QButtonGroup(self)
        self.group.setExclusive(exclusive)
        self.buttons = []
        for i, t in enumerate(labels):
            b = QPushButton(t)
            b.setCheckable(True)
            b.setProperty("kind", "seg")
            b.setProperty("pos", "left" if i == 0 else "right" if i == len(labels) - 1 else "mid")
            b.clicked.connect(lambda _=False, i=i: self.clicked.emit(i))
            self.group.addButton(b, i)
            lay.addWidget(b, 1)
            self.buttons.append(b)

    def set_checked(self, i):
        if i is None:
            self.group.setExclusive(False)
            for b in self.buttons:
                b.setChecked(False)
            self.group.setExclusive(True)
        else:
            self.buttons[i].setChecked(True)

    def checked(self):
        return self.group.checkedId()
