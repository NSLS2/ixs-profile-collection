"""Operator Input panel and Execution Log panel."""

import time

from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QBrush, QColor
from PySide6.QtWidgets import (QAbstractItemView, QButtonGroup, QComboBox, QHBoxLayout, QLineEdit,
                               QListWidget, QListWidgetItem, QRadioButton, QVBoxLayout)

from .. import session as S
from ..prompts import CHOICE, CONFIRM, NUMBER, YES_NO, PromptRequest
from . import theme
from .base import Panel, button, label, set_prop

FILTERS = ["All", "Information", "Operator input", "Warnings", "Errors"]


class OperatorPanel(Panel):
    submitted = Signal(str)

    def __init__(self):
        super().__init__("Operator Input", "chat")
        self.request = None
        self.badge = label("")
        self.head.addWidget(self.badge)
        self.heading = label("")
        self.heading.setStyleSheet("font-size:18px; font-weight:600;")
        self.question = label("No operator response required.", "muted")
        self.question.setWordWrap(True)
        self.question.setStyleSheet("font-size:16px;")
        self.body.addWidget(self.heading)
        self.body.addWidget(self.question)
        self.options = QVBoxLayout()
        self.options.setSpacing(4)
        self.body.addLayout(self.options)
        self.group = QButtonGroup(self)
        self.field = QLineEdit()
        self.field.returnPressed.connect(self._submit)
        self.body.addWidget(self.field)
        self.error = label("")
        self.error.setStyleSheet(f"color:{theme.RED};")
        self.body.addWidget(self.error)
        self.body.addStretch(1)
        row = QHBoxLayout()
        row.addStretch(1)
        self.submit = button("Submit Response", "submit", "check")
        self.submit.setMinimumHeight(38)
        self.submit.clicked.connect(self._submit)
        row.addWidget(self.submit)
        self.body.addLayout(row)
        self.clear()

    def clear(self):
        self.request = None
        for b in list(self.group.buttons()):
            self.group.removeButton(b)
            self.options.removeWidget(b)
            b.deleteLater()
        set_prop(self, "panel", True)
        set_prop(self, "active", False)
        self.heading.setText("")
        self.question.setText("No operator response required.")
        self.question.setProperty("role", "muted")
        self.badge.setText("")
        self.badge.setStyleSheet("")
        self.error.setText("")
        self.field.clear()
        self.field.hide()
        self.submit.setEnabled(False)

    def show_request(self, req: PromptRequest, heading=""):
        self.clear()
        self.request = req
        set_prop(self, "panel", False)
        set_prop(self, "active", True)
        self.heading.setText(heading)
        self.question.setText(req.text.strip())
        self.badge.setText("  \u26a0  Response Required  ")
        self.badge.setStyleSheet(f"color:{theme.AMBER}; font-weight:600; border:1px solid {theme.AMBER};"
                                 "border-radius:6px; background:#3a3000; padding:3px 6px;")
        self.submit.setEnabled(True)
        if req.kind in (YES_NO, CONFIRM, CHOICE):
            labels = ({"yes": "Yes", "no": "No"} if req.kind != CHOICE
                      else {o: str(o) for o in req.options})
            for value, text in labels.items():
                rb = QRadioButton(text)
                rb.setProperty("value", value)
                rb.setStyleSheet("font-size:15px; padding:4px;")
                rb.toggled.connect(lambda on, rb=rb: rb.setStyleSheet(
                    "font-size:15px; padding:4px; border-radius:8px;"
                    + (f"background:{theme.SELECTED};" if on else "")))
                self.group.addButton(rb)
                self.options.addWidget(rb)
            self.group.buttons()[0].setChecked(True)
        else:
            self.field.show()
            self.field.setPlaceholderText("number" if req.kind == NUMBER else "text")
            self.field.setFocus()

    def _submit(self):
        if self.request is None or not self.submit.isEnabled():
            return
        if self.group.buttons():
            b = self.group.checkedButton()
            value = b.property("value") if b else ""
        else:
            value = self.field.text()
        try:
            self.request.validate(value)
        except ValueError as exc:
            self.error.setText(str(exc))
            return
        self.error.setText("")
        self.submit.setEnabled(False)       # no repeated submission
        self.submitted.emit(str(value))


def _event_icon(e):
    m = e.message.lower()
    if e.category == S.OPERATOR_INPUT:
        if m.startswith("waiting"):
            return theme.icon("question", theme.CYAN)
        return theme.icon("check", theme.GREEN)
    if e.severity == S.ERROR:
        return theme.icon("x", theme.RED)
    if e.severity == S.WARNING:
        return theme.icon("stop" if ("stop" in m or "abort" in m or "interrupt" in m) else "warn",
                          theme.AMBER)
    if "completed" in m or "finished" in m:
        return theme.icon("check", theme.GREEN)
    if "started" in m or m.startswith("proceeding"):
        return theme.icon("play", theme.TEXT)
    return theme.icon("play", theme.TEXT2)


class LogPanel(Panel):
    def __init__(self):
        super().__init__("Execution Log", "doc")
        self.entries = []
        self.sev = QComboBox()
        self.sev.addItems(FILTERS)
        self.proc = QComboBox()
        self.proc.addItem("All procedures")
        self.head.addWidget(self.sev)
        self.head.addWidget(self.proc)
        self.list = QListWidget()
        self.list.setSelectionMode(QAbstractItemView.NoSelection)
        self.list.setFocusPolicy(Qt.NoFocus)
        self.list.setStyleSheet("QListWidget{background:transparent;border:none;font-size:13px;}"
                                f"QListWidget::item{{padding:4px 2px;border-bottom:1px solid {theme.DIVIDER};}}")
        self.body.addWidget(self.list)
        self.sev.currentIndexChanged.connect(self._refilter)
        self.proc.currentIndexChanged.connect(self._refilter)

    def reset(self, step_ids=()):
        self.entries = []
        self.list.clear()
        self.proc.blockSignals(True)
        self.proc.clear()
        self.proc.addItem("All procedures")
        self.proc.addItems(list(step_ids))
        self.proc.blockSignals(False)

    def _wanted(self, e):
        f, p = self.sev.currentText(), self.proc.currentText()
        ok = {"All": True,
              "Information": e.severity == S.INFO and e.category != S.OPERATOR_INPUT,
              "Operator input": e.category == S.OPERATOR_INPUT,
              "Warnings": e.severity == S.WARNING,
              "Errors": e.severity == S.ERROR}[f]
        return ok and (p == "All procedures" or e.step_id == p)

    def _add(self, e):
        ts = time.strftime("%H:%M:%S", time.localtime(e.ts))
        it = QListWidgetItem(_event_icon(e), f"{ts}   {e.message}")
        it.setToolTip(f"{e.severity}" + (f"  step {e.step_id}" if e.step_id else ""))
        if e.category == S.OPERATOR_INPUT:
            it.setBackground(QBrush(QColor("#0f3a5e" if e.message.lower().startswith("waiting")
                                           else "#0f4a28")))
        elif e.severity == S.ERROR:
            it.setForeground(QBrush(QColor(theme.RED)))
        elif e.severity == S.WARNING:
            it.setForeground(QBrush(QColor(theme.AMBER)))
        self.list.addItem(it)

    def sync(self, log):
        new = log[len(self.entries):]
        self.entries.extend(new)
        bar = self.list.verticalScrollBar()
        at_end = bar.value() >= bar.maximum() - 4
        for e in new:
            if self._wanted(e):
                self._add(e)
        if new and at_end:       # keep following unless the operator scrolled back
            self.list.scrollToBottom()

    def _refilter(self):
        self.list.clear()
        for e in self.entries:
            if self._wanted(e):
                self._add(e)

    @property
    def table(self):             # compatibility: row-count access used by tests
        return self.list
