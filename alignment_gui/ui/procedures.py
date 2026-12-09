"""Alignment Procedures panel: scope buttons, optional-scan checkbox, selectable table."""

import time

from PySide6.QtCore import QSize, Qt, Signal
from PySide6.QtGui import QCursor
from PySide6.QtGui import QBrush, QColor, QFont
from PySide6.QtWidgets import (QAbstractItemView, QCheckBox, QHBoxLayout, QHeaderView,
                               QTreeWidget, QTreeWidgetItem)

from .. import session as S
from ..selection import Selection
from ..steps import PHASE_TITLES
from . import theme
from .base import Panel, Segmented, button

COL_SEL, COL_ID, COL_NAME, COL_KIND, COL_STATUS = range(5)


class ProcedurePanel(Panel):
    selection_changed = Signal()

    def __init__(self, catalog):
        super().__init__("Alignment Procedures", "list")
        self.catalog = list(catalog)
        self.selection = Selection(self.catalog)
        self.locked = False
        self._building = False
        self._scope = "full"

        self.scope = Segmented(["Full Sequence", "Phase I Only", "Phase II Only"])
        self.scope.clicked.connect(lambda i: self.set_scope(("full", "p1", "p2")[i]))
        self.body.addWidget(self.scope)
        row = QHBoxLayout()
        n_opt = sum(s.optional for s in self.catalog)
        self.opt = QCheckBox(f"Include Optional Scans ({n_opt})")
        self.opt.clicked.connect(self._opt_clicked)
        self.clear_btn = button("Clear", icon="x")
        self.clear_btn.clicked.connect(self.clear)
        row.addWidget(self.opt)
        row.addStretch(1)
        row.addWidget(self.clear_btn)
        self.body.addLayout(row)

        self.tree = QTreeWidget()
        self.tree.setColumnCount(5)
        self.tree.setHeaderLabels(["", "ID", "Procedure (Beamline_setup)", "Kind", "Status"])
        self.tree.setSelectionMode(QAbstractItemView.NoSelection)
        self.tree.setUniformRowHeights(True)
        self.tree.setIndentation(0)
        self.tree.setRootIsDecorated(False)
        self.tree.setFocusPolicy(Qt.NoFocus)
        hdr = self.tree.header()
        hdr.setStretchLastSection(False)
        hdr.setSectionResizeMode(COL_NAME, QHeaderView.Stretch)
        for c, w in ((COL_SEL, 34), (COL_ID, 42), (COL_KIND, 70), (COL_STATUS, 112)):
            hdr.setSectionResizeMode(c, QHeaderView.Fixed)
            self.tree.setColumnWidth(c, w)
        self.body.addWidget(self.tree, 1)

        bold = QFont(); bold.setBold(True)
        self.items, self.phase_items = {}, {}
        for ph, title in PHASE_TITLES.items():
            it = QTreeWidgetItem(self.tree, ["\u25be  " + title.replace("\u2013", "\u2014")
                                             + f" (Steps {'1\u201320' if ph == 1 else '21\u201324'})"])
            it.setFlags(Qt.ItemIsEnabled | Qt.ItemIsUserCheckable)
            it.setCheckState(COL_SEL, Qt.Unchecked)
            for c in range(5):
                it.setBackground(c, QBrush(QColor("#154a86")))
                it.setFont(c, bold)
            it.setData(0, Qt.UserRole, ph)
            self.phase_items[ph] = it
        for s in self.catalog:
            it = QTreeWidgetItem(self.phase_items[s.phase],
                                 ["", s.id, s.name, "Optional" if s.optional else "Auto", ""])
            it.setFlags(Qt.ItemIsEnabled | Qt.ItemIsUserCheckable)
            it.setCheckState(COL_SEL, Qt.Unchecked)
            if s.optional:
                f = QFont(); f.setItalic(True)
                for c in (COL_ID, COL_NAME, COL_KIND):
                    it.setFont(c, f)
                    it.setForeground(c, QBrush(QColor(theme.TEXT2)))
            it.setTextAlignment(COL_KIND, Qt.AlignCenter)
            self.items[s.id] = it
        self.tree.expandAll()
        for it in self.phase_items.values():
            it.setFirstColumnSpanned(True)
            it.setSizeHint(0, QSize(0, 28))
        for it in self.items.values():
            it.setSizeHint(0, QSize(0, 25))
        self.tree.itemChanged.connect(self._item_changed)
        self.tree.itemClicked.connect(self._on_click)
        self.set_scope("full")

    # -- selection -> UI ------------------------------------------------------
    def _sync(self):
        self._building = True
        for sid, it in self.items.items():
            it.setCheckState(COL_SEL, Qt.Checked if sid in self.selection.selected else Qt.Unchecked)
        for ph, pit in self.phase_items.items():
            kids = [self.items[s.id] for s in self.catalog if s.phase == ph]
            n = sum(k.checkState(COL_SEL) == Qt.Checked for k in kids)
            pit.setCheckState(COL_SEL, Qt.Unchecked if n == 0 else
                              Qt.Checked if n == len(kids) else Qt.PartiallyChecked)
        opt_ids = {s.id for s in self.catalog if s.optional}
        self.opt.setChecked(opt_ids <= self.selection.selected)
        self._building = False
        self.selection_changed.emit()
        self.show_statuses(getattr(self, "_record", None))

    def set_scope(self, scope):
        self._scope = scope
        inc = self.opt.isChecked()
        if scope == "full":
            self.selection.full_sequence(inc)
        elif scope == "p1":
            self.selection.phase(1, inc)
        elif scope == "p2":
            self.selection.phase(2, inc)
        self.scope.set_checked({"full": 0, "p1": 1, "p2": 2}.get(scope))
        self._sync()

    def _custom(self):
        self._scope = "custom"
        self.scope.set_checked(None)

    def clear(self):
        if self.locked:
            return
        self._custom()
        self.selection.clear()
        self._sync()

    def _opt_clicked(self, on):
        if self.locked:
            self._sync()
            return
        scope = {"p1": 1, "p2": 2}.get(self._scope)
        for s in self.catalog:
            if s.optional and (scope is None or s.phase == scope):
                self.selection.set(s.id, on)
        self._sync()

    def _item_changed(self, item, col):
        if self._building or col != COL_SEL:
            return
        if self.locked:
            self._sync()
            return
        self._custom()
        if item in self.phase_items.values():
            on = item.checkState(COL_SEL) != Qt.Unchecked
            ph = item.data(0, Qt.UserRole)
            for s in self.catalog:
                if s.phase == ph and (not s.optional or self.opt.isChecked() or not on):
                    self.selection.set(s.id, on)
        else:
            self.selection.set(item.text(COL_ID), item.checkState(COL_SEL) == Qt.Checked)
        self._sync()

    def _on_click(self, item, col):
        x = self.tree.viewport().mapFromGlobal(QCursor.pos()).x()
        if item in self.phase_items.values() and x > 34:
            self.toggle_phase(item)

    def toggle_phase(self, item):
        """Collapse/expand a phase; the selection is untouched."""
        item.setExpanded(not item.isExpanded())
        t = item.text(COL_SEL)
        item.setText(COL_SEL, ("\u25b8" if not item.isExpanded() else "\u25be") + t[1:])

    # -- execution state -> UI ------------------------------------------------
    def set_locked(self, locked):
        self.locked = locked
        for w in (self.scope, self.opt, self.clear_btn):
            w.setEnabled(not locked)

    def show_statuses(self, record):
        self._record = record
        self._building = True
        spin = "\u25d4\u25d1\u25d5\u25cf"[int(time.time() * 4) % 4]
        for sid, it in self.items.items():
            r = record.steps.get(sid) if record else None
            if r is None:
                key = "pending" if sid in self.selection.selected else "not_selected"
            else:
                key = r.status
            if key == "not_selected" and sid in self.selection.selected:
                key = "pending"
            text = theme.STATUS_TEXT.get(key, S.STATUS_LABELS[key])
            if key == "waiting_input":
                text = "Waiting"
            glyph = spin if key == "running" else theme.STATUS_GLYPH[key]
            it.setText(COL_STATUS, f"{glyph} {text}")
            it.setToolTip(COL_STATUS, S.STATUS_LABELS[key])
            it.setForeground(COL_STATUS, QBrush(QColor(theme.STATUS_COLOURS[key])))
            it.setTextAlignment(COL_STATUS, Qt.AlignLeft | Qt.AlignVCenter)
            active = r is not None and r.status in S.ACTIVE
            for c in range(5):
                it.setBackground(c, QBrush(QColor(theme.SELECTED)) if active else QBrush())
        self._building = False
