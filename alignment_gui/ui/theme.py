"""Shared palette, stylesheet and drawn line icons (single source of visual style)."""

import os
import tempfile

from PySide6.QtCore import QPointF, QRectF, Qt
from PySide6.QtGui import (QColor, QFontDatabase, QIcon, QImage, QPainter, QPen, QPixmap,
                           QPolygonF)

ASSETS = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "assets")

# --- palette (design specification 3.1) -------------------------------------
BG, TITLE_BG, PANEL, PANEL2, TABLE_HEAD = "#061426", "#08182C", "#0D2037", "#142A45", "#18334F"
BORDER, DIVIDER = "#456583", "#263E57"
TEXT, TEXT2, DISABLED = "#EDF4FC", "#A8BBD0", "#61758D"
BLUE, CYAN, SELECTED = "#008CFF", "#28D9FF", "#104B83"
GREEN, AMBER, RED, VIOLET = "#43F568", "#FFD24A", "#FF5364", "#8585F8"
DATA, FIT, PLOT_BG, GRID = "#44E4F5", "#F033E6", "#071525", "#29405A"
GREEN_DARK = "#137a2b"

STATUS_COLOURS = {
    "not_selected": DISABLED, "pending": TEXT2, "running": CYAN, "waiting": AMBER,
    "waiting_input": AMBER, "paused": "#4aa3ff", "completed": GREEN, "skipped": "#9aa8b8",
    "failed": RED, "stopped": AMBER, "aborted": RED,
}
STATUS_TEXT = {"completed": "Done"}           # internal state stays 'completed'
STATUS_GLYPH = {"not_selected": "\u25cb", "pending": "\u25cb", "running": "\u25d4",
                "waiting": "\u23f1", "waiting_input": "?", "paused": "\u23f8",
                "completed": "\u2713", "skipped": "\u25cb", "failed": "\u2717",
                "stopped": "\u25a0", "aborted": "\u2b23"}


def font_family():
    have = set(QFontDatabase.families())
    for f in ("Inter", "Segoe UI", "Noto Sans", "DejaVu Sans"):
        if f in have:
            return f
    return "sans-serif"


# --- drawn line icons ---------------------------------------------------------
def icon(name, colour=TEXT, size=20, width=1.8):
    pm = QPixmap(size * 2, size * 2)
    pm.fill(Qt.transparent)
    p = QPainter(pm)
    p.setRenderHint(QPainter.Antialiasing)
    p.scale(2, 2)
    pen = QPen(QColor(colour), width, Qt.SolidLine, Qt.RoundCap, Qt.RoundJoin)
    p.setPen(pen)
    s = size
    r = QRectF(s * .15, s * .15, s * .7, s * .7)
    if name == "play":
        p.setBrush(QColor(colour))
        p.drawPolygon(QPolygonF([QPointF(s * .3, s * .15), QPointF(s * .85, s * .5), QPointF(s * .3, s * .85)]))
    elif name == "pause":
        p.setBrush(QColor(colour))
        p.drawRect(QRectF(s * .22, s * .18, s * .22, s * .64))
        p.drawRect(QRectF(s * .56, s * .18, s * .22, s * .64))
    elif name == "stop":
        p.setBrush(QColor(colour))
        p.drawRect(QRectF(s * .2, s * .2, s * .6, s * .6))
    elif name == "octagon":
        import math
        pts = [QPointF(s / 2 + s * .38 * math.cos(math.radians(22.5 + 45 * i)),
                       s / 2 + s * .38 * math.sin(math.radians(22.5 + 45 * i))) for i in range(8)]
        p.setBrush(Qt.NoBrush)
        p.drawPolygon(QPolygonF(pts))
    elif name == "check":
        p.drawPolyline(QPolygonF([QPointF(s * .2, s * .55), QPointF(s * .42, s * .75), QPointF(s * .82, s * .28)]))
    elif name == "x":
        p.drawLine(QPointF(s * .25, s * .25), QPointF(s * .75, s * .75))
        p.drawLine(QPointF(s * .75, s * .25), QPointF(s * .25, s * .75))
    elif name == "question":
        p.setBrush(QColor(colour))
        p.drawEllipse(r)
        p.setPen(QColor(PANEL))
        f = p.font(); f.setBold(True); f.setPixelSize(int(s * .6)); p.setFont(f)
        p.drawText(r, Qt.AlignCenter, "?")
    elif name == "warn":
        p.setBrush(Qt.NoBrush)
        p.drawPolygon(QPolygonF([QPointF(s * .5, s * .15), QPointF(s * .88, s * .82), QPointF(s * .12, s * .82)]))
        p.drawLine(QPointF(s * .5, s * .4), QPointF(s * .5, s * .62))
        p.drawPoint(QPointF(s * .5, s * .72))
    elif name == "chart":
        for i, h in enumerate((.35, .65, .5, .8)):
            p.drawLine(QPointF(s * (.2 + i * .2), s * .85), QPointF(s * (.2 + i * .2), s * (.85 - h * .7)))
    elif name == "doc":
        p.drawPolygon(QPolygonF([QPointF(s * .22, s * .1), QPointF(s * .6, s * .1), QPointF(s * .8, s * .3),
                                 QPointF(s * .8, s * .9), QPointF(s * .22, s * .9)]))
        for y in (.45, .6, .75):
            p.drawLine(QPointF(s * .35, s * y), QPointF(s * .68, s * y))
    elif name == "gear":
        p.drawEllipse(QRectF(s * .3, s * .3, s * .4, s * .4))
        import math
        for i in range(8):
            a = math.radians(45 * i)
            p.drawLine(QPointF(s / 2 + s * .27 * math.cos(a), s / 2 + s * .27 * math.sin(a)),
                       QPointF(s / 2 + s * .4 * math.cos(a), s / 2 + s * .4 * math.sin(a)))
    elif name == "list":
        for y in (.25, .5, .75):
            p.drawPoint(QPointF(s * .2, s * y))
            p.drawLine(QPointF(s * .35, s * y), QPointF(s * .85, s * y))
    elif name == "wave":
        p.drawPolyline(QPolygonF([QPointF(s * .05, s * .5), QPointF(s * .3, s * .5), QPointF(s * .4, s * .15),
                                  QPointF(s * .55, s * .85), QPointF(s * .65, s * .5), QPointF(s * .95, s * .5)]))
    elif name == "external":
        p.drawRect(QRectF(s * .15, s * .3, s * .55, s * .55))
        p.drawLine(QPointF(s * .5, s * .5), QPointF(s * .85, s * .15))
        p.drawPolyline(QPolygonF([QPointF(s * .6, s * .15), QPointF(s * .85, s * .15), QPointF(s * .85, s * .4)]))
    elif name == "chat":
        p.drawRoundedRect(QRectF(s * .12, s * .15, s * .76, s * .55), 3, 3)
        p.drawPolyline(QPolygonF([QPointF(s * .3, s * .7), QPointF(s * .3, s * .88), QPointF(s * .5, s * .7)]))
    elif name == "ring":
        p.setPen(QPen(QColor(colour), 1.6, Qt.DashLine))
        p.drawEllipse(QRectF(s * .08, s * .3, s * .84, s * .4))
    elif name == "prev":
        p.drawPolyline(QPolygonF([QPointF(s * .62, s * .2), QPointF(s * .32, s * .5), QPointF(s * .62, s * .8)]))
    elif name == "next":
        p.drawPolyline(QPolygonF([QPointF(s * .38, s * .2), QPointF(s * .68, s * .5), QPointF(s * .38, s * .8)]))
    p.end()
    pm.setDevicePixelRatio(2)
    return QIcon(pm)


_INDICATORS = {}


def _indicator_files():
    """PNG images for checkbox/radio/combo/branch drawn once into a temp dir."""
    if _INDICATORS:
        return _INDICATORS
    d = tempfile.mkdtemp(prefix="ixs_gui_")

    def save(name, fn, w=36, h=36):
        img = QImage(w, h, QImage.Format_ARGB32)
        img.fill(Qt.transparent)
        p = QPainter(img)
        p.setRenderHint(QPainter.Antialiasing)
        fn(p, w, h)
        p.end()
        path = os.path.join(d, name + ".png")
        img.save(path)
        _INDICATORS[name] = path.replace("\\", "/")

    def box(checked, hover=False):
        def f(p, w, h):
            p.setPen(QPen(QColor(CYAN if hover else "#7fa6cc"), 2.5))
            p.setBrush(QColor(BLUE) if checked else QColor("#0a1a2e"))
            p.drawRoundedRect(QRectF(3, 3, w - 6, h - 6), 6, 6)
            if checked:
                p.setPen(QPen(QColor("white"), 4, Qt.SolidLine, Qt.RoundCap, Qt.RoundJoin))
                p.drawPolyline(QPolygonF([QPointF(9, 19), QPointF(16, 26), QPointF(28, 10)]))
        return f

    def radio(checked):
        def f(p, w, h):
            p.setPen(QPen(QColor(CYAN if checked else "#7fa6cc"), 2.5))
            p.setBrush(QColor("#0a1a2e"))
            p.drawEllipse(QRectF(3, 3, w - 6, h - 6))
            if checked:
                p.setPen(Qt.NoPen)
                p.setBrush(QColor(CYAN))
                p.drawEllipse(QRectF(11, 11, w - 22, h - 22))
        return f

    def tri(down, colour):
        def f(p, w, h):
            p.setPen(Qt.NoPen)
            p.setBrush(QColor(colour))
            pts = ([QPointF(8, 13), QPointF(28, 13), QPointF(18, 26)] if down
                   else [QPointF(13, 8), QPointF(26, 18), QPointF(13, 28)])
            p.drawPolygon(QPolygonF(pts))
        return f

    save("cb0", box(False)); save("cb1", box(True)); save("cb0h", box(False, True))
    save("cbp", lambda p, w, h: (box(False)(p, w, h), p.setPen(QPen(QColor(CYAN), 4)),
                                 p.drawLine(10, 18, 26, 18)))
    save("rb0", radio(False)); save("rb1", radio(True))
    save("down", tri(True, TEXT)); save("open", tri(True, TEXT)); save("closed", tri(False, TEXT))
    return _INDICATORS


def stylesheet():
    ind = _indicator_files()
    fam = font_family()
    return f"""
* {{ font-family: "{fam}"; font-size: 14px; color: {TEXT}; }}
QMainWindow, QDialog {{ background: {BG}; }}
QWidget#root {{ background: {BG}; }}
QLabel, QCheckBox, QRadioButton {{ background: transparent; }}
QLabel[role="muted"] {{ color: {TEXT2}; font-size: 13px; }}
QLabel[role="heading"] {{ font-size: 20px; font-weight: 600; }}
QLabel[role="value"] {{ font-size: 23px; font-weight: 600; }}
QLabel[role="app-title"] {{ font-size: 28px; font-weight: 600; }}
QFrame[panel="true"] {{ background: qlineargradient(x1:0,y1:0,x2:0,y2:1,stop:0 #10263f,stop:1 {PANEL});
    border: 1px solid {BORDER}; border-radius: 11px; }}
QFrame[panel="true"] QLabel, QFrame[panel="true"] QCheckBox, QFrame[panel="true"] QRadioButton
    {{ border: none; }}
QFrame[panel="header"] {{ background: {TITLE_BG}; border: none; }}
QFrame[card="true"] {{ background: {PANEL2}; border: 1px solid {DIVIDER}; border-radius: 8px; }}
QFrame[card="true"] QLabel {{ border: none; }}
QFrame[active="true"] {{ background: qlineargradient(x1:0,y1:0,x2:1,y2:1,stop:0 #16264f,stop:1 #1d2a63);
    border: 1px solid {VIOLET}; border-radius: 11px; }}
QFrame[active="true"] QLabel, QFrame[active="true"] QRadioButton {{ border: none; }}
QFrame[note="true"] {{ background: qlineargradient(x1:0,y1:0,x2:1,y2:1,stop:0 #0e4a22,stop:1 #0a3a1c);
    border: 1px solid {GREEN}; border-radius: 10px; }}
QFrame[note="true"] QLabel {{ border: none; }}
QFrame[sep="true"] {{ background: {DIVIDER}; border: none; max-width: 1px; }}

QPushButton {{ background: qlineargradient(x1:0,y1:0,x2:0,y2:1,stop:0 #1b3553,stop:1 #12263f);
    border: 1px solid {BORDER}; border-radius: 8px; padding: 7px 14px; font-size: 15px; font-weight: 500; }}
QPushButton:hover {{ border-color: {CYAN}; }}
QPushButton:pressed {{ background: #0c1d33; }}
QPushButton:focus {{ border: 1px solid {CYAN}; }}
QPushButton:disabled {{ color: {DISABLED}; border-color: {DIVIDER}; background: #0f2036; }}
QPushButton:checked, QPushButton[selected="true"] {{
    background: qlineargradient(x1:0,y1:0,x2:0,y2:1,stop:0 #2aa2ff,stop:1 {BLUE}); border: 1px solid {CYAN}; }}
QPushButton[kind="start"] {{ background: qlineargradient(x1:0,y1:0,x2:0,y2:1,stop:0 #1fae3d,stop:1 #0f7a28);
    border: 1px solid {GREEN}; }}
QPushButton[kind="pause"] {{ background: qlineargradient(x1:0,y1:0,x2:0,y2:1,stop:0 #1d78d8,stop:1 #0d4f9e);
    border: 1px solid {CYAN}; }}
QPushButton[kind="stop"] {{ background: qlineargradient(x1:0,y1:0,x2:0,y2:1,stop:0 #2a3f5a,stop:1 #1a2c44);
    border: 1px solid {BORDER}; }}
QPushButton[kind="abort"] {{ background: qlineargradient(x1:0,y1:0,x2:0,y2:1,stop:0 #b02a3c,stop:1 #701624);
    border: 1px solid {RED}; }}
QPushButton[kind="submit"] {{ background: qlineargradient(x1:0,y1:0,x2:0,y2:1,stop:0 #2aa2ff,stop:1 {BLUE});
    border: 1px solid {CYAN}; }}
QPushButton[kind="start"]:disabled, QPushButton[kind="pause"]:disabled,
QPushButton[kind="stop"]:disabled, QPushButton[kind="abort"]:disabled, QPushButton[kind="submit"]:disabled
    {{ background: #0f2036; border-color: {DIVIDER}; color: {DISABLED}; }}
QPushButton[kind="tool"] {{ background: {PANEL}; border: 1px solid {BORDER}; padding: 6px 12px; }}
QPushButton[kind="tool"]:hover {{ border-color: {CYAN}; }}
QPushButton[kind="seg"] {{ border-radius: 0; background: #0a1a2e; border: 1px solid {DIVIDER}; }}
QPushButton[kind="seg"]:checked:disabled {{ color: {TEXT}; }}
QPushButton[kind="seg"]:checked {{ background: qlineargradient(x1:0,y1:0,x2:0,y2:1,stop:0 #2aa2ff,stop:1 {BLUE});
    border: 1px solid {CYAN}; }}
QPushButton[kind="seg"][pos="left"] {{ border-top-left-radius: 8px; border-bottom-left-radius: 8px; }}
QPushButton[kind="seg"][pos="right"] {{ border-top-right-radius: 8px; border-bottom-right-radius: 8px; }}

QCheckBox, QRadioButton {{ spacing: 8px; }}
QCheckBox::indicator, QRadioButton::indicator {{ width: 18px; height: 18px; }}
QCheckBox::indicator:unchecked {{ image: url({ind['cb0']}); }}
QCheckBox::indicator:unchecked:hover {{ image: url({ind['cb0h']}); }}
QCheckBox::indicator:checked {{ image: url({ind['cb1']}); }}
QCheckBox::indicator:indeterminate {{ image: url({ind['cbp']}); }}
QRadioButton::indicator:unchecked {{ image: url({ind['rb0']}); }}
QRadioButton::indicator:checked {{ image: url({ind['rb1']}); }}

QTreeWidget, QTableWidget, QListWidget, QLineEdit, QTextBrowser {{ background: transparent;
    border: none; outline: 0; font-size: 14px; }}
QTreeWidget::indicator {{ width: 18px; height: 18px; }}
QTreeWidget::indicator:unchecked {{ image: url({ind['cb0']}); }}
QTreeWidget::indicator:checked {{ image: url({ind['cb1']}); }}
QTreeWidget::indicator:indeterminate {{ image: url({ind['cbp']}); }}
QTreeWidget::branch {{ background: transparent; }}
QHeaderView::section {{ background: {TABLE_HEAD}; color: {TEXT}; border: none; padding: 5px 4px;
    font-size: 14px; }}
QTableWidget {{ gridline-color: transparent; font-size: 13px; }}
QTableWidget::item {{ border-bottom: 1px solid {DIVIDER}; padding: 2px 4px; }}
QLineEdit {{ background: #0a1a2e; border: 1px solid {BORDER}; border-radius: 6px; padding: 6px; }}
QLineEdit:focus {{ border-color: {CYAN}; }}
QComboBox {{ background: #0a1a2e; border: 1px solid {BORDER}; border-radius: 8px; padding: 6px 10px; }}
QComboBox:hover {{ border-color: {CYAN}; }}
QComboBox::drop-down {{ border: none; width: 24px; }}
QComboBox::down-arrow {{ image: url({ind['down']}); width: 12px; height: 12px; }}
QComboBox QAbstractItemView {{ background: {PANEL2}; border: 1px solid {BORDER};
    selection-background-color: {SELECTED}; }}
QDoubleSpinBox, QSpinBox {{ background: #0a1a2e; border: 1px solid {BORDER}; border-radius: 6px; padding: 4px; }}
QProgressBar {{ background: #17304d; border: 1px solid {DIVIDER}; border-radius: 9px; text-align: center;
    color: transparent; min-height: 18px; max-height: 20px; }}
QProgressBar::chunk {{ border-radius: 8px; background: qlineargradient(x1:0,y1:0,x2:0,y2:1,
    stop:0 #5dff7e,stop:1 #1fbf3c); }}
QProgressBar[small="true"] {{ min-height: 10px; max-height: 12px; border-radius: 6px; }}
QProgressBar[small="true"]::chunk {{ border-radius: 5px; }}
QScrollBar:vertical {{ background: transparent; width: 9px; margin: 0; }}
QScrollBar::handle:vertical {{ background: {BORDER}; border-radius: 4px; min-height: 24px; }}
QScrollBar::add-line, QScrollBar::sub-line {{ height: 0; width: 0; }}
QScrollBar:horizontal {{ height: 9px; background: transparent; }}
QScrollBar::handle:horizontal {{ background: {BORDER}; border-radius: 4px; }}
QSplitter::handle {{ background: transparent; }}
QToolTip {{ background: {PANEL2}; color: {TEXT}; border: 1px solid {BORDER}; }}
QMessageBox {{ background: {PANEL}; }}
"""
