"""Overall Progress panel and Execution Controls panel."""

from PySide6.QtCore import Signal
from PySide6.QtWidgets import QHBoxLayout, QProgressBar, QVBoxLayout

from .. import session as S
from . import theme
from .base import Panel, button, label, set_prop


def fmt_time(sec):
    sec = int(sec)
    return f"{sec // 3600:d}:{sec % 3600 // 60:02d}:{sec % 60:02d}"


def _pct(done, total):
    return f"{done} / {total} ({round(100 * done / total) if total else 0}%)"


class _PhaseCard(Panel):
    def __init__(self, title):
        super().__init__(margins=(12, 8, 12, 8))
        self.setProperty("panel", False)
        self.setProperty("card", True)
        self.body.setSpacing(4)
        row = QHBoxLayout()
        self.t = label(title)
        self.t.setStyleSheet("font-weight:600; font-size:15px;")
        self.v = label("")
        row.addWidget(self.t)
        row.addStretch(1)
        row.addWidget(self.v)
        self.body.addLayout(row)
        self.bar = QProgressBar()
        self.bar.setProperty("small", True)
        self.bar.setTextVisible(False)
        self.body.addWidget(self.bar)

    def update_phase(self, done, total):
        self.bar.setMaximum(max(total, 1))
        self.bar.setValue(done)
        self.v.setText("Not selected" if total == 0 else _pct(done, total))
        self.v.setStyleSheet(f"color:{theme.DISABLED};" if total == 0 else "")


class ProgressPanel(Panel):
    def __init__(self):
        super().__init__("Overall Progress")
        self.summary = label("0 / 0 completed (0%)")
        self.summary.setStyleSheet("font-size:16px;")
        self.head.addWidget(self.summary)
        self.overall = QProgressBar()
        self.overall.setTextVisible(False)
        self.body.addWidget(self.overall)
        cards = QHBoxLayout()
        self.c1 = _PhaseCard("Phase I \u2014 HRM OUT")
        self.c2 = _PhaseCard("Phase II \u2014 HRM IN")
        chev = label("\u203a")
        chev.setStyleSheet("font-size:22px; font-weight:700;")
        cards.addWidget(self.c1, 1)
        cards.addWidget(chev)
        cards.addWidget(self.c2, 1)
        self.body.addLayout(cards)
        info = QHBoxLayout()
        self.current = label("Current: \u2013", "muted")
        self.elapsed = label("Elapsed: 0:00:00", "muted")
        self.countdown = label("")
        self.countdown.setStyleSheet(f"color:{theme.AMBER};")
        info.addWidget(self.current)
        info.addStretch(1)
        info.addWidget(self.countdown)
        info.addStretch(1)
        info.addWidget(self.elapsed)
        self.body.addLayout(info)

    def update_progress(self, p: S.Progress, current_name="", countdown=None):
        self.overall.setMaximum(max(p.total, 1))
        self.overall.setValue(p.completed)
        self.summary.setText(f"{p.completed} / {p.total} completed ({100 * p.fraction:.1f}%)")
        self.c1.update_phase(*p.phase1)
        self.c2.update_phase(*p.phase2)
        self.current.setText(f"Current: {current_name or '\u2013'}")
        self.elapsed.setText(f"Elapsed: {fmt_time(p.elapsed)}")
        self.countdown.setText("" if countdown is None else
                               f"Stabilization: {fmt_time(countdown)} remaining")


class ControlsPanel(Panel):
    start, pause, resume, stop, abort = (Signal() for _ in range(5))

    def __init__(self):
        super().__init__("Execution Controls")
        self.state_label = label("Idle")
        self.state_label.setStyleSheet("font-size:15px; font-weight:600;")
        self.head.addWidget(label("State:", "muted"))
        self.head.addWidget(self.state_label)
        row = QHBoxLayout()
        row.setSpacing(10)
        self.b_start = button("Start", "start", "play", "Execute the selected procedures")
        self.b_pause = button("Pause", "pause", "pause", "Pause at the next RunEngine checkpoint")
        self.b_stop = button("Stop", "stop", "stop", "Finish the current procedure, then stop")
        self.b_abort = button("Abort", "abort", "octagon",
                              "Interrupt now (not a replacement for the hardware E-stop)")
        for b in (self.b_start, self.b_pause, self.b_stop, self.b_abort):
            b.setMinimumHeight(46)
            row.addWidget(b, 1)
        self.body.addLayout(row)
        self._paused = False
        self.b_start.clicked.connect(self.start)
        self.b_stop.clicked.connect(self.stop)
        self.b_abort.clicked.connect(self.abort)
        self.b_pause.clicked.connect(lambda: (self.resume if self._paused else self.pause).emit())

    def set_state(self, text, colour):
        self.state_label.setText(text)
        self.state_label.setStyleSheet(f"font-size:15px; font-weight:600; color:{colour};")

    def apply(self, controls, paused):
        self._paused = paused
        self.b_start.setEnabled(controls["start"])
        self.b_pause.setText("Resume" if paused else "Pause")
        self.b_pause.setIcon(theme.icon("play" if paused else "pause"))
        self.b_pause.setEnabled(controls["resume"] if paused else controls["pause"])
        self.b_stop.setEnabled(controls["stop"])
        self.b_abort.setEnabled(controls["abort"])
