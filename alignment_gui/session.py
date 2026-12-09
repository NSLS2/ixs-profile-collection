"""Session data model and progress arithmetic (no Qt)."""

from __future__ import annotations

import time
import uuid
from dataclasses import dataclass, field
from typing import Any, Optional

NOT_SELECTED, PENDING, RUNNING, WAITING = "not_selected", "pending", "running", "waiting"
WAITING_INPUT, PAUSED, COMPLETED, SKIPPED = "waiting_input", "paused", "completed", "skipped"
FAILED, STOPPED, ABORTED = "failed", "stopped", "aborted"

STATUS_LABELS = {
    NOT_SELECTED: "Not selected", PENDING: "Pending", RUNNING: "Running",
    WAITING: "Waiting", WAITING_INPUT: "Waiting for operator input", PAUSED: "Paused",
    COMPLETED: "Completed", SKIPPED: "Skipped", FAILED: "Failed", STOPPED: "Stopped",
    ABORTED: "Aborted",
}
FINAL = {COMPLETED, SKIPPED, FAILED, STOPPED, ABORTED}
ACTIVE = {RUNNING, WAITING, WAITING_INPUT, PAUSED}

# Controller states
IDLE, S_RUNNING, S_PAUSED, STOPPING, ABORTING, FINISHED = (
    "idle", "running", "paused", "stopping", "aborting", "finished")

INFO, WARNING, ERROR = "INFO", "WARNING", "ERROR"
OPERATOR_INPUT = "operator_input"   # log category: requests, responses, acknowledgments
SEVERITIES = (INFO, WARNING, ERROR)


@dataclass
class StepRecord:
    id: str
    name: str
    kind: str
    phase: int
    status: str = NOT_SELECTED
    started: Optional[float] = None
    ended: Optional[float] = None
    reason: str = ""
    quality: Optional[str] = None
    result: Any = None
    wait_total: Optional[float] = None

    @property
    def label(self) -> str:
        return f"{self.id} {self.name}"

    @property
    def elapsed(self) -> Optional[float]:
        if self.started is None:
            return None
        return (self.ended or time.time()) - self.started


@dataclass
class LogEntry:
    ts: float
    severity: str
    message: str
    step_id: Optional[str] = None
    category: str = ""


@dataclass
class PromptRecord:
    ts_asked: float
    ts_answered: Optional[float]
    step_id: Optional[str]
    question: str
    kind: str
    answer: Optional[str]


@dataclass
class SessionRecord:
    id: str = field(default_factory=lambda: time.strftime("%Y%m%dT%H%M%S") + "-" + uuid.uuid4().hex[:6])
    mode: str = "interactive"
    started: float = field(default_factory=time.time)
    finished: Optional[float] = None
    outcome: str = "running"
    initial_conditions: dict = field(default_factory=dict)
    final_conditions: dict = field(default_factory=dict)
    selected: list = field(default_factory=list)
    steps: dict = field(default_factory=dict)      # id -> StepRecord (all catalog steps)
    order: list = field(default_factory=list)      # catalog order of ids
    log: list = field(default_factory=list)
    prompts: list = field(default_factory=list)
    scans: list = field(default_factory=list)      # reference dicts (see ScanCollector.references)
    images: list = field(default_factory=list)     # dicts: step_id, path, note
    framework_reports: list = field(default_factory=list)

    def selected_records(self):
        return [self.steps[i] for i in self.order if i in self.selected]


@dataclass
class Progress:
    completed: int
    total: int
    phase1: tuple          # (done, total)
    phase2: tuple
    current: Optional[str]
    elapsed: float

    @property
    def fraction(self) -> float:
        return self.completed / self.total if self.total else 0.0


def compute_progress(rec: SessionRecord, now: Optional[float] = None) -> Progress:
    """Progress relative to the steps selected for this session only.

    Skipped steps count as done (they are no longer pending); unselected optional
    scans never enter the denominator.
    """
    sel = rec.selected_records()
    done = lambda r: r.status in (COMPLETED, SKIPPED)  # noqa: E731
    p = {1: [0, 0], 2: [0, 0]}
    for r in sel:
        p[r.phase][1] += 1
        p[r.phase][0] += done(r)
    current = next((r.id for r in sel if r.status in ACTIVE), None)
    end = rec.finished or (now if now is not None else time.time())
    return Progress(sum(done(r) for r in sel), len(sel), tuple(p[1]), tuple(p[2]),
                    current, max(0.0, end - rec.started))


def classify_line(line: str) -> str:
    low = line.lower()
    if "error" in low or "traceback" in low or "failed" in low:
        return ERROR
    if "warn" in low:
        return WARNING
    return INFO
