"""Operator prompts: route the plans' blocking ``input()`` calls to the GUI.

The existing alignment plans call the builtin ``input`` (``mcm_setup(ask=input)``).
While a session runs, :class:`PromptBroker` replaces ``builtins.input`` so those
calls become :class:`PromptRequest` objects shown in the Operator Input panel. The
plan thread blocks until a response is submitted (interactive mode). In silent mode
a prompt means a decision cannot be made automatically: :class:`SilentModePrompt`
is raised so the step fails safely with the reason.
"""

from __future__ import annotations

import builtins
import re
import threading
import time
from contextlib import contextmanager
from dataclasses import dataclass, field
from typing import Callable, Optional

YES_NO, CHOICE, NUMBER, TEXT, CONFIRM = "yes_no", "choice", "number", "text", "confirm"
KINDS = (YES_NO, CHOICE, NUMBER, TEXT, CONFIRM)

_YESNO_RE = re.compile(r"\((?:yes\s*/\s*no|y\s*/\s*n)\)|\[(?:y\s*/\s*n|yes\s*/\s*no)\]", re.I)
_CHOICE_RE = re.compile(r"[\(\[]\s*([\w .-]+(?:\s*/\s*[\w .-]+){1,})\s*[\)\]]\s*:?\s*$")


class SilentModePrompt(RuntimeError):
    """A plan asked the operator something in silent mode."""


class PromptCancelled(RuntimeError):
    """The pending prompt was cancelled (stop/abort)."""


@dataclass
class PromptRequest:
    text: str
    kind: str = TEXT
    options: tuple = ()
    step_id: Optional[str] = None
    created: float = field(default_factory=time.time)
    answer: Optional[str] = None
    answered: float = 0.0
    _event: threading.Event = field(default_factory=threading.Event, repr=False)

    def validate(self, value) -> str:
        """Return the normalised answer string or raise ValueError."""
        s = str(value).strip()
        if self.kind in (YES_NO, CONFIRM):
            low = s.lower()
            if low in ("y", "yes", "true", "1"):
                return "yes"
            if low in ("n", "no", "false", "0"):
                return "no"
            raise ValueError("answer yes or no")
        if self.kind == CHOICE:
            for opt in self.options:
                if s.lower() == str(opt).lower():
                    return str(opt)
            raise ValueError(f"choose one of: {', '.join(map(str, self.options))}")
        if self.kind == NUMBER:
            try:
                float(s)
            except ValueError:
                raise ValueError("enter a number") from None
            return s
        return s


def classify_prompt(text: str) -> PromptRequest:
    """Infer the kind of a plan prompt from its wording."""
    if _YESNO_RE.search(text):
        return PromptRequest(text, YES_NO, ("yes", "no"))
    m = _CHOICE_RE.search(text)
    if m:
        opts = tuple(o.strip() for o in m.group(1).split("/"))
        return PromptRequest(text, CHOICE, opts)
    return PromptRequest(text, TEXT)


class PromptBroker:
    """Thread-safe hand-over of prompts from the plan thread to the GUI."""

    def __init__(self):
        self._lock = threading.Lock()
        self.pending: Optional[PromptRequest] = None
        self.interactive = True
        self.step_id: Optional[str] = None
        self.on_request: Optional[Callable[[PromptRequest], None]] = None
        self.on_answer: Optional[Callable[[PromptRequest], None]] = None
        self._cancelled = False

    # -- plan side ---------------------------------------------------------
    def ask(self, text="", request: Optional[PromptRequest] = None) -> str:
        if not self.interactive:
            raise SilentModePrompt(
                f"operator decision required in silent mode: {str(text).strip()[:200]}")
        req = request or classify_prompt(str(text))
        req.step_id = self.step_id
        self._cancelled = False
        if self.on_request:
            self.on_request(req)    # record it before the GUI can see/answer it
        with self._lock:
            self.pending = req
        req._event.wait()
        with self._lock:
            self.pending = None
        if self._cancelled and req.answer is None:
            raise PromptCancelled("prompt cancelled")
        return req.answer

    # -- GUI side ----------------------------------------------------------
    def submit(self, value) -> str:
        """Validate and deliver the response. Raises ValueError if invalid or
        if no response is pending."""
        with self._lock:
            req = self.pending
        if req is None or req._event.is_set():
            raise ValueError("no response is requested")
        answer = req.validate(value)
        req.answer, req.answered = answer, time.time()
        if self.on_answer:
            self.on_answer(req)
        req._event.set()
        return answer

    def cancel(self):
        """Release a waiting plan thread (used by Stop/Abort)."""
        with self._lock:
            req = self.pending
            self._cancelled = True
        if req is not None and not req._event.is_set():
            req._event.set()

    # -- builtins.input hook ----------------------------------------------
    @contextmanager
    def installed(self, interactive: bool):
        """Replace ``builtins.input`` for the duration of a session."""
        original = builtins.input
        self.interactive = interactive

        def gui_input(prompt=""):
            return self.ask(prompt)

        builtins.input = gui_input
        try:
            yield self
        finally:
            builtins.input = original
