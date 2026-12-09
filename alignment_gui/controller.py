"""Alignment session controller (no Qt).

Runs the selected ``Beamline_Setup`` step factories, in the predefined order, as
one plan on the *existing* RunEngine (the one authorised hardware context). The
Beamline_Setup alignment code itself is not modified or duplicated.

Control semantics
-----------------
Start   builds one plan from the selected steps and runs ``RE(plan)`` on a worker
        thread. A second session cannot be started while one is active.
Pause   ``RE.request_pause(defer=True)``: pauses at the next RunEngine checkpoint.
        Plans without checkpoints keep running until they finish their step.
Resume  ``RE.resume()``.
Stop    graceful: the current step finishes, remaining selected steps are marked
        Stopped. While paused it calls ``RE.stop()``.
Abort   ``RE.abort()``: the RunEngine cancels the plan and runs its cleanup.
"""

from __future__ import annotations

import queue
import sys
import threading
import time
import traceback
from typing import Callable, Optional

from bluesky.utils import RequestAbort, RequestStop, RunEngineInterrupted

from . import session as S
from .monitor import BeamlineMonitor
from .prompts import PromptBroker, PromptCancelled, PromptRequest, SilentModePrompt
from .selection import check_prerequisites
from .steps import WAIT_STEPS, StepInfo


class SessionError(RuntimeError):
    """The requested session action is not allowed in the current state."""


class _Tee:
    """Copy plan output (stdout) into the execution log, line by line."""

    def __init__(self, original, sink):
        self._orig, self._sink, self._buf = original, sink, ""

    def write(self, text):
        try:
            self._orig.write(text)
        except Exception:
            pass
        self._buf += text
        while "\n" in self._buf:
            line, self._buf = self._buf.split("\n", 1)
            if line.strip(" *=-\t"):
                self._sink(line.rstrip())
        return len(text)

    def flush(self):
        try:
            self._orig.flush()
        except Exception:
            pass

    def __getattr__(self, name):
        return getattr(self._orig, name)


class SessionController:
    def __init__(self, backend, settings, store=None, clock: Callable = time.time):
        self.backend, self.settings, self.store, self.clock = backend, settings, store, clock
        self.broker = PromptBroker()
        self.broker.on_request = self._on_prompt_request
        self.broker.on_answer = self._on_prompt_answer
        self.monitor: BeamlineMonitor = backend.monitor(settings)
        self.state = S.IDLE
        self.record: Optional[S.SessionRecord] = None
        self.events: "queue.Queue[str]" = queue.Queue()
        self._lock = threading.RLock()
        self._cmds: "queue.Queue[str]" = queue.Queue()
        self._thread: Optional[threading.Thread] = None
        self._stop_req = self._abort_req = False
        self._current: Optional[str] = None
        self._open_prompt: Optional[S.PromptRecord] = None
        self.collector = None                      # ScanCollector, set by the GUI
        self.on_result: Optional[Callable] = None   # (step_id, result) for the GUI viewers

    # ------------------------------------------------------------------
    # Introspection
    # ------------------------------------------------------------------
    @property
    def active(self) -> bool:
        return self.state in (S.S_RUNNING, S.S_PAUSED, S.STOPPING, S.ABORTING)

    def available_controls(self) -> dict:
        st = self.state
        return {"start": not self.active, "pause": st == S.S_RUNNING,
                "resume": st == S.S_PAUSED, "stop": st in (S.S_RUNNING, S.S_PAUSED),
                "abort": st in (S.S_RUNNING, S.S_PAUSED, S.STOPPING)}

    def _emit(self, kind="update"):
        self.events.put(kind)

    def log(self, message, severity=S.INFO, step_id=None, category=""):
        rec = self.record
        if rec is None:
            return
        rec.log.append(S.LogEntry(self.clock(), severity, message,
                                  step_id if step_id is not None else self._current,
                                  category))
        self._emit("log")

    def _set_state(self, state):
        self.state = state
        self._emit("state")

    # ------------------------------------------------------------------
    # Start
    # ------------------------------------------------------------------
    def preflight(self, steps: list[StepInfo]):
        """Prerequisite problems for ``steps`` against the current hardware state."""
        return check_prerequisites(steps, self.monitor.read().states())

    def start(self, steps: list[StepInfo], interactive: bool = True, wait: bool = False):
        with self._lock:
            if self.active:
                raise SessionError("an alignment session is already active")
            if not steps:
                raise SessionError("no procedures selected")
            if not interactive and self.settings.first_run:
                raise SessionError("silent mode is disabled while 'first run' is set in Settings "
                                   "(Beamline_Setup requires confirmation of every step)")
            hard = [p for p in self.preflight(steps) if p.hard]
            if hard:
                raise SessionError("missing prerequisites:\n" + "\n".join(
                    f"  step {p.step_id}: {p.text}" for p in hard))
            catalog = self.backend.build_catalog(interactive, self.settings)
            by_id = {s.id: s for s in catalog}
            run_steps = [by_id[s.id] for s in steps]    # factories from the fresh table
            rec = S.SessionRecord(mode="interactive" if interactive else "silent")
            rec.order = [s.id for s in catalog]
            rec.selected = [s.id for s in run_steps]
            for s in catalog:
                rec.steps[s.id] = S.StepRecord(
                    s.id, s.name, s.kind, s.phase,
                    S.PENDING if s.id in rec.selected else S.NOT_SELECTED)
            rec.initial_conditions = self.monitor.read().as_dict()
            self.record = rec
            self._stop_req = self._abort_req = False
            self._current = None
            while not self._cmds.empty():
                self._cmds.get_nowait()
            self._set_state(S.S_RUNNING)
            self.log(f"Session {rec.id} started ({rec.mode} mode, "
                     f"{len(run_steps)} procedures selected).")
            self._save()
            self._thread = threading.Thread(target=self._run, args=(run_steps, interactive),
                                            name="alignment-session", daemon=True)
            self._thread.start()
        if wait:
            self.join()
        return rec

    def join(self, timeout=None):
        if self._thread:
            self._thread.join(timeout)

    # ------------------------------------------------------------------
    # Controls
    # ------------------------------------------------------------------
    def pause(self):
        if self.state != S.S_RUNNING:
            raise SessionError("pause is only available while running")
        self.log("Pause requested (takes effect at the next RunEngine checkpoint).")
        self.backend.RE.request_pause(defer=True)

    def resume(self):
        if self.state != S.S_PAUSED:
            raise SessionError("resume is only available while paused")
        self._cmds.put("resume")

    def stop(self):
        if self.state not in (S.S_RUNNING, S.S_PAUSED):
            raise SessionError("stop is only available while running or paused")
        self.log("Stop requested: the current procedure finishes, the rest are not run.",
                 S.WARNING)
        was_paused = self.state == S.S_PAUSED
        self._stop_req = True
        self._set_state(S.STOPPING)
        if self.broker.pending is not None:
            self.broker.cancel()
        if was_paused:
            self._cmds.put("stop")

    def abort(self):
        if self.state not in (S.S_RUNNING, S.S_PAUSED, S.STOPPING):
            raise SessionError("abort is only available during a session")
        self.log("Abort requested.", S.ERROR)
        was_paused = self.state == S.S_PAUSED
        self._abort_req = True
        self._set_state(S.ABORTING)
        self.broker.cancel()
        try:
            if was_paused:
                self._cmds.put("abort")
            else:
                self.backend.RE.abort("GUI abort")
        except Exception as exc:  # RE idle or racing with completion
            self.log(f"Abort request to RunEngine: {exc!r}", S.WARNING)

    def submit_response(self, value):
        return self.broker.submit(value)

    # ------------------------------------------------------------------
    # Worker thread
    # ------------------------------------------------------------------
    def _run(self, steps, interactive):
        rec = self.record
        orig_out = sys.stdout
        error = None
        RE = self.backend.RE
        # RE(...) installs a SIGINT handler, which is only allowed in the main
        # thread. The session runs on a worker thread (the GUI owns the main
        # thread), so the handler is disabled for the session and restored after.
        saved_cms = getattr(RE, "context_managers", None)
        if saved_cms is not None:
            RE.context_managers = []
        try:
            sys.stdout = _Tee(orig_out, lambda line: self.log(line, S.classify_line(line)))
            with self.broker.installed(interactive):
                error = self._drive(self._session_plan(steps))
        except BaseException as exc:  # never let the worker die silently
            error = exc
        finally:
            sys.stdout = orig_out
            if saved_cms is not None:
                RE.context_managers = saved_cms
        self._finish(error)

    def _drive(self, plan):
        RE = self.backend.RE
        call = lambda: RE(plan)  # noqa: E731
        while True:
            try:
                call()
                return None
            except RunEngineInterrupted:
                if self._abort_req:
                    self._safe_re("abort")
                    return None
                if self._stop_req:
                    self._safe_re("stop")
                    return None
                self._mark_active(S.PAUSED)
                self._set_state(S.S_PAUSED)
                self.log("Execution paused.", S.WARNING)
                cmd = self._cmds.get()
                if cmd == "resume":
                    self._mark_active(S.RUNNING)
                    self._set_state(S.S_RUNNING)
                    self.log("Execution resumed.")
                    call = RE.resume
                elif cmd == "abort":
                    self._safe_re("abort")
                    return None
                else:  # stop while paused
                    self._safe_re("stop")
                    return None
            except (RequestAbort, RequestStop):
                return None
            except Exception as exc:
                return exc

    def _safe_re(self, what):
        try:
            if self.backend.RE.state == "idle":
                return
            getattr(self.backend.RE, what)()
        except Exception as exc:
            self.log(f"RunEngine.{what}() raised {exc!r}", S.WARNING)

    def _mark_active(self, status):
        rec = self.record
        for r in rec.steps.values():
            if r.status in S.ACTIVE:
                r.status = status
        self._emit("step")

    # ------------------------------------------------------------------
    # The plan
    # ------------------------------------------------------------------
    def _session_plan(self, steps):
        rec = self.record
        fail_types = tuple(self.backend.failure_types)
        abort_types = tuple(self.backend.abort_types)
        stopped_reason = None
        for info in steps:
            r = rec.steps[info.id]
            if self._stop_req or stopped_reason:
                r.status = S.STOPPED
                r.reason = stopped_reason or "stopped by operator"
                continue
            self._current = self.broker.step_id = info.id
            if self.settings.confirm_each_step and self.broker.interactive:
                ok = self._confirm_step(info)
                if not ok:
                    if info.optional:
                        r.status, r.reason = S.SKIPPED, "declined by operator (optional)"
                        self.log(f"Step {info.id} skipped (declined).", S.INFO, info.id)
                        continue
                    r.status, r.reason = S.STOPPED, "declined by operator"
                    stopped_reason = f"step {info.id} declined by operator"
                    continue
            r.started, r.status = self.clock(), S.RUNNING
            r.wait_total = self._wait_total(info)
            if r.wait_total is not None:
                r.status = S.WAITING
            self.log(f"Step {info.id}: {info.name} started.", S.INFO, info.id)
            self._emit("step")
            try:
                result = yield from info.factory()
            except (RequestAbort, RequestStop) as exc:
                self._end(r, S.ABORTED if isinstance(exc, RequestAbort) or self._abort_req
                          else S.STOPPED, type(exc).__name__)
                self._save()
                raise
            except GeneratorExit:
                self._end(r, S.ABORTED if self._abort_req else S.STOPPED, "plan closed")
                self._save()
                raise
            except SilentModePrompt as exc:
                self._end(r, S.FAILED, str(exc))
                stopped_reason = f"step {info.id} failed"
                self.log(f"Step {info.id} stopped safely: {exc}", S.ERROR, info.id)
                self._save()
                continue
            except PromptCancelled:
                self._end(r, S.ABORTED if self._abort_req else S.STOPPED,
                          "operator prompt cancelled")
                stopped_reason = "prompt cancelled"
                self._save()
                continue
            except abort_types as exc:
                self._end(r, S.STOPPED, f"operator abort: {exc}")
                stopped_reason = f"step {info.id} aborted by operator"
                self.log(f"Step {info.id}: operator abort: {exc}", S.WARNING, info.id)
                self._save()
                continue
            except fail_types as exc:
                self._end(r, S.FAILED, f"alignment failure: {exc}")
                stopped_reason = f"step {info.id} failed"
                self.log(f"Step {info.id} FAILED: {exc}", S.ERROR, info.id)
                self._save()
                continue
            except Exception as exc:
                self._end(r, S.FAILED, f"unexpected {type(exc).__name__}: {exc}")
                self.log(f"Step {info.id} ERROR: {''.join(traceback.format_exception_only(type(exc), exc)).strip()}",
                         S.ERROR, info.id)
                self._save()
                raise
            r.result = result
            r.quality = _quality(result)
            self._end(r, S.COMPLETED, "")
            self.log(f"Step {info.id}: {info.name} completed"
                     + (f" (quality: {r.quality})" if r.quality else "") + ".", S.INFO, info.id)
            if self.on_result:
                try:
                    self.on_result(info.id, result)
                except Exception:
                    pass
            self._save()
        self._current = self.broker.step_id = None

    def _end(self, r, status, reason):
        r.status, r.reason, r.ended = status, reason, self.clock()
        if r.started is None:
            r.started = r.ended
        self._emit("step")

    def _wait_total(self, info) -> Optional[float]:
        name = WAIT_STEPS.get(info.id)
        if name is None:
            return None
        try:
            return self.backend.expected_wait(info.id, self.settings, self.monitor.read())
        except Exception:
            return getattr(self.settings, name, None)

    def _confirm_step(self, info) -> bool:
        r = self.record.steps[info.id]
        r.status = S.WAITING_INPUT
        self._emit("step")
        try:
            ans = self.broker.ask(f"Step {info.id}: {info.name}. Proceed? (yes/no)")
        except PromptCancelled:
            ans = "no"
        r.status = S.PENDING
        return ans == "yes"

    # ------------------------------------------------------------------
    # Prompts
    # ------------------------------------------------------------------
    def _on_prompt_request(self, req: PromptRequest):
        rec = self.record
        pr = S.PromptRecord(req.created, None, req.step_id, req.text, req.kind, None)
        rec.prompts.append(pr)
        self._open_prompt = pr
        r = rec.steps.get(req.step_id) if req.step_id else None
        self._prompt_prev = None
        if r is not None and r.status in (S.RUNNING, S.WAITING):
            self._prompt_prev = r.status
            r.status = S.WAITING_INPUT
        self.log(f"Waiting for operator response: {req.text.strip()}", S.INFO, req.step_id,
                 S.OPERATOR_INPUT)
        self._emit("prompt")

    def _on_prompt_answer(self, req: PromptRequest):
        pr = self._open_prompt
        if pr is not None:
            pr.ts_answered, pr.answer = req.answered, req.answer
        r = self.record.steps.get(req.step_id) if req.step_id else None
        if r is not None and r.status == S.WAITING_INPUT:
            r.status = getattr(self, "_prompt_prev", None) or S.RUNNING
        self.log(f"Operator response: {req.answer}", S.INFO, req.step_id, S.OPERATOR_INPUT)
        self.log("Response acknowledged by the active procedure.", S.INFO, req.step_id,
                 S.OPERATOR_INPUT)
        self._emit("prompt")

    # ------------------------------------------------------------------
    # Finish
    # ------------------------------------------------------------------
    def _finish(self, error):
        rec = self.record
        for r in rec.steps.values():
            if r.status in S.ACTIVE:
                r.status = S.ABORTED if self._abort_req else S.STOPPED
                r.ended = r.ended or self.clock()
            elif r.status == S.PENDING:
                r.status = S.ABORTED if self._abort_req else S.STOPPED
                r.reason = r.reason or ("aborted by operator" if self._abort_req
                                        else "not run")
        sel = rec.selected_records()
        if error is not None:
            outcome = "error"
            self.log(f"Session ended with error: {error!r}", S.ERROR)
        elif self._abort_req:
            outcome = "aborted"
        elif any(r.status == S.FAILED for r in sel):
            outcome = "failed"
        elif self._stop_req or any(r.status in (S.STOPPED, S.ABORTED) for r in sel):
            outcome = "stopped"
        else:
            outcome = "completed"
        rec.outcome = outcome
        rec.finished = self.clock()
        rec.final_conditions = self.monitor.read().as_dict()
        self.log(f"Session finished: {outcome.upper()}.",
                 S.INFO if outcome == "completed" else S.WARNING)
        self._current = None
        self._save()
        self._set_state(S.FINISHED)

    def _save(self):
        if self.collector is not None and self.record is not None:
            try:
                self.record.scans = self.collector.references()
                self.record.images = self.collector.image_references()
            except Exception:  # noqa: BLE001
                pass
        if self.store is not None and self.record is not None:
            try:
                self.store.save(self.record)
            except Exception as exc:
                self.record.log.append(S.LogEntry(self.clock(), S.ERROR,
                                                  f"could not save session: {exc!r}"))

    def reset(self):
        """Return to idle after a finished session (keeps the record for viewing)."""
        if self.state == S.FINISHED:
            self._set_state(S.IDLE)

    def countdown(self, step_id: str, now: Optional[float] = None) -> Optional[float]:
        """Seconds left of a wait step, or None."""
        r = self.record.steps.get(step_id) if self.record else None
        if r is None or r.wait_total is None or r.started is None or r.status != S.WAITING:
            return None
        return max(0.0, r.wait_total - ((now or self.clock()) - r.started))


def _quality(result) -> Optional[str]:
    """Quality as reported by the plan; the GUI never evaluates it itself."""
    if isinstance(result, dict):
        q = result.get("quality")
        if q is None and isinstance(result.get("status"), str) and result["status"] != "completed":
            q = result["status"]
        return None if q is None else str(q)
    return None
