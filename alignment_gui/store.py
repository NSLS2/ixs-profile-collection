"""SQLite storage of session summaries (thread-safe)."""

from __future__ import annotations

import json
import os
import sqlite3
import threading
from typing import Optional

from .session import LogEntry, PromptRecord, SessionRecord, StepRecord

SCHEMA = """
CREATE TABLE IF NOT EXISTS sessions (
  id TEXT PRIMARY KEY, mode TEXT, started REAL, finished REAL, outcome TEXT,
  initial_conditions TEXT, final_conditions TEXT, selected TEXT, order_ids TEXT,
  scans TEXT, framework_reports TEXT);
CREATE TABLE IF NOT EXISTS steps (
  session_id TEXT, step_id TEXT, name TEXT, kind TEXT, phase INTEGER, status TEXT,
  started REAL, ended REAL, reason TEXT, quality TEXT, result TEXT, wait_total REAL,
  PRIMARY KEY (session_id, step_id));
CREATE TABLE IF NOT EXISTS log (
  id INTEGER PRIMARY KEY AUTOINCREMENT, session_id TEXT, ts REAL, severity TEXT,
  step_id TEXT, message TEXT, category TEXT DEFAULT '');
CREATE TABLE IF NOT EXISTS prompts (
  id INTEGER PRIMARY KEY AUTOINCREMENT, session_id TEXT, ts_asked REAL,
  ts_answered REAL, step_id TEXT, question TEXT, kind TEXT, answer TEXT);
"""


def _js(v):
    return json.dumps(v, default=repr)


class SessionStore:
    def __init__(self, path: str):
        if path != ":memory:":
            os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
        self.path = path
        self._lock = threading.RLock()
        self._db = sqlite3.connect(path, check_same_thread=False)
        self._db.executescript(SCHEMA)
        for sql in ("ALTER TABLE log ADD COLUMN category TEXT DEFAULT ''",
                    "ALTER TABLE sessions ADD COLUMN images TEXT DEFAULT '[]'"):
            try:  # databases created by older versions
                self._db.execute(sql)
            except sqlite3.OperationalError:
                pass
        self._db.commit()

    def close(self):
        with self._lock:
            self._db.close()

    def save(self, rec: SessionRecord):
        """Upsert the session and its steps; log and prompts are replaced wholesale."""
        with self._lock, self._db:
            self._db.execute(
                "INSERT OR REPLACE INTO sessions (id, mode, started, finished, outcome, initial_conditions, "
                "final_conditions, selected, order_ids, scans, framework_reports, images) "
                "VALUES (?,?,?,?,?,?,?,?,?,?,?,?)",
                (rec.id, rec.mode, rec.started, rec.finished, rec.outcome,
                 _js(rec.initial_conditions), _js(rec.final_conditions), _js(rec.selected),
                 _js(rec.order), _js(rec.scans), _js(rec.framework_reports), _js(rec.images)))
            self._db.executemany(
                "INSERT OR REPLACE INTO steps VALUES (?,?,?,?,?,?,?,?,?,?,?,?)",
                [(rec.id, s.id, s.name, s.kind, s.phase, s.status, s.started, s.ended,
                  s.reason, s.quality, _js(s.result), s.wait_total)
                 for s in rec.steps.values()])
            self._db.execute("DELETE FROM log WHERE session_id=?", (rec.id,))
            self._db.executemany(
                "INSERT INTO log (session_id, ts, severity, step_id, message, category) VALUES (?,?,?,?,?,?)",
                [(rec.id, e.ts, e.severity, e.step_id, e.message, e.category) for e in list(rec.log)])
            self._db.execute("DELETE FROM prompts WHERE session_id=?", (rec.id,))
            self._db.executemany(
                "INSERT INTO prompts (session_id, ts_asked, ts_answered, step_id, question, kind, answer)"
                " VALUES (?,?,?,?,?,?,?)",
                [(rec.id, p.ts_asked, p.ts_answered, p.step_id, p.question, p.kind, p.answer)
                 for p in list(rec.prompts)])

    def list_sessions(self, limit: int = 10):
        with self._lock:
            return self._db.execute(
                "SELECT id, mode, started, finished, outcome FROM sessions "
                "ORDER BY started DESC LIMIT ?", (limit,)).fetchall()

    def load(self, session_id: str) -> Optional[SessionRecord]:
        with self._lock:
            row = self._db.execute(
                "SELECT id, mode, started, finished, outcome, initial_conditions, final_conditions, "
                "selected, order_ids, scans, framework_reports, images FROM sessions WHERE id=?",
                (session_id,)).fetchone()
            if row is None:
                return None
            rec = SessionRecord(id=row[0], mode=row[1], started=row[2], finished=row[3],
                                outcome=row[4], initial_conditions=json.loads(row[5]),
                                final_conditions=json.loads(row[6]), selected=json.loads(row[7]),
                                order=json.loads(row[8]), scans=json.loads(row[9]),
                                framework_reports=json.loads(row[10]),
                                images=json.loads(row[11] or "[]"))
            for r in self._db.execute(
                    "SELECT step_id,name,kind,phase,status,started,ended,reason,quality,result,"
                    "wait_total FROM steps WHERE session_id=?", (session_id,)):
                rec.steps[r[0]] = StepRecord(r[0], r[1], r[2], r[3], r[4], r[5], r[6], r[7] or "",
                                             r[8], json.loads(r[9]) if r[9] else None, r[10])
            rec.log = [LogEntry(r[0], r[1], r[3], r[2], r[4] or "") for r in self._db.execute(
                "SELECT ts,severity,step_id,message,category FROM log WHERE session_id=? ORDER BY id",
                (session_id,))]
            rec.prompts = [PromptRecord(r[0], r[1], r[2], r[3], r[4], r[5]) for r in self._db.execute(
                "SELECT ts_asked,ts_answered,step_id,question,kind,answer FROM prompts "
                "WHERE session_id=? ORDER BY id", (session_id,))]
            return rec
