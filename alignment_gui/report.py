"""Alignment report: HTML and PDF export built from a SessionRecord (no hardware).

HTML is self-contained (XBPM1 PNGs embedded). PDF is produced with Qt's QPrinter
from the same HTML.
"""

from __future__ import annotations

import base64
import html
import os
import time

from . import session as S
from .steps import PHASE_TITLES

_COLOURS = {S.COMPLETED: "#d4edda", S.FAILED: "#f8d7da", S.STOPPED: "#fff3cd",
            S.ABORTED: "#f8d7da", S.SKIPPED: "#e2e3e5", S.PENDING: "#f1f1f1",
            S.NOT_SELECTED: "#ffffff"}


def _t(ts):
    return "" if ts is None else time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(ts))


def _d(sec):
    if sec is None:
        return ""
    sec = float(sec)
    return f"{int(sec // 60)} min {sec % 60:04.1f} s" if sec >= 60 else f"{sec:.1f} s"


def _cond(c):
    if not c:
        return "n/a"
    cur = c.get("ring_current_mA")
    return (f"ring {'n/a' if cur is None else f'{cur:.1f} mA'}, CRL {c.get('crl')}, "
            f"HRM {c.get('hrm')}")


def _png_uri(path):
    try:
        with open(path, "rb") as fh:
            return "data:image/png;base64," + base64.b64encode(fh.read()).decode()
    except OSError:
        return None


def _summary(result):
    """One-line scan statistics from a step result (as returned by the plan)."""
    if not isinstance(result, dict):
        return ""
    keys = ("peak", "cen", "com", "fwhm", "max", "contrast", "final_positions", "axes")
    return "; ".join(f"{k}={result[k]}" for k in keys if k in result)


def build_html(rec: S.SessionRecord, scans=None, report_dir="", images=None, pdf=False) -> str:
    esc = lambda v: html.escape("" if v is None else str(v))  # noqa: E731
    p = S.compute_progress(rec)
    h = ["<!DOCTYPE html><html><head><meta charset='utf-8'><title>Alignment report "
         f"{esc(rec.id)}</title><style>body{{font-family:sans-serif}}"
         "table{border-collapse:collapse}td,th{border:1px solid #888;padding:3px 6px}"
         "</style></head><body>",
         f"<h1>IXS Beamline Alignment Report</h1><h2>Outcome: {esc(rec.outcome.upper())}</h2>",
         "<table>",
         f"<tr><th>Session</th><td>{esc(rec.id)}</td></tr>",
         f"<tr><th>Started</th><td>{_t(rec.started)}</td></tr>",
         f"<tr><th>Finished</th><td>{_t(rec.finished)}</td></tr>",
         f"<tr><th>Duration</th><td>{_d((rec.finished or time.time()) - rec.started)}</td></tr>",
         f"<tr><th>Mode</th><td>{esc(rec.mode)}</td></tr>",
         f"<tr><th>Initial conditions</th><td>{esc(_cond(rec.initial_conditions))}</td></tr>",
         f"<tr><th>Final conditions</th><td>{esc(_cond(rec.final_conditions))}</td></tr>",
         f"<tr><th>Selected procedures</th><td>{esc(', '.join(rec.selected))} "
         f"({p.completed}/{p.total} completed)</td></tr></table>"]

    h.append("<h2>Procedures</h2><table><tr><th>ID</th><th>Procedure</th><th>Status</th>"
             "<th>Quality (as reported)</th><th>Duration</th><th>Result</th><th>Reason</th></tr>")
    for ph in (1, 2):
        rows = [rec.steps[i] for i in rec.order if i in rec.selected and rec.steps[i].phase == ph]
        if not rows:
            continue
        h.append(f"<tr><th colspan='7' style='text-align:left'>{esc(PHASE_TITLES[ph])}</th></tr>")
        for r in rows:
            h.append(f"<tr style='background:{_COLOURS.get(r.status, '#fff')}'><td>{esc(r.id)}</td>"
                     f"<td>{esc(r.name)}</td><td>{esc(S.STATUS_LABELS.get(r.status, r.status))}</td>"
                     f"<td>{esc(r.quality)}</td><td>{_d(r.elapsed if r.started else None)}</td>"
                     f"<td>{esc(_summary(r.result))}</td><td>{esc(r.reason)}</td></tr>")
    h.append("</table>")

    h.append("<h2>Scan statistics and data references</h2>")
    if scans:
        from .scans import scan_statistics
        refs = []
        for sc in scans:
            x, y = sc.curve()
            refs.append({"plan": sc.title, "step_id": sc.step_id, "uid": sc.uid,
                         "stats": scan_statistics(x, y)})
        note = ("Statistics are computed from the measured points for information; "
                "alignment criteria are those of the alignment plans.")
    else:       # archived session: values saved with the session record
        refs = [{"plan": f"{r.get('plan', 'scan')} (#{r.get('scan_id')})",
                 "step_id": r.get("step_id"), "uid": r.get("uid"), "stats": r.get("stats") or {}}
                for r in rec.scans]
        note = "Statistics are the values saved with the session."
    if refs:
        h.append("<table><tr><th>Scan</th><th>Step</th><th>Run uid</th><th>Points</th>"
                 "<th>Peak</th><th>COM</th><th>FWHM</th><th>Max</th></tr>")
        for r in refs:
            st = r["stats"]
            f = lambda k: esc(f"{st[k]:.4g}") if k in st else ""  # noqa: E731
            h.append(f"<tr><td>{esc(r['plan'])}</td><td>{esc(r['step_id'])}</td><td>{esc(r['uid'])}</td>"
                     f"<td>{f('points')}</td><td>{f('peak')}</td><td>{f('com')}</td>"
                     f"<td>{f('fwhm')}</td><td>{f('max')}</td></tr>")
        h.append(f"</table><p><i>{esc(note)}</i></p>")
    else:
        h.append("<p>No scan data recorded in this session.</p>")

    h.append("<h2>Historical comparison</h2>")
    comps = [(r.id, r.result.get("comparison")) for r in rec.selected_records()
             if isinstance(r.result, dict) and r.result.get("comparison")]
    if comps:
        h.append("<ul>" + "".join(f"<li>Step {esc(i)}: {esc(c)}</li>" for i, c in comps) + "</ul>")
    else:
        h.append("<p>No historical comparison was returned by the executed procedures.</p>")

    from .scans import ImageData
    imgs = list(images or []) or [ImageData(d['step_id'], d['path'], d.get('note', ''))
                                  for d in rec.images]
    if imgs:
        h.append("<h2>XBPM1 images</h2>")
        for im in imgs:
            uri = None if pdf else _png_uri(im.path)
            h.append(f"<h3>Step {esc(im.step_id)}</h3><p>{esc(im.path)}</p>"
                     + (f"<img style='max-width:100%' src='{uri}'>" if uri else ""))

    h.append("<h2>Operator questions and responses</h2>")
    if rec.prompts:
        h.append("<table><tr><th>Time</th><th>Step</th><th>Question</th><th>Response</th></tr>")
        for q in rec.prompts:
            h.append(f"<tr><td>{_t(q.ts_asked)}</td><td>{esc(q.step_id)}</td>"
                     f"<td>{esc(q.question)}</td><td>{esc(q.answer if q.answer is not None else '(none)')}"
                     f"</td></tr>")
        h.append("</table>")
    else:
        h.append("<p>None.</p>")

    issues = [e for e in rec.log if e.severity in (S.WARNING, S.ERROR)]
    h.append("<h2>Warnings, errors and interruptions</h2>")
    h.append("<table>" + "".join(
        f"<tr><td>{_t(e.ts)}</td><td>{esc(e.severity)}</td><td>{esc(e.step_id)}</td>"
        f"<td>{esc(e.message)}</td></tr>" for e in issues) + "</table>" if issues else "<p>None.</p>")

    h.append("<h2>Execution log</h2><table>" + "".join(
        f"<tr><td>{_t(e.ts)}</td><td>{esc(e.severity)}</td><td>{esc(e.step_id)}</td>"
        f"<td>{esc(e.message)}</td></tr>" for e in rec.log) + "</table></body></html>")
    return "\n".join(h)


def export_html(rec, path, **kw) -> str:
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(build_html(rec, **kw))
    return path


_APP = None


def export_pdf(rec, path, **kw) -> str:
    """PDF through Qt (needs PySide6; works headless with QT_QPA_PLATFORM=offscreen)."""
    from PySide6.QtCore import QMarginsF
    from PySide6.QtGui import QPageLayout, QPageSize, QPdfWriter, QTextDocument
    from PySide6.QtWidgets import QApplication
    global _APP
    _APP = QApplication.instance() or QApplication([])
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    kw["pdf"] = False
    doc = QTextDocument()
    doc.setHtml(build_html(rec, **kw))
    writer = QPdfWriter(path)
    writer.setPageLayout(QPageLayout(QPageSize(QPageSize.A4), QPageLayout.Portrait,
                                     QMarginsF(15, 15, 15, 15)))
    doc.print_(writer)
    del writer, doc          # release Qt objects before interpreter shutdown
    return path
