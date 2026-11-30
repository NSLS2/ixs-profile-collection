"""Plot the storage ring (SR) current history from the accelerator archiver."""

import json
import math
import urllib.parse
import urllib.request
from datetime import datetime, timedelta, timezone

SR_CURRENT_PV = "SR:OPS-BI{DCCT:1}I:Real-I"
ARCHIVER_URL = "https://arcapp-acc.nsls2.bnl.gov/retrieval"
MAX_WINDOW_DAYS = 30
TARGET_POINTS = 500
MAX_POINTS = 2000
TIMEOUT_S = 30


def _to_utc(value):
    """Convert a str or datetime to an aware UTC datetime.

    A value without timezone information is read as workstation local time.
    """
    if isinstance(value, str):
        text = value.strip()
        if text.endswith("Z"):
            text = text[:-1] + "+00:00"
        value = datetime.fromisoformat(text)
    if not isinstance(value, datetime):
        raise TypeError("start/end must be a datetime or an ISO date/time string")
    if value.tzinfo is None:
        value = value.astimezone()  # naive -> system local time
    return value.astimezone(timezone.utc)


def _fetch(start_utc, end_utc, bin_seconds, archiver_url):
    """Fetch binned means from the archiver; return (times_utc, values)."""
    fmt = "%Y-%m-%dT%H:%M:%S.000Z"
    pv = "mean_%d(%s)" % (bin_seconds, SR_CURRENT_PV)
    query = urllib.parse.urlencode(
        {"pv": pv, "from": start_utc.strftime(fmt), "to": end_utc.strftime(fmt)}
    )
    url = "%s/data/getData.json?%s" % (archiver_url.rstrip("/"), query)
    try:
        with urllib.request.urlopen(url, timeout=TIMEOUT_S) as resp:
            payload = json.load(resp)
    except OSError as exc:
        raise RuntimeError("Cannot read the archiver at %s: %s" % (archiver_url, exc))
    if not payload or not payload[0].get("data"):
        raise RuntimeError("The archiver returned no data for the requested window")
    data = payload[0]["data"]
    times = [datetime.fromtimestamp(d["secs"], timezone.utc) for d in data]
    values = [d["val"] for d in data]
    return times, values


def plot_sr_current(hours=48, start=None, end=None, bin_seconds=None,
                    archiver_url=None, ax=None):
    """Plot the storage ring current (mA) history from the accelerator archiver.

    Reads ``SR:OPS-BI{DCCT:1}I:Real-I`` with a single read-only request,
    averaged into time bins (about 500 points by default), and draws it with
    matplotlib. The plot is shown automatically (non-blocking) when the
    function creates the figure; it returns None.

    Parameters
    ----------
    hours : float, default 48
        Window length counted back from ``end`` (now if ``end`` is not given).
        Ignored when ``start`` is given.
    start, end : str or datetime, optional
        Window limits. Values without a timezone are LOCAL workstation time
        (America/New_York). Values with a timezone (``...Z``, ``+00:00``) are
        respected. Formats: ``"2026-11-29 08:00"``, ``"2026-11-29T08:00:00"``,
        ``"2026-11-29T13:00:00Z"`` or a ``datetime``.
    bin_seconds : int, optional
        Averaging bin in seconds. Default: window seconds / 500, rounded up.
        A value that would give more than 2000 points is refused.
    archiver_url : str, optional
        Retrieval URL. Default: https://arcapp-acc.nsls2.bnl.gov/retrieval
    ax : matplotlib.axes.Axes, optional
        Axes to draw on. If given, nothing is shown automatically, so you can
        compose a larger figure. A new figure is made and shown if not given.

    Raises
    ------
    ValueError
        If the window is empty, longer than 30 days, or the bin is too small.
    RuntimeError
        If the archiver cannot be read or returns no data.

    Examples
    --------
    Last 48 hours (the default)::

        plot_sr_current()

    Last 6 hours in 30-second bins::

        plot_sr_current(hours=6, bin_seconds=30)

    A fixed window in local time (America/New_York)::

        plot_sr_current(start="2026-11-29 08:00", end="2026-11-29 20:00")

    From a start time until now::

        plot_sr_current(start="2026-11-28 00:00", end=None)

    A window given in UTC::

        plot_sr_current(start="2026-11-29T13:00:00Z",
                        end="2026-11-29T17:00:00Z")

    Draw next to other data (not shown automatically; call plt.show())::

        fig, (ax1, ax2) = plt.subplots(2, 1, sharex=True)
        plot_sr_current(hours=12, ax=ax1)
        # ... draw something else on ax2 ...
        plt.show()

    The plot appears automatically; the function returns None.

    Note: in the hour when daylight saving ends a local time is ambiguous
    (it occurs twice); use a UTC time with ``Z`` for that hour.
    """
    import matplotlib.dates as mdates
    import matplotlib.pyplot as plt

    end_utc = _to_utc(end) if end is not None else datetime.now(timezone.utc)
    if start is not None:
        start_utc = _to_utc(start)
    else:
        start_utc = end_utc - timedelta(hours=hours)

    span = (end_utc - start_utc).total_seconds()
    if span <= 0:
        raise ValueError("end must be later than start")
    if span > MAX_WINDOW_DAYS * 86400:
        raise ValueError("Window is longer than %d days" % MAX_WINDOW_DAYS)

    if bin_seconds is None:
        bin_seconds = max(1, math.ceil(span / TARGET_POINTS))
    bin_seconds = int(bin_seconds)
    if bin_seconds < 1:
        raise ValueError("bin_seconds must be at least 1")
    if span / bin_seconds > MAX_POINTS:
        raise ValueError(
            "bin_seconds=%d would return about %d points (limit %d); use a "
            "larger bin or a shorter window"
            % (bin_seconds, span / bin_seconds, MAX_POINTS)
        )

    times_utc, values = _fetch(start_utc, end_utc, bin_seconds,
                               archiver_url or ARCHIVER_URL)
    times = [t.astimezone() for t in times_utc]  # local, timezone-aware

    own_figure = ax is None
    if own_figure:
        _, ax = plt.subplots(figsize=(8, 5))
    ax.plot(times, values, lw=1)
    zone = times[0].tzname() if times else "local"
    ax.set_xlabel("Time (local, %s)" % zone)
    ax.set_ylabel("Ring current (mA)")
    ax.set_title("%s (%d s means)" % (SR_CURRENT_PV, bin_seconds))
    ax.xaxis.set_major_formatter(
        mdates.DateFormatter("%m-%d %H:%M", tz=times[0].tzinfo)
    )
    ax.grid(alpha=0.3)
    ax.figure.autofmt_xdate()
    if own_figure:
        plt.show(block=False)
        plt.pause(0.1)
