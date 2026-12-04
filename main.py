#!/usr/bin/env python3
"""Vibration Trend Classification and Onset Estimation.

Reads one JSON line per case from MAKEFUN_INPUT_DIR (default /input),
writes one JSON line per case to MAKEFUN_OUTPUT_DIR (default /output).

Input:  {"timestamps": [...days...], "values": [...positive amplitudes...]}
Output: {"label": <one of five labels>, "onset_time": <number or null>}

Method (standard library only, deterministic, no network):
  1. Detect low "floor" readings logged during inactive periods by the
     largest gap in log10(value).  Floor readings are excluded from the
     active count / span used by rules A and B, but their timestamps are
     never used as active timestamps.
  2. Remove isolated sensor glitches: a single reading far from both
     neighbours in log space, while the neighbours agree with each other.
     Glitch timestamps still count for the active span (rules A/B/C use
     the full active timestamps, before glitch removal).
  3. Rules A/B: <15 active readings, or active span <14 days, wins over
     any shape -> insufficient_data.
  4. Look for a spike (elevation then recovery to near the earlier
     baseline), then for a step / sustained rise (a lasting level shift
     in the late part of the series).  A confirmed change needs >=6
     readings before onset spanning >=10 days and >=7 at/after onset
     spanning >=14 days.
  5. Rule C: a clear upward departure confined to the last 2-5 active
     readings, with last_active - midpoint(last pre-departure, first
     tail) < 7 days, and not a restart transient, not a return to an
     earlier high regime, and not a lone glitch -> insufficient_data.
  6. Otherwise no_change.

Onset is the first persistent crossing of a low threshold above the
early baseline, which locates the start of a departure (not the middle
of a ramp / rise) to within the checker's tolerance.
"""

import json
import math
import os
import sys
from pathlib import Path

LABELS = (
    "sustained_rise",
    "step_stable",
    "spike_recovery",
    "no_change",
    "insufficient_data",
)
CHANGES = ("sustained_rise", "step_stable", "spike_recovery")


# ---------------------------------------------------------------- helpers

def _median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    m = n // 2
    if n % 2:
        return s[m]
    return 0.5 * (s[m - 1] + s[m])


def _mean(xs):
    return sum(xs) / len(xs) if xs else 0.0


def _log_std(xs):
    if len(xs) < 2:
        return 0.0
    m = _mean(xs)
    return math.sqrt(sum((x - m) ** 2 for x in xs) / (len(xs) - 1))


def _rolling_median(y, half=2):
    n = len(y)
    out = [0.0] * n
    for i in range(n):
        lo = i - half
        if lo < 0:
            lo = 0
        hi = i + half + 1
        if hi > n:
            hi = n
        out[i] = _median(y[lo:hi])
    return out


def _slope(xs, ys):
    """Least-squares slope of ys on xs (both lists, same length)."""
    n = len(xs)
    if n < 2:
        return 0.0
    mx = _mean(xs)
    my = _mean(ys)
    num = 0.0
    den = 0.0
    for x, y in zip(xs, ys):
        dx = x - mx
        num += dx * (y - my)
        den += dx * dx
    return num / den if den > 0 else 0.0


# ---------------------------------------------------------------- floor

def _floor_active(values):
    """Return a boolean list: True for active readings.

    The largest gap in sorted log10(value) separates a tight, much
    lower floor cluster from the active cluster, when such a gap exists.
    A gradual trend has no large sorted gap, so it is never split.
    """
    n = len(values)
    logs = [math.log10(v) if v > 0 else -12.0 for v in values]
    order = sorted(range(n), key=lambda i: logs[i])
    slogs = [logs[i] for i in order]
    active = [True] * n
    # At most two splits: a second, very large gap can separate a
    # second low level (e.g. intermediate readings below the baseline).
    for _ in range(2):
        idx = [i for i, a in enumerate(active) if a]
        if len(idx) < 12:
            break
        sub = sorted(idx, key=lambda i: logs[i])
        best_gap = -1.0
        best_j = -1
        for j in range(len(sub) - 1):
            g = logs[sub[j + 1]] - logs[sub[j]]
            if g > best_gap:
                best_gap = g
                best_j = j
        need = 0.18 if _ == 0 else 0.50
        if best_gap < need or best_j < 0:
            break
        low_idx = sub[: best_j + 1]
        high_idx = sub[best_j + 1 :]
        if len(high_idx) < 10:
            break
        low_max = max(values[i] for i in low_idx)
        high_med = _median([values[i] for i in high_idx])
        if high_med <= 0 or low_max >= 0.5 * high_med:
            break
        low_logs = [logs[i] for i in low_idx]
        if len(low_idx) >= 4 and _log_std(low_logs) > 0.30:
            break
        if len(low_idx) == 1 and best_gap < 0.50:
            break
        thr = math.sqrt(low_max * min(values[i] for i in high_idx))
        for i in low_idx:
            if values[i] <= thr:
                active[i] = False
    return active


# ---------------------------------------------------------------- glitches

def _remove_glitches(t, y):
    """Return indices to keep.  A glitch is isolated: far from both
    neighbours, while the neighbours agree with each other."""
    n = len(y)
    keep = [True] * n
    if n < 5:
        return keep
    for i in range(n):
        if i == 0 or i == n - 1:
            # Endpoints: compare with the next two / previous two.
            if i == 0:
                nb = y[1:3]
                if len(nb) < 2:
                    continue
                if abs(nb[0] - nb[1]) < 0.20 and abs(y[i] - _median(nb)) > 0.40:
                    keep[i] = False
            else:
                nb = y[n - 3 : n - 1]
                if len(nb) < 2:
                    continue
                if abs(nb[0] - nb[1]) < 0.20 and abs(y[i] - _median(nb)) > 0.40:
                    keep[i] = False
            continue
        lo_n, hi_n = y[i - 1], y[i + 1]
        if abs(lo_n - hi_n) < 0.20 and abs(y[i] - 0.5 * (lo_n + hi_n)) > 0.35:
            keep[i] = False
    return keep


# ---------------------------------------------------------------- onset

def _first_crossing(t, s, thresh, start_i, min_pre=6):
    """Earliest index >= start_i where the smoothed series crosses
    thresh and stays above it for the next ~10 days.  Persistence is
    judged in time, not in index count: a crossing just before a long
    gap must not borrow the readings after the gap, and a restart
    transient (a few readings that then decay) fails it."""
    n = len(s)
    for i in range(max(start_i, 0), n):
        if s[i] <= thresh:
            continue
        # Points within the next 10 days (at least 5 readings).
        j = i
        while j + 1 < n and t[j + 1] - t[i] <= 10.0:
            j += 1
        if j - i + 1 < 5:
            j = min(n - 1, i + 4)
        nxt = s[i : j + 1]
        if len(nxt) < 5:
            continue
        if sum(1 for v in nxt if v > thresh) < 0.6 * len(nxt):
            continue
        if _median(nxt) <= thresh:
            continue
        if _median(nxt[-3:]) <= thresh:
            continue
        return i
    return None


def _rise_onset(t, y):
    """Onset of a sustained rise: the earliest time where the
    forward slope of the (11-point median) smoothed series, over
    ~10 days, exceeds 0.012 dex/day while the preceding slope is
    below 0.008, and the level 20 days later is at least 0.25 dex
    higher.  A level block / cycle gives a forward slope too, but
    its level 20 days on is not that much higher, so it is skipped."""
    sm = _rolling_median(y, half=5)
    n = len(t)
    for i in range(5, n - 10):
        # Forward point ~7-12 days ahead (time, not index: a gap
        # must not let a later tail stand in for a rise starting here).
        j = i + 1
        while j < n and t[j] - t[i] < 7.0:
            j += 1
        if j >= n or t[j] - t[i] > 12.0:
            continue
        sf = (sm[j] - sm[i]) / (t[j] - t[i])
        k = max(0, i - 10)
        sb = (sm[i] - sm[k]) / (t[i] - t[k]) if t[i] > t[k] else 0.0
        if not (sf > 0.012 and sb < 0.008 and sm[j] - sm[i] > 0.12):
            continue
        j20 = i + 1
        while j20 < n and t[j20] - t[i] < 20.0:
            j20 += 1
        if j20 >= n or t[j20] - t[i] > 25.0:
            continue
        if sm[j20] - sm[i] < 0.25:
            continue
        if i < 6 or t[i] - t[0] < 10.0:
            continue
        if t[-1] - t[i] < 14.0:
            continue
        return t[i]
    return None


def _crossing_before_peak(s, thresh, peak_i, start_i=6):
    """Walk back from the peak to the first smoothed point above
    thresh; the segment from there to the peak stays above it."""
    i = peak_i
    while i > start_i and s[i - 1] > thresh:
        i -= 1
    if s[i] > thresh:
        return i
    return None


def _local_pre(cy, k_max):
    """Baseline from a window ending well before the best step split:
    20 readings ending 15 readings before the split.  Using the very
    first readings underestimates the local pre-change level when the
    series drifts or cycles before the change; using readings just
    before the split overestimates it, because for a rise the split
    sits well after the onset."""
    if k_max is None or k_max < 6:
        return _median(cy[:6])
    if k_max >= 35:
        return _median(cy[k_max - 35 : k_max - 15])
    if k_max >= 25:
        return _median(cy[: k_max - 15])
    return _median(cy[:k_max])


def _onset_from_crossing(t, y, s, thresh, cross_i):
    """Refine the crossing index to a time: step back to the first raw
    reading in the window that already exceeds the threshold."""
    if cross_i is None:
        return None
    j = cross_i
    while j > 0 and y[j - 1] > thresh and cross_i - j < 3:
        j -= 1
    return t[j]


# ---------------------------------------------------------------- classify

def classify(ts, vs):
    n = len(ts)
    if n < 4:
        return "insufficient_data", None
    active = _floor_active(vs)
    at = [ts[i] for i in range(n) if active[i]]
    av = [vs[i] for i in range(n) if active[i]]
    if not at:
        return "insufficient_data", None
    # Rules A / B take precedence over any shape.
    if len(at) < 15:
        return "insufficient_data", None
    if at[-1] - at[0] < 14.0:
        return "insufficient_data", None

    ay = [math.log10(v) if v > 0 else -12.0 for v in av]
    keep = _remove_glitches(at, ay)
    ct = [at[i] for i in range(len(at)) if keep[i]]
    cy = [ay[i] for i in range(len(at)) if keep[i]]
    if len(ct) < 15:
        # Glitch removal must not manufacture insufficiency: if it
        # removed too much, fall back to the active series.
        ct, cy = list(at), list(ay)
    if ct[-1] - ct[0] < 14.0:
        return "insufficient_data", None
    m = len(ct)
    sm = _rolling_median(cy, half=2)
    sm3 = _rolling_median(cy, half=1)

    early_n = min(15, max(6, m // 3))
    late_n = min(15, max(6, m // 3))
    early_base = _median(cy[:early_n])
    late_base = _median(cy[-late_n:])
    # A pre-baseline from the first points is the reference for every
    # departure; the late baseline tells whether it lasted.

    # Best step split (largest mean shift, prefix sums, O(n)).
    # It anchors the local pre-change baseline used for onset, and
    # it is the screen for a lasting level shift.
    pref = [0.0] * (m + 1)
    for i, v in enumerate(cy):
        pref[i + 1] = pref[i] + v
    best_diff = 0.0
    best_k = -1
    for k in range(6, m - 6):
        if ct[k - 1] - ct[0] < 10.0:
            continue
        if ct[-1] - ct[k] < 14.0:
            continue
        mean_pre = pref[k] / k
        mean_post = (pref[m] - pref[k]) / (m - k)
        diff = mean_post - mean_pre
        if diff > best_diff:
            best_diff = diff
            best_k = k
    local_pre = _local_pre(cy, best_k)

    # ---- spike: elevation then recovery -------------------------------
    # Use the 3-point median for the peak: a genuine spike can last
    # only a few days, and a 5-point median dilutes it to baseline.
    peak_i = max(range(m), key=lambda i: sm3[i])
    peak_v = sm3[peak_i]
    if peak_v - early_base > 0.18 and late_base - early_base < 0.15:
        # Peak must be a genuine multi-reading, multi-day segment,
        # and the recovery must last: >=7 points after onset spanning
        # >=14 days, with the late level well below the peak, and
        # recovered at least halfway back toward the earlier baseline
        # (late may sit a little above it: "fully or mostly").
        if peak_v - late_base > 0.15:
            thr = local_pre + 0.06
            cross = _crossing_before_peak(sm3, thr, peak_i)
            if cross is not None and cross < peak_i:
                onset = _onset_from_crossing(ct, cy, sm3, thr, cross)
                # Pre / post confirmation for the spike onset.
                pre = [k for k in range(m) if ct[k] < onset]
                post = [k for k in range(m) if ct[k] >= onset]
                if (
                    len(pre) >= 6
                    and len(post) >= 7
                    and pre
                    and post
                    and ct[pre[-1]] - ct[pre[0]] >= 10.0
                    and ct[post[-1]] - ct[post[0]] >= 14.0
                ):
                    # Elevated segment: at least 3 readings over >=2 days.
                    elev = [k for k in range(m) if sm3[k] > early_base + 0.10]
                    if len(elev) >= 3 and ct[elev[-1]] - ct[elev[0]] >= 2.0:
                        return "spike_recovery", float(onset)

    # ---- step / rise: lasting level shift ----------------------------
    late_early = late_base - early_base
    if best_k >= 0 and best_diff > 0.065 and late_early > 0.04:
        # Rise vs step, decided from the segment after the best
        # split (not from an onset found first): a rise keeps
        # climbing after the split, a step plateaus there.
        post_k_y = cy[best_k:]
        post_k_t = ct[best_k:]
        third_k = max(1, len(post_k_y) // 3)
        early_post_k = _median(post_k_y[:third_k])
        late_post_k = _median(post_k_y[-third_k:])
        slope_k = _slope(post_k_t, post_k_y)
        span_k = post_k_t[-1] - post_k_t[0] if post_k_t else 0.0
        is_rise = (late_post_k - early_post_k > 0.18) or (
            late_post_k - early_post_k > 0.10
            and slope_k * span_k > 0.20
        )
        if is_rise:
            onset = _rise_onset(ct, cy)
            if onset is None:
                onset = None
            else:
                onset = float(onset)
        else:
            # Step threshold: half the step size, capped, so a large
            # step is not triggered early by cycle/level noise, while
            # a small step still uses the low 0.06 dex threshold.
            step_size = late_post_k - local_pre
            off = min(0.12, max(0.06, 0.35 * step_size))
            thr = local_pre + off
            cross = _first_crossing(ct, sm, thr, 6)
            onset = (
                _onset_from_crossing(ct, cy, sm, thr, cross)
                if cross is not None
                else None
            )
        if onset is not None:
            onset = float(onset)
            pre = [k for k in range(m) if ct[k] < onset]
            post = [k for k in range(m) if ct[k] >= onset]
            if (
                len(pre) >= 6
                and len(post) >= 7
                and pre
                and post
                and ct[pre[-1]] - ct[pre[0]] >= 10.0
                and ct[post[-1]] - ct[post[0]] >= 14.0
            ):
                return ("sustained_rise" if is_rise else "step_stable"), onset
            if is_rise:
                # The slope onset may sit a few days before the
                # confirmed pre span allows; fall back to the
                # threshold crossing, which is inside the segment.
                thr = local_pre + 0.06
                cross = _first_crossing(ct, sm, thr, 6)
                if cross is not None:
                    onset2 = _onset_from_crossing(ct, cy, sm, thr, cross)
                    pre2 = [k for k in range(m) if ct[k] < onset2]
                    post2 = [k for k in range(m) if ct[k] >= onset2]
                    if (
                        len(pre2) >= 6
                        and len(post2) >= 7
                        and ct[pre2[-1]] - ct[pre2[0]] >= 10.0
                        and ct[post2[-1]] - ct[post2[0]] >= 14.0
                    ):
                        return "sustained_rise", float(onset2)

    # ---- rule C: clear departure only in the last 2-5 readings ------
    # Baseline from everything except the last five readings.
    if m >= 20:
        base_c = _median(cy[:-5])
        # Walk back from the end while readings stay elevated.
        s_idx = m
        while s_idx > 0 and cy[s_idx - 1] > base_c + 0.08:
            s_idx -= 1
        tail_n = m - s_idx
        if 2 <= tail_n <= 5:
            tail_med = _median(cy[s_idx:])
            if tail_med - base_c > 0.13:
                # Not a decaying restart transient.
                if not (cy[-1] < cy[s_idx] - 0.15):
                    # Not a return to an earlier high regime: no
                    # 5-point window before the tail sits at the
                    # tail level.
                    earlier_high = False
                    for w in range(0, max(0, s_idx - 4)):
                        if abs(_median(cy[w : w + 5]) - tail_med) < 0.07:
                            earlier_high = True
                            break
                    if not earlier_high:
                        # Time rule C: use full active timestamps,
                        # before glitch removal.
                        first_tail_t = ct[s_idx]
                        # Index of that timestamp in the active list.
                        try:
                            ai = at.index(first_tail_t)
                        except ValueError:
                            ai = len(at) - tail_n
                        if ai > 0:
                            mid = 0.5 * (at[ai - 1] + at[ai])
                            if at[-1] - mid < 7.0:
                                return "insufficient_data", None

    return "no_change", None


# ---------------------------------------------------------------- I/O

def _find_cases(in_dir):
    files = sorted(Path(in_dir).glob("*.in"))
    return files


def main(argv):
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    # CLI convenience for local runs: main.py [input [output]]
    # An argument may be a directory or a single .in file.
    args = [a for a in argv[1:] if not a.startswith("-")]
    if args:
        p = Path(args[0])
        if p.is_dir():
            in_dir = str(p)
        elif p.is_file():
            in_dir = str(p.parent)
            os.environ["_MAKEFUN_SINGLE"] = p.name
        if len(args) > 1:
            out_dir = args[1]
    Path(out_dir).mkdir(parents=True, exist_ok=True)
    single = os.environ.get("_MAKEFUN_SINGLE")
    files = _find_cases(in_dir)
    if single:
        files = [f for f in files if f.name == single]
    if not files:
        # Nothing to do: still exit cleanly (harness mounts one case).
        return 0
    for in_file in files:
        stem = in_file.stem
        out_file = Path(out_dir) / (stem + ".out")
        try:
            data = json.loads(in_file.read_text(encoding="utf-8"))
            ts = [float(x) for x in data["timestamps"]]
            vs = [float(x) for x in data["values"]]
            label, onset = classify(ts, vs)
        except Exception:
            label, onset = "insufficient_data", None
        out_file.write_text(
            json.dumps({"label": label, "onset_time": onset}, ensure_ascii=False) + "\n",
            encoding="utf-8",
        )
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
