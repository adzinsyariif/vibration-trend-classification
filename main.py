"""Vibration trend classification and onset estimation.

Reads one JSON line per .in file in MAKEFUN_INPUT_DIR (default /input):
{"timestamps": [...], "values": [...]} with elapsed days and positive
amplitudes. Writes one JSON line to the matching .out file in
MAKEFUN_OUTPUT_DIR (default /output): {"label": ..., "onset_time": ...}.

Method (all in log-amplitude space, medians throughout for robustness):
  1. Split off low inactive floor readings when the value distribution is
     clearly bimodal (a wide empty gap between a low cluster and the rest).
  2. Mark isolated glitches (a reading far from both neighbours while the
     neighbours agree with each other).
  3. Apply insufficient-data rules A (fewer than 15 active readings,
     glitches during active periods counted) and B (active span < 14 days,
     active glitch timestamps kept).
  4. Detect a confirmed change on equal-count bin medians by scanning
     changepoints for three models: constant->constant (step),
     constant->linear (sustained rise), constant->constant->constant with
     recovery (spike). Confirmed changes need >=6 readings spanning
     >=10 days before onset and >=7 readings spanning >=14 days at/after.
  5. Refine the onset at reading level with the chosen model, then walk
     back over any ramp readings that already depart from the baseline.
  6. If no confirmed change exists, apply rule C: a clear departure only
     at the very end with 2..5 elevated readings (glitches excluded) whose
     tail span, measured on the full active timestamps, is under 7 days.
     Restart transients (decaying tail), returns to an earlier high
     regime and lone glitches do not trigger C.
  7. Otherwise the series is no_change.

Deterministic: no randomness, no clock, no network.
"""

import json
import math
import os
import sys


# ---------------------------------------------------------------- helpers

def _median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    mid = n // 2
    if n % 2:
        return s[mid]
    return 0.5 * (s[mid - 1] + s[mid])


def _mad_sigma(xs, med):
    if not xs:
        return 0.0
    return 1.4826 * _median([abs(x - med) for x in xs])


# ------------------------------------------------------- active / glitches

def _active_indices(logs):
    """Indices of active readings: drop a clearly separated low floor cluster.

    Two candidate splits are tried: the widest empty gap in sorted log
    values, and an absolute split at 0.2 (inactive floor readings in the
    examples sit at a few hundredths). A split is accepted only when the
    low cluster is genuinely low (median <= 0.15, or a huge gap with a
    very large ratio), the high cluster median is at least 3.5x the low
    one, and the high cluster holds at least 30% of the readings.
    """
    n = len(logs)
    order = sorted(range(n), key=lambda i: logs[i])
    sorted_logs = [logs[i] for i in order]

    def evaluate(pos, gap):
        """pos = last index of the low cluster in sorted order."""
        if pos < 1 or pos >= n - 1:
            return None
        low = sorted_logs[:pos + 1]
        high = sorted_logs[pos + 1:]
        med_low = math.exp(_median(low))
        med_high = math.exp(_median(high))
        if med_low <= 0:
            return None
        ratio = med_high / med_low
        high_frac = len(high) / n
        if high_frac < 0.3:
            return None
        if med_low <= 0.15 and ratio >= 3.5 and gap >= 0.35:
            return pos
        if gap >= 1.5 and ratio >= 15.0:
            return pos
        return None

    best_gap = 0.0
    best_pos = -1
    for j in range(n - 1):
        gap = sorted_logs[j + 1] - sorted_logs[j]
        if gap > best_gap:
            best_gap = gap
            best_pos = j
    chosen = evaluate(best_pos, best_gap) if best_pos >= 0 else None
    if chosen is None:
        # Absolute split at 0.2: low cluster = values <= 0.2.
        pos = -1
        for j, lv in enumerate(sorted_logs):
            if lv <= math.log(0.2):
                pos = j
            else:
                break
        if 0 <= pos < n - 1:
            gap = sorted_logs[pos + 1] - sorted_logs[pos]
            chosen = evaluate(pos, gap)
    if chosen is None:
        return list(range(n))
    keep = set(order[chosen + 1:])
    return [i for i in range(n) if i in keep]


def _glitch_positions(ay):
    """Positions of isolated glitches within the active log series."""
    out = set()
    for j in range(1, len(ay) - 1):
        if (abs(ay[j] - ay[j - 1]) > 0.7 and abs(ay[j] - ay[j + 1]) > 0.7
                and abs(ay[j - 1] - ay[j + 1]) < 0.35):
            out.add(j)
    return out


# ------------------------------------------------------------ binning / LS

class _Bins:
    """Equal-count bins of the shape series with prefix sums for LS fits."""

    def __init__(self, st, sy):
        m = len(st)
        nb = min(100, max(12, m // 3)) if m >= 36 else m
        size = (m + nb - 1) // nb
        self.t = []      # median time
        self.y = []      # median log value
        self.w = []      # reading count
        self.first = []  # first reading index
        self.last = []   # last reading index
        for start in range(0, m, size):
            end = min(m, start + size)
            self.t.append(_median(st[start:end]))
            self.y.append(_median(sy[start:end]))
            self.w.append(end - start)
            self.first.append(start)
            self.last.append(end - 1)
        self.n = len(self.t)
        # prefix sums: W, WY, WY2, WT, WT2, WTY
        self.p = [[0.0] * (self.n + 1) for _ in range(6)]
        for i in range(self.n):
            w = float(self.w[i])
            t = self.t[i]
            y = self.y[i]
            vals = (w, w * y, w * y * y, w * t, w * t * t, w * t * y)
            for k in range(6):
                self.p[k][i + 1] = self.p[k][i] + vals[k]

    def _seg(self, a, b):
        return [self.p[k][b] - self.p[k][a] for k in range(6)]

    def sse_const(self, a, b):
        w, wy, wy2, _wt, _wt2, _wty = self._seg(a, b)
        if w <= 0:
            return 0.0
        return max(0.0, wy2 - wy * wy / w)

    def mean(self, a, b):
        w, wy = self.p[0][b] - self.p[0][a], self.p[1][b] - self.p[1][a]
        return wy / w if w > 0 else 0.0

    def sse_linear(self, a, b):
        w, wy, wy2, wt, wt2, wty = self._seg(a, b)
        if w <= 0:
            return 0.0, 0.0, 0.0
        denom = w * wt2 - wt * wt
        if denom <= 1e-12:
            return max(0.0, wy2 - wy * wy / w), wy / w, 0.0
        slope = (w * wty - wt * wy) / denom
        inter = (wy - slope * wt) / w
        return max(0.0, wy2 - inter * wy - slope * wty), inter, slope

    def level(self, a, b):
        """Robust level of bins [a, b): median of bin medians."""
        return _median(self.y[a:b]) if b > a else 0.0


# ---------------------------------------------------------- change search

def _detect_change(st, sy):
    """Return (label, approx_onset_time, baseline_log, delta_log) or None."""
    m = len(st)
    if m < 13 or st[-1] - st[0] < 24.0:
        return None
    bins = _Bins(st, sy)
    nb = bins.n
    if nb < 6:
        return None
    diffs = [abs(bins.y[i + 1] - bins.y[i]) for i in range(nb - 1)]
    sigma_b = 1.4826 * _median(diffs) / math.sqrt(2.0) if diffs else 0.0
    theta = max(0.14, 2.5 * sigma_b)
    sse0 = bins.sse_const(0, nb)

    def pre_ok(s):
        cnt = bins.p[0][s]
        span = st[bins.last[s - 1]] - st[0]
        return cnt >= 6 and span >= 10.0

    def post_ok(s):
        cnt = bins.p[0][nb] - bins.p[0][s]
        span = st[-1] - st[bins.first[s]]
        return cnt >= 7 and span >= 14.0

    best_step = None   # (sse, s)
    best_rise = None   # (sse, s, inter, slope)
    for s in range(1, nb):
        if not (pre_ok(s) and post_ok(s)):
            continue
        sse_s = bins.sse_const(0, s) + bins.sse_const(s, nb)
        if best_step is None or sse_s < best_step[0]:
            best_step = (sse_s, s)
        lin = bins.sse_linear(s, nb)
        sse_r = bins.sse_const(0, s) + lin[0]
        if best_rise is None or sse_r < best_rise[0]:
            best_rise = (sse_r, s, lin[1], lin[2])

    best_spike = None  # (sse, s1, s2)
    for s1 in range(1, nb):
        if not pre_ok(s1):
            continue
        for s2 in range(s1 + 1, nb):
            mid_cnt = bins.p[0][s2] - bins.p[0][s1]
            mid_span = st[bins.last[s2 - 1]] - st[bins.first[s1]]
            post_cnt = bins.p[0][nb] - bins.p[0][s2]
            tail_cnt = bins.p[0][nb] - bins.p[0][s1]
            tail_span = st[-1] - st[bins.first[s1]]
            if mid_cnt < 3 or mid_span < 2.0 or post_cnt < 3:
                continue
            if tail_cnt < 7 or tail_span < 14.0:
                continue
            sse = (bins.sse_const(0, s1) + bins.sse_const(s1, s2)
                   + bins.sse_const(s2, nb))
            if best_spike is None or sse < best_spike[0]:
                best_spike = (sse, s1, s2)

    # Evaluate spike first: it needs elevation plus recovery.
    if best_spike is not None:
        sse_sp, s1, s2 = best_spike
        e = bins.level(0, s1)
        mid = bins.level(s1, s2)
        late = bins.level(s2, nb)
        dspike = mid - e
        if (dspike > theta and (late - e) < 0.5 * dspike
                and sse_sp < 0.92 * sse0):
            others = [x[0] for x in (best_step, best_rise) if x is not None]
            if not others or sse_sp <= 1.05 * min(others):
                # A brief decaying elevation right after a long gap is a
                # restart transient, not a genuine spike. A transient
                # starts at its peak and decays; a genuine spike rises
                # to its peak first.
                gaps = [st[i + 1] - st[i] for i in range(m - 1)]
                med_gap = _median(gaps) if gaps else 0.0
                first_mid = bins.first[s1]
                last_mid = bins.last[s2 - 1]
                gap_before = (st[first_mid] - st[first_mid - 1]
                              if first_mid > 0 else 0.0)
                mid_span = st[last_mid] - st[first_mid]
                mid_vals = sy[first_mid:last_mid + 1]
                starts_at_peak = sy[first_mid] >= max(mid_vals) - 0.1
                decaying = (_median(mid_vals[-2:])
                            < _median(mid_vals[:2]) - 0.2)
                transient = (gap_before > max(4.0, 4.0 * med_gap)
                             and starts_at_peak and decaying
                             and mid_span < 7.0)
                if not transient:
                    approx = 0.5 * (st[bins.last[s1 - 1]] + st[first_mid])
                    return ("spike_recovery", approx, e, dspike)

    # Step vs sustained rise.
    step_ok = False
    rise_ok = False
    d_step = 0.0
    e_step = 0.0
    if best_step is not None:
        e_step = bins.level(0, best_step[1])
        d_step = bins.level(best_step[1], nb) - e_step
        step_ok = d_step > theta and best_step[0] < 0.92 * sse0
    d_rise = 0.0
    e_rise = 0.0
    rise_amt = 0.0
    if best_rise is not None:
        _sse, s, inter, slope = best_rise
        e_rise = bins.level(0, s)
        late_level = bins.level(max(s, nb - 3), nb)
        early_post = bins.level(s, min(nb, s + 3))
        d_rise = late_level - e_rise
        rise_amt = late_level - early_post
        rise_ok = (slope > 0 and d_rise > theta
                   and rise_amt > max(0.14, 0.30 * d_rise)
                   and best_rise[0] < 0.92 * sse0)
    if rise_ok and (not step_ok or best_rise[0] < 0.99 * best_step[0]):
        s = best_rise[1]
        approx = 0.5 * (st[bins.last[s - 1]] + st[bins.first[s]])
        return ("sustained_rise", approx, e_rise, d_rise)
    if step_ok:
        s = best_step[1]
        approx = 0.5 * (st[bins.last[s - 1]] + st[bins.first[s]])
        return ("step_stable", approx, e_step, d_step)
    if rise_ok:
        s = best_rise[1]
        approx = 0.5 * (st[bins.last[s - 1]] + st[bins.first[s]])
        return ("sustained_rise", approx, e_rise, d_rise)
    return None


def _refine_onset(st, sy, approx, label, base_log, delta_log):
    """Reading-level onset: first sustained exit from the baseline band.

    The baseline level and its robust spread come from the readings before
    the approximate onset. A forward rolling median (5 readings) must leave
    the band baseline + max(0.15, 1.5*sigma) and stay out (to the end for a
    step/rise, for several windows for a spike). The estimate then walks
    back over readings that already sit above a lower departure threshold,
    which recovers the start of a ramp or a gradual rise. This is robust
    to pre-onset cycles, whose rolling medians stay inside the band, and
    to the convexity that biases a least-squares changepoint early.
    """
    m = len(st)
    pre = [y for t, y in zip(st, sy) if t < approx]
    if len(pre) >= 6:
        e = _median(pre)
        sig = _mad_sigma(pre, e)
    else:
        e = base_log
        sig = 0.1
    band = e + max(0.15, 1.5 * sig)
    if delta_log > 0:
        band = min(band, e + 0.6 * delta_log)
    win = 5
    roll = []
    for i in range(m):
        seg = [sy[j] for j in range(i, min(m, i + win))
               if st[j] - st[i] <= 10.0]
        roll.append(_median(seg) if seg else sy[-1])
    lo_t = approx - 20.0
    hi_t = approx + 30.0
    found = None
    for i in range(m):
        if st[i] < lo_t or st[i] > hi_t:
            continue
        if roll[i] <= band:
            continue
        if label == "spike_recovery":
            sustained = all(roll[j] > band
                            for j in range(i, min(m, i + 3)))
        else:
            rest = roll[i:]
            above = sum(1 for r in rest if r > band)
            sustained = (above >= 0.9 * len(rest)
                         and all(r > band for r in rest[-3:]))
        if sustained:
            found = i
            break
    if found is None:
        return approx
    k = found
    if label == "step_stable":
        # Walk back over a ramp: readings whose backward rolling median
        # already sits above a lower departure threshold.
        low_thresh = e + max(0.10, 1.2 * sig)
        steps = 0
        while k > 1 and steps < 12 and st[found] - st[k - 1] <= 8.0:
            back = _median(sy[max(0, k - 5):k])
            if back <= low_thresh:
                break
            k -= 1
            steps += 1
    elif label == "sustained_rise":
        # Walk back only while a smoothed backward median (9 readings)
        # strictly increases toward the band exit (a genuine gradual
        # departure, not a pre-onset cycle plateau) and stays above a
        # low threshold.
        low_thresh = e + max(0.05, 0.6 * sig)

        def back_roll(i):
            return _median(sy[max(0, i - 8):i + 1])

        steps = 0
        while (k > 1 and steps < 20 and st[found] - st[k - 1] <= 12.0
               and back_roll(k - 1) > low_thresh
               and back_roll(k - 1) < back_roll(k) - 0.01):
            k -= 1
            steps += 1
    if k <= 0:
        return st[0]
    onset = 0.5 * (st[k - 1] + st[k])
    if label == "sustained_rise":
        # For a slow rise the band exit lags the true departure. Fit the
        # post-exit log-linear trend and intersect it with the baseline,
        # moving the onset earlier by at most 4 days. Steep rises exit
        # the band promptly, so they are left alone.
        ft = st[found]
        xs = [t for t in st if ft <= t <= ft + 25.0]
        ys = [y for t, y in zip(st, sy) if ft <= t <= ft + 25.0]
        if len(xs) >= 5 and xs[-1] - xs[0] >= 10.0:
            mx = sum(xs) / len(xs)
            my = sum(ys) / len(ys)
            denom = sum((x - mx) ** 2 for x in xs)
            if denom > 0:
                slope = sum((x - mx) * (y - my)
                            for x, y in zip(xs, ys)) / denom
                if 0.003 < slope <= 0.03:
                    inter = my - slope * mx
                    t_cross = (e - inter) / slope
                    if ft - 10.0 <= t_cross < onset:
                        onset = max(t_cross, onset - 4.0)
    return onset


# ------------------------------------------------------------------ rule C

def _rule_c(at, st, sy):
    """True when rule C (insufficient data) applies. at = full active times."""
    m = len(st)
    if m < 20:
        return False
    base_vals = sy[:-8] if m > 16 else sy[: m // 2]
    e = _median(base_vals)
    sig = _mad_sigma(base_vals, e)
    delta = max(0.3, 4.0 * sig)
    k = 0
    for j in range(m - 1, -1, -1):
        if sy[j] > e + delta:
            k += 1
        else:
            break
    if k < 2 or k > 5:
        return False
    first_elev_t = st[m - k]
    pre_ts = [t for t in at if t < first_elev_t]
    if not pre_ts:
        return False
    t_pre = pre_ts[-1]
    if at[-1] - 0.5 * (t_pre + first_elev_t) >= 7.0:
        return False
    suffix = sy[m - k:]
    elev_med = _median(suffix)
    earlier = sy[: m - k]
    # Return to an earlier high regime does not trigger C.
    for j in range(len(earlier) - 2):
        if _median(earlier[j:j + 3]) >= elev_med - 0.15:
            return False
    # A decaying tail is a restart transient, not a departure.
    if suffix[-1] < suffix[0] - 0.2 and suffix[-1] <= e + 1.2 * delta:
        return False
    return True


# ---------------------------------------------------------------- classify

def classify(ts, vs):
    n = len(ts)
    if n == 0 or len(vs) != n:
        return "insufficient_data", None
    logs = [math.log(v) if v > 0 else -30.0 for v in vs]
    idx = _active_indices(logs)
    at = [ts[i] for i in idx]
    ay = [logs[i] for i in idx]
    if len(at) < 15:  # rule A (active glitches are still in at/ay here)
        return "insufficient_data", None
    if at[-1] - at[0] < 14.0:  # rule B
        return "insufficient_data", None
    glitches = _glitch_positions(ay)
    st = [t for j, t in enumerate(at) if j not in glitches]
    sy = [y for j, y in enumerate(ay) if j not in glitches]
    if len(st) < 13:
        st, sy = at, ay
    change = _detect_change(st, sy)
    if change is not None:
        label, approx, base_log, delta_log = change
        onset = _refine_onset(st, sy, approx, label, base_log, delta_log)
        onset = min(max(onset, ts[0]), ts[-1])
        # A confirmed change needs >=6 readings spanning >=10 days before
        # onset and >=7 readings spanning >=14 days at/after it (small
        # tolerances for estimation error). A tail-only departure that
        # fails this is not confirmed; rule C below may still apply.
        pre_t = [t for t in st if t < onset]
        post_t = [t for t in st if t >= onset]
        confirmed = (
            len(pre_t) >= 6 and (not pre_t or pre_t[-1] - pre_t[0] >= 9.0)
            and len(post_t) >= 7
            and (not post_t or post_t[-1] - post_t[0] >= 12.0))
        if confirmed:
            return label, round(onset, 6)
    if _rule_c(at, st, sy):
        return "insufficient_data", None
    return "no_change", None


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = sorted(os.listdir(in_dir))
    except OSError:
        return 0
    os.makedirs(out_dir, exist_ok=True)
    for name in names:
        if not name.endswith(".in"):
            continue
        path = os.path.join(in_dir, name)
        try:
            with open(path, "r", encoding="utf-8") as fh:
                data = json.loads(fh.read())
            ts = [float(x) for x in data["timestamps"]]
            vs = [float(x) for x in data["values"]]
            label, onset = classify(ts, vs)
        except Exception:
            label, onset = "insufficient_data", None
        out = {"label": label, "onset_time": onset}
        out_path = os.path.join(out_dir, name[:-3] + ".out")
        with open(out_path, "w", encoding="utf-8") as fh:
            fh.write(json.dumps(out) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
