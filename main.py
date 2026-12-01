import json, math, os


def median(a):
    a = sorted(a)
    n = len(a)
    return a[n // 2] if n % 2 else 0.5 * (a[n // 2 - 1] + a[n // 2])


def mean(a):
    return sum(a) / len(a)


def mad(a, med):
    return 1.4826 * median([abs(x - med) for x in a])


def solve(t, v):
    n = len(t)
    y = [math.log10(x) for x in v]

    # --- floor removal ---
    # The floor is a cluster of low readings (inactive sensor) separated from
    # the active readings by a gap in the sorted values. Find it two ways:
    # (a) the largest gap in the lower 60% of sorted values (catches a
    # minority floor even when a rise makes 2-means split baseline vs rise
    # instead of floor vs baseline); (b) 2-means as a fallback (catches a
    # majority floor, where the gap sits above the lower 60%).
    active = list(range(n))
    s = sorted(y)

    def floor_ok(low_idx, high_idx, sep):
        if not high_idx or not low_idx:
            return False
        # If the low cluster is really the floor, it must not keep going
        # after the high (active) cluster ends: a spike's baseline does
        # keep going, real floor does not.
        low_after_end = sum(1 for i in low_idx if t[i] > t[high_idx[-1]])
        if low_after_end > max(2, 0.05 * len(low_idx)):
            return False
        after = sum(1 for i in low_idx if i > high_idx[0])
        if after >= 0.25 * len(low_idx):
            return True
        if sep >= 0.50 and len(low_idx) > 2 and len(high_idx) > 2:
            gl = median([t[low_idx[i + 1]] - t[low_idx[i]] for i in range(len(low_idx) - 1)])
            gh = median([t[high_idx[i + 1]] - t[high_idx[i]] for i in range(len(high_idx) - 1)])
            if gl >= 4 * gh and gl > 0:
                return True
        return False

    # (a) gap-based
    lim = max(2, int(0.6 * n))
    best_gap, best_i = 0.0, -1
    for i in range(min(lim, n - 1)):
        g = s[i + 1] - s[i]
        if g > best_gap:
            best_gap, best_i = g, i
    if best_gap >= 0.12 and best_i >= 0:
        cut = s[best_i]
        low_idx = [i for i in range(n) if y[i] <= cut]
        high_idx = [i for i in range(n) if y[i] > cut]
        if floor_ok(low_idx, high_idx, best_gap):
            active = high_idx
    # (b) 2-means fallback
    if len(active) == n:
        lo, hi = s[max(0, n // 10)], s[min(n - 1, (9 * n) // 10)]
        for _ in range(20):
            sl = sh = cl = ch = 0
            for x in y:
                if abs(x - lo) <= abs(x - hi):
                    sl += x
                    cl += 1
                else:
                    sh += x
                    ch += 1
            if not cl or not ch:
                break
            nlo, nhi = sl / cl, sh / ch
            if abs(nlo - lo) < 1e-12 and abs(nhi - hi) < 1e-12:
                lo, hi = nlo, nhi
                break
            lo, hi = nlo, nhi
        if hi - lo >= 0.25:
            low_idx = [i for i in range(n) if abs(y[i] - lo) <= abs(y[i] - hi)]
            high_idx = [i for i in range(n) if abs(y[i] - lo) > abs(y[i] - hi)]
            if floor_ok(low_idx, high_idx, hi - lo):
                active = high_idx

    at = [t[i] for i in active]
    ay = [y[i] for i in active]
    m = len(active)

    # --- rules A / B ---
    if m < 15 or at[-1] - at[0] < 14:
        return "insufficient_data", None

    # --- 5-point median filter (detection only) ---
    d = [median(ay[max(0, i - 2):i + 3]) for i in range(m)]

    # --- mean scan; verify every k with shift >= 0.05 ---
    W = max(8, min(20, m // 5))
    pref = [0.0]
    for x in d:
        pref.append(pref[-1] + x)

    def wmean(a, b):
        return (pref[b] - pref[a]) / (b - a)

    def verify(k):
        pre = d[max(0, k - W):k]
        post = d[k:min(m, k + W)]
        later = d[k + W:min(m, k + 2 * W)]
        if len(pre) < 6 or len(post) < 4:
            return False
        pre_med = median(pre)
        med_shift = median(post) - pre_med
        peak_shift = max(post) - pre_med
        if med_shift < 0.05 and peak_shift < 0.15:
            return False
        thr = max(0.05, 4 * mad(pre, pre_med))
        if med_shift >= thr:
            if len(later) < 4:
                # Near the end there is no later window to prove persistence:
                # only a clear level shift counts (a cycle wiggle does not).
                return med_shift >= 0.10
            # Continuity: the elevation must not dip back to baseline between
            # the trigger and the later window. A cycle peak before the real
            # change passes the later-window check (the later window overlaps
            # the real change) but fails this: the 25th percentile of the
            # combined post+later stretch is still near baseline.
            combined = d[k:min(m, k + 2 * W)]
            cs = sorted(combined)
            p25 = cs[max(0, len(cs) // 4 - 1)] if cs else pre_med
            # Absolute floor, not relative to med_shift: a cycle peak before
            # the real change has a combined-window 25th percentile still at
            # baseline (the readings between peak and change), while a real
            # change keeps even its lower quartile clearly elevated.
            if median(later) - pre_med >= 0.5 * med_shift and p25 - pre_med >= 0.03:
                return True
        if peak_shift >= max(0.15, thr):
            over = sum(1 for x in post if x > pre_med + 0.5 * peak_shift)
            if over >= 3 and median(d[-5:]) - pre_med <= 0.12:
                return True
        return False

    # --- refine onset: piecewise constant + linear fit over fixed region ---
    def refine(k):
        lo_i = max(0, k - 30)
        hi_i = min(m, k + 30)
        best = None
        for s in range(max(6, lo_i + 3), min(m - 3, hi_i - 2) + 1):
            pre = d[lo_i:s]
            post = d[s:hi_i]
            post_t = at[s:hi_i]
            if len(pre) < 3 or len(post) < 3:
                continue
            pl = median(pre)
            sse = sum((x - pl) ** 2 for x in pre)
            mt = mean(post_t)
            my = mean(post)
            den = sum((a - mt) ** 2 for a in post_t)
            if den > 0:
                slope = sum((a - mt) * (b - my) for a, b in zip(post_t, post)) / den
                inter = my - slope * mt
                sse += sum((b - (inter + slope * a)) ** 2 for a, b in zip(post_t, post))
            else:
                sse += sum((b - my) ** 2 for b in post)
            if best is None or sse < best[0]:
                best = (sse, s)
        return best[1] if best else k

    def scan(k0):
        k = k0
        while k <= m - 7:
            if k < W:
                k += 1
                continue
            if wmean(k, min(m, k + W)) - wmean(k - W, k) >= 0.05 and verify(k):
                return k
            k += 1
        return None

    k = scan(6)
    if k is None:
        # Rule C: a clear upward departure only at the very end (2-5 elevated
        # readings) is insufficient_data, not no_change.
        base = median(ay[max(0, m - 35):max(1, m - 8)])
        tail = ay[max(0, m - 8):]
        elevated = [x for x in tail if x > base + 0.10]
        if len(elevated) >= 2 and tail and tail[-1] > base + 0.10:
            return "insufficient_data", None
        return "no_change", None

    # --- candidate loop ---
    while True:
        s = refine(k)
        pre_t = at[:s]
        post_t = at[s:]
        pre_span = pre_t[-1] - pre_t[0] if len(pre_t) > 1 else 0.0
        post_span = post_t[-1] - post_t[0] if len(post_t) > 1 else 0.0
        if len(pre_t) < 6 or pre_span < 10:
            k2 = scan(k + 1)
            if k2 is None:
                return "no_change", None
            k = k2
            continue
        if len(post_t) < 7 or post_span < 14:
            pre_level = median(d[max(0, k - 15):k])
            late_level = median(d[-3:])
            if abs(late_level - pre_level) <= 0.08:
                return "no_change", None
            return "insufficient_data", None
        break

    # --- confirmed change: classify shape from binned post medians ---
    r = min(s, k)
    pre_win = d[max(0, r - 15):r]
    pre_level = median(pre_win)
    post = d[s:]
    nb = 5
    bins = []
    for b in range(nb):
        a = b * len(post) // nb
        c = (b + 1) * len(post) // nb
        if c > a:
            bins.append(median(post[a:c]))
    peak = max(bins)
    late = median(bins[-2:])
    early = median(bins[:2])
    if peak - late >= 0.12 and late - pre_level <= 0.15 and peak - pre_level >= 0.18:
        label = "spike_recovery"
        j = s
        while j > 0 and d[j - 1] > pre_level + 0.10:
            j -= 1
        while j < m and d[j] <= pre_level + 0.10:
            j += 1
        if j >= m:
            j = s
        onset = (at[j - 1] + at[j]) / 2 if j > 0 else at[j]
    else:
        label = "sustained_rise" if late - early >= 0.06 else "step_stable"
        # g: centred 3-median of the RAW log values (glitch-proof, yet it
        # preserves a 2-reading dip back to baseline, which is what separates
        # a pre-onset cycle peak from the real change).
        g = [median(ay[max(0, i - 1):i + 2]) for i in range(m)]
        if label == "step_stable":
            # Onset: the transition's half-height crossing. A step can arrive
            # along a finite ramp whose foot sits inside the baseline band,
            # so the last-baseline scan lands at the foot of the ramp (dev-6:
            # 0.61 d early). The reference onset is the midpoint of the
            # transition, i.e. where the series crosses halfway between the
            # pre level and the post plateau (dev-6: between 50.95 and
            # 51.035, midpoint 50.9925 = exact; dev-4's abrupt step crosses
            # half-height at its step bracket, so it stays exact too).
            plateau = late
            half = pre_level + 0.5 * (plateau - pre_level)
            onset = None
            if plateau - pre_level >= 0.06:
                for j in range(max(1, s), m):
                    if g[j] >= half and g[j - 1] < half:
                        # The crossing must be sustained: a slow pre-onset
                        # creep can blip across half-height and dip back
                        # (dev-4: creep crosses at ~72.9, then dips back
                        # below half until the real step at 74.09). Require
                        # the median of the next 5 readings to stay above
                        # half before accepting the crossing.
                        nxt = g[j + 1:min(m, j + 6)]
                        if len(nxt) >= 3 and median(nxt) > half:
                            onset = (at[j - 1] + at[j]) / 2
                            break
            if onset is None:
                onset = (at[s - 1] + at[s]) / 2
        else:
            # onset: last time the series sat at the baseline level before the
            # sustained departure. Cycles return to baseline; the real change
            # does not.
            # The search is confined to a +-15 day window around the refine /
            # trigger anchors: scanning from the very end would pick up late
            # post-change cycle troughs that dip back near the threshold.
            # baseline level = median of the smoothed series over a 30-reading
            # pre-change window (long enough to average over ~2 cycles, so a
            # dip-heavy short window cannot drag it down); onset is where the
            # series last sat within 0.05 dex of that level before the
            # sustained departure.
            pre_level = median(g[max(0, r - 30):r])
            thr = pre_level + 0.05
            t_lo = min(at[s], at[k]) - 15.0
            t_hi = max(at[s], at[k]) + 15.0
            lo_j = max(2, next((i for i in range(m) if at[i] >= t_lo), 2))
            hi_j = min(m - 6, next((i for i in range(m - 1, -1, -1) if at[i] <= t_hi), m - 6))
            onset = None
            for j in range(hi_j, lo_j - 1, -1):
                if g[j] > thr or g[j - 1] > thr or g[j - 2] > thr:
                    continue
                nxt = g[j + 1:min(m, j + 6)]
                if len(nxt) < 3 or median(nxt) <= thr:
                    continue
                rest = g[j + 1:]
                if len(rest) < 5 or sum(1 for x in rest if x > thr) < 0.85 * len(rest):
                    continue
                onset = (at[j] + at[j + 1]) / 2
                break
            if onset is None:
                onset = (at[s - 1] + at[s]) / 2
    return label, onset


def main():
    inp = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    outp = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(outp, exist_ok=True)
    for name in sorted(os.listdir(inp)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(inp, name), "r", encoding="utf-8") as f:
            data = json.load(f)
        label, onset = solve(data["timestamps"], data["values"])
        out = {"label": label, "onset_time": onset}
        stem = name[:-3]
        with open(os.path.join(outp, stem + ".out"), "w", encoding="utf-8") as f:
            f.write(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()
