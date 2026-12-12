"""Vibration trend classification and onset estimation.

Entry for make.fun bounty "Vibration Trend Classification and Onset
Estimation". Standard library only; deterministic (no randomness, no clock,
no network). Reads every *.in JSON line from MAKEFUN_INPUT_DIR and writes the
matching *.out JSON line to MAKEFUN_OUTPUT_DIR.

Pipeline (all work in log10 amplitude, which linearises multiplicative
changes):
  1. Split inactive floor readings from active readings at the largest log
     gap whose lower cluster is a true sensor floor (max <= 0.25).
  2. Rules A/B: <15 active readings, or active span <14 days -> insufficient.
  3. De-glitch: drop only isolated >0.40 dex deviations (a run of deviant
     readings is a real departure, not a glitch).
  4. Rolling-median profile (11 readings) binned to ~160 bins; start/end
     levels are medians over the first/last 25% of the span.
  5. Spike: a run of >=2 consecutive raw active readings >1.20x baseline
     spanning >=2 days, peaking >=1.40x, with a rise before the peak or a
     persisting elevation after it, and a recovery to near baseline after.
  6. Step vs rise: time to go from 20% to 80% of the total change (<=10 d
     -> step), with a step/rise SSE comparison as tie-break; a levels guard
     rejects changes that move neither the low nor the high quantile.
  7. Onsets: step -> short-ramp fit; rise -> band-crossing minus lag, with a
     plateau-hover correction; spike -> first elevated reading.
  8. A change only wins outright if confirmed (>=6 active readings spanning
     >=10 d before onset, >=7 spanning >=14 d after). Otherwise rule C
     (a late-only 2-5 reading departure with <7 d confirmation) yields
     insufficient_data; a substantial unconfirmed change keeps its label.
"""
import json, math, os, statistics, sys

def median(xs):
    return statistics.median(xs)

# ---------- active/floor separation ----------
def log_gap_active(ts, vs):
    n = len(vs)
    lv = sorted((math.log10(v), i) for i, v in enumerate(vs))
    gaps = sorted(((lv[i+1][0]-lv[i][0], lv[i][0], lv[i+1][0]) for i in range(n-1)),
                  key=lambda g: -g[0])
    for gap, lo, hi in gaps:
        if gap < 0.09:
            break
        lower_max = 10 ** lo
        if lower_max <= 0.25:
            thr = 10 ** ((lo+hi)/2)
            active = [v > thr for v in vs]
            return active, thr, gap, len([a for a in active if a])
    return [True]*n, None, 0.0, n

# ---------- de-glitch (shape analysis only) ----------
# The reference is a preliminary rolling-median profile over ALL active
# readings (computed before de-glitching); a glitch is a reading that
# deviates >0.40 dex from that robust local median. Runs of deviant readings
# are real departures, not glitches, so only isolated deviations are dropped.
def deglitch(ts, vs, active, ref_pv):
    idx = [i for i in range(len(vs)) if active[i]]
    if len(idx) < 5:
        return idx
    lv = [math.log10(vs[i]) for i in idx]
    n = len(idx)
    devs = [lv[k]-ref_pv[k] for k in range(n)]
    keep = [True]*n
    for _ in range(2):
        for k in range(n):
            if not keep[k]:
                continue
            dev = devs[k]
            if abs(dev) <= 0.40:
                continue
            # isolated? neighbours (prev/next kept active) must not share the deviation
            iso = True
            for j in (k-1, k+1):
                if 0 <= j < n and keep[j]:
                    devj = devs[j]
                    if devj*dev > 0 and abs(devj) > 0.25:
                        iso = False
            if iso:
                keep[k] = False
    return [idx[k] for k in range(n) if keep[k]]

# ---------- profiles ----------
def profile(ts, vs, active, keep, halfwin=5):
    idx = keep
    lv = [math.log10(vs[i]) for i in idx]
    pt = [ts[i] for i in idx]
    n = len(idx)
    w = 2*halfwin+1
    pv = []
    for k in range(n):
        lo = max(0, k-halfwin); hi = min(n, k+halfwin+1)
        if hi-lo < w:
            # full-size window at the edges (extend into the series) so a
            # transient near the start/end cannot move the edge medians
            if lo == 0:
                hi = min(n, w)
            else:
                lo = max(0, n-w)
        pv.append(median(lv[lo:hi]))
    return pt, pv, idx

def bin_profile(pt, pv, nbins=160):
    n = len(pt)
    if n == 0:
        return [], []
    if n <= nbins:
        return list(pt), list(pv)
    bt, bv = [], []
    per = n/nbins
    for b in range(nbins):
        lo = int(b*per); hi = max(lo+1, int((b+1)*per))
        bt.append(median(pt[lo:hi]))
        bv.append(median(pv[lo:hi]))
    return bt, bv

def _slope(xs, ys):
    n = len(xs)
    mx = sum(xs)/n; my = sum(ys)/n
    den = sum((x-mx)**2 for x in xs)
    if den == 0:
        return 0.0
    return sum((x-mx)*(y-my) for x, y in zip(xs, ys))/den

def confirmed(ts, vs, active, tau):
    pre = [ts[i] for i in range(len(ts)) if active[i] and ts[i] < tau]
    post = [ts[i] for i in range(len(ts)) if active[i] and ts[i] >= tau]
    return (len(pre) >= 6 and len(post) >= 7
            and (pre[-1]-pre[0] >= 10 if len(pre) >= 2 else False)
            and (post[-1]-post[0] >= 14 if len(post) >= 2 else False))

def rule_c(ts, vs, active, keep):
    """Late-only departure with 2-5 elevated readings and <7d confirmation."""
    act_idx = [i for i in range(len(vs)) if active[i]]
    if len(act_idx) < 15:
        return False
    lv = {i: math.log10(vs[i]) for i in act_idx}
    keep_set = set(keep)
    kept = [i for i in act_idx if i in keep_set]
    if len(kept) < 15:
        return False
    base = median([lv[i] for i in kept[:-5]])
    for k in range(2, 6):
        if k > len(kept):
            break
        tail = kept[-k:]
        pre = kept[-k-5:-k] if len(kept) > k+4 else kept[:-k]
        if not pre:
            continue
        tmed = median([lv[i] for i in tail])
        if tmed <= base+0.10:
            continue
        if sum(1 for i in tail if lv[i] > base+0.07) < k-1:
            continue
        pmed = median([lv[i] for i in pre])
        if abs(pmed-base) > 0.07:
            continue
        # not decaying back: last tail value must not be well below the peak
        if lv[tail[-1]] < tmed-0.10 and lv[tail[-1]] < lv[tail[0]]:
            continue
        # not a return to an earlier sustained level: max 10-reading rolling
        # median of the pre-tail series must be well below the tail median
        pre_lv = [lv[i] for i in kept[:-k]]
        roll = [median(pre_lv[j:j+10]) for j in range(0, max(1, len(pre_lv)-9))]
        if roll and max(roll) > tmed-0.12:
            continue
        # time: last active minus midpoint(last pre-departure active, first tail)
        all_act = act_idx
        first_tail = tail[0]
        pre_dep = [i for i in all_act if i < first_tail]
        if not pre_dep:
            continue
        mid = (ts[pre_dep[-1]] + ts[first_tail]) / 2
        if ts[all_act[-1]] - mid < 7:
            return True
    return False

# ---------- onset estimators ----------
def fit_step(bt, bv, L0, Dmax):
    n = len(bt)
    L1 = median(bv[int(n*0.75):])
    best = None
    for tau_i in range(1, n-2):
        for D in (0.0, 0.5, 1.0, 2.0):
            if D > Dmax:
                continue
            sse = 0.0
            for j in range(n):
                if bt[j] <= bt[tau_i]:
                    m = L0
                elif D <= 0 or bt[j] >= bt[tau_i]+D:
                    m = L1
                else:
                    f = (bt[j]-bt[tau_i])/D
                    m = L0+(L1-L0)*f
                sse += (bv[j]-m)**2
            if best is None or sse < best[0]:
                best = (sse, bt[tau_i], D)
    return best  # (sse, tau, D)

def fit_rise(bt, bv, L0):
    n = len(bt)
    best = None
    for tau_i in range(1, n-2):
        xs = [bt[j] for j in range(n) if bt[j] >= bt[tau_i]]
        ys = [bv[j] for j in range(n) if bt[j] >= bt[tau_i]]
        if len(xs) < 5:
            continue
        sl = _slope(xs, ys)
        if sl <= 0:
            continue
        sse = sum((bv[j]-L0)**2 for j in range(n) if bt[j] < bt[tau_i])
        sse += sum((y-(L0+sl*(x-bt[tau_i])))**2 for x, y in zip(xs, ys))
        if best is None or sse < best[0]:
            best = (sse, bt[tau_i], sl)
    return best

def rise_onset_band(bt, bv, L0):
    n = len(bv)
    pre = bv[:max(5, int(n*0.4))]
    A = max(0.05, max(pre)-L0)
    sm = [median(bv[max(0, i-3):min(n, i+4)]) for i in range(n)]
    for i in range(n):
        if sm[i] > L0+A+0.02:
            j10 = next((j for j in range(i, n) if bt[j]-bt[i] >= 10), n-1)
            j14 = next((j for j in range(i, n) if bt[j]-bt[i] >= 14), n-1)
            if sm[j10] <= L0+2*A:
                continue
            if any(sm[j] <= L0+A for j in range(i, j14+1)):
                continue
            sl = _slope(bt[i:j10+1], sm[i:j10+1])
            if sl <= 0.001:
                continue
            lag = A/sl
            pre7 = [sm[j] for j in range(n) if bt[i]-7 <= bt[j] < bt[i]]
            if len(pre7) >= 3 and median(pre7) > L0+0.5*A and (max(pre7)-min(pre7)) < 0.025:
                lag *= 0.5
            return bt[i]-lag
    return None

def t2080(bt, bv, L0, L1):
    """Time for the smoothed profile to go from 20% to 80% of the change."""
    n = len(bt)
    if n < 10:
        return None
    sm = [median(bv[max(0, i-3):min(n, i+4)]) for i in range(n)]
    D = L1-L0
    # first sustained crossing of the 80% level
    t80 = None
    for i in range(n):
        if sm[i] >= L0+0.8*D and all(sm[j] >= L0+0.8*D-0.02 for j in range(i, min(n, i+3))):
            t80 = bt[i]
            break
    if t80 is None:
        return None
    # last time before t80 that the profile was still below the 20% level:
    # this is where the transition actually starts (ignores earlier drift)
    below = [bt[i] for i in range(n) if bt[i] < t80 and sm[i] < L0+0.2*D]
    if not below:
        return 0.0
    return max(0.0, t80-max(below))

# ---------- main classification ----------
def classify(ts, vs):
    n = len(ts)
    active, thr, gap, nact = log_gap_active(ts, vs)
    act_idx = [i for i in range(n) if active[i]]
    info = {'n_active': len(act_idx)}
    if len(act_idx) < 15:
        return 'insufficient_data', None, info
    if act_idx[-1] and act_idx[0] is not None:
        if ts[act_idx[-1]]-ts[act_idx[0]] < 14:
            return 'insufficient_data', None, info
    keep = deglitch(ts, vs, active, profile(ts, vs, active, act_idx)[1])
    pt, pv, idx = profile(ts, vs, active, keep)
    bt, bv = bin_profile(pt, pv)
    if len(bt) < 10:
        return 'no_change', None, info
    span = bt[-1]-bt[0]
    w25 = span*0.25
    start_vals = [bv[j] for j in range(len(bt)) if bt[j]-bt[0] <= w25]
    end_vals = [bv[j] for j in range(len(bt)) if bt[-1]-bt[j] <= w25]
    if len(start_vals) < 3:
        start_vals = bv[:max(3, len(bv)//5)]
    if len(end_vals) < 3:
        end_vals = bv[-max(3, len(bv)//5):]
    L0 = median(start_vals)
    L1 = median(end_vals)
    mx = max(bv)
    info.update({'start': round(10**L0, 4), 'end': round(10**L1, 4),
                 'max': round(10**mx, 4), 'end/start': round(10**(L1-L0), 3),
                 'max/start': round(10**(mx-L0), 3)})
    MAT = 0.068

    # --- spike: runs of consecutive elevated raw active readings ---
    # A genuine spike is a multi-reading, multi-day elevation that RISES to a
    # peak and then recovers. A restart transient jumps straight to its max
    # and decays, so it has no rise before the peak.
    L0v = 10**L0
    raw = [(ts[i], vs[i]) for i in idx]  # de-glitched active readings, in time
    runs = []
    k = 0
    while k < len(raw):
        if raw[k][1] > L0v*1.20:
            j = k
            gaps = 0
            while j+1 < len(raw):
                if raw[j+1][1] > L0v*1.20:
                    j += 1; gaps = 0
                elif gaps == 0 and j+2 < len(raw) and raw[j+2][1] > L0v*1.20:
                    j += 2; gaps = 1
                else:
                    break
            runs.append((k, j))
            k = j+1
        else:
            k += 1
    if runs:
        def _run_peak(r):
            return max(raw[m][1] for m in range(r[0], r[1]+1))
        def _run_max_idx(r):
            return max(range(r[0], r[1]+1), key=lambda m: raw[m][1])
        ranked = sorted(runs, key=lambda r: -_run_peak(r))
        best = ranked[0]
        second_peak = _run_peak(ranked[1]) if len(ranked) > 1 else 0.0
        pk_idx = _run_max_idx(best)
        nrun = best[1]-best[0]+1
        span_run = raw[best[1]][0]-raw[best[0]][0]
        # recovery: the level after the run returns well below the peak
        # (median of readings in the 14 days after the run's end)
        rec_ok = False
        post_run = [raw[m][1] for m in range(best[1]+1, len(raw))
                    if raw[m][0] <= raw[best[1]][0]+14]
        if len(post_run) >= 3:
            post_med = median(post_run)
            if post_med < L0v*1.3 and post_med < 0.8*_run_peak(best):
                rec_ok = True
        # shape: either a rise before the peak, or the elevation persists
        # after the peak (>=2 readings >1.15x spanning >=2.5 days) -- a restart
        # transient decays to baseline within ~2 days and has neither
        rise_ok = pk_idx > best[0]
        persist = [m for m in range(pk_idx+1, len(raw))
                   if raw[m][0] <= raw[pk_idx][0]+8 and raw[m][1] > L0v*1.15]
        persist_ok = (len(persist) >= 2
                      and raw[persist[-1]][0]-raw[persist[0]][0] >= 2.5)
        if (_run_peak(best) >= L0v*1.4 and nrun >= 2 and span_run >= 2
                and (rise_ok or persist_ok) and rec_ok
                and (_run_peak(best) >= 1.4*second_peak or len(ranked) == 1)):
            tau = raw[best[0]][0]
            if confirmed(ts, vs, active, tau):
                return 'spike_recovery', tau, info
            if rule_c(ts, vs, active, keep):
                return 'insufficient_data', None, info
            return 'spike_recovery', tau, info
    # --- lasting change: step vs rise (only a confirmed change wins outright) ---
    change = None
    if not (L1-L0 < MAT and mx-L0 < 0.10):
        conc = t2080(bt, bv, L0, L1)
        sse_step, tau_step, D_step = fit_step(bt, bv, L0, 12.0)
        _fr = fit_rise(bt, bv, L0)
        if _fr is None:
            sse_rise, tau_rise, sl_rise = float('inf'), None, 0.0
        else:
            sse_rise, tau_rise, sl_rise = _fr
        info.update({'sse_step': round(sse_step, 4), 'sse_rise': round(sse_rise, 4),
                     'step_D': D_step, 't2080': round(conc, 1) if conc is not None else None})
        is_step = None
        if conc is not None:
            is_step = conc <= 10.0
        if is_step is None:
            is_step = sse_step < 0.90*sse_rise
        elif 7.0 <= conc <= 14.0:
            is_step = sse_step < 0.90*sse_rise
        if is_step:
            _, tau, _ = fit_step(bt, bv, L0, 2.0)
            change = ('step_stable', tau)
        else:
            tau = rise_onset_band(bt, bv, L0)
            if tau is None:
                tau = tau_rise
            elif tau_rise is not None and not confirmed(ts, vs, active, tau) and confirmed(ts, vs, active, tau_rise):
                tau = tau_rise
            change = ('sustained_rise', tau)
        # levels guard: a real shift moves both the low and high quantiles
        # across the change point; recurring levels alone do not
        if change[1] is not None:
            tau_f = change[1]
            pre_v = [bv[j] for j in range(len(bt)) if bt[j] < tau_f]
            post_v = [bv[j] for j in range(len(bt)) if bt[j] >= tau_f]
            if len(pre_v) >= 10 and len(post_v) >= 10:
                def _q(xs, q):
                    s = sorted(xs)
                    return s[min(len(s)-1, int(q*len(s)))]
                sh_lo = _q(post_v, 0.25)-_q(pre_v, 0.25)
                sh_hi = _q(post_v, 0.75)-_q(pre_v, 0.75)
                info['qshift'] = (round(sh_lo, 3), round(sh_hi, 3))
                if max(sh_lo, sh_hi) < 0.05:
                    change = None
        if change is not None and change[1] is not None and confirmed(ts, vs, active, change[1]):
            return change[0], change[1], info
    # --- no confirmed change: rule C, else the unconfirmed change, else no_change ---
    if rule_c(ts, vs, active, keep):
        return 'insufficient_data', None, info
    if change is not None and change[1] is not None:
        # an unconfirmed change is only kept if the post-onset group is
        # substantial (>=5 readings spanning >=7d); a phantom change at the
        # very end (e.g. a late operating level) is dropped to no_change
        tau_f = change[1]
        post = [ts[i] for i in range(len(ts)) if active[i] and ts[i] >= tau_f]
        if len(post) >= 5 and len(post) >= 2 and post[-1]-post[0] >= 7:
            return change[0], change[1], info
    return 'no_change', None, info

def solve_one(ts, vs):
    label, tau, _ = classify(ts, vs)
    if tau is not None:
        tau = min(max(tau, ts[0]), ts[-1])
    return label, tau

def solve_case(case):
    """Reject unusable JSON samples as a unit; never realign the two arrays."""
    insufficient = 'insufficient_data', None
    if not isinstance(case, dict):
        return insufficient
    ts, vs = case.get('timestamps'), case.get('values')
    if not isinstance(ts, list) or not isinstance(vs, list) or len(ts) != len(vs):
        return insufficient

    def finite_number(x):
        # bool is a subclass of int, but a JSON boolean is not a reading.
        return type(x) in (int, float) and math.isfinite(x)

    try:
        if not all(finite_number(t) and finite_number(v) and v > 0 for t, v in zip(ts, vs)):
            return insufficient
        return solve_one(ts, vs)
    except OverflowError:
        # A huge integer can overflow isfinite, or finite inputs can overflow a fit.
        return insufficient

def main():
    in_dir = os.environ.get('MAKEFUN_INPUT_DIR', '/input')
    out_dir = os.environ.get('MAKEFUN_OUTPUT_DIR', '/output')
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith('.in'):
            continue
        with open(os.path.join(in_dir, name), encoding='utf-8') as f:
            case = json.load(f)
        label, tau = solve_case(case)
        out = {'label': label, 'onset_time': tau}
        with open(os.path.join(out_dir, name[:-3]+'.out'), 'w', encoding='utf-8') as f:
            f.write(json.dumps(out)+'\n')

if __name__ == '__main__':
    main()
