"""
NightPlan.py: experimental night planner for the APF (branch scheduler_redesign_lp_exp).

Chooses which targets to observe tonight, and when, by solving a mixed-integer
linear program with HiGHS (scipy.optimize.milp). It reuses the live scheduler's
visibility cuts (Visible, Observability, SunPos) and scoring
(UCOScheduler.compute_priorities), so plans can be compared with what get_next does.

The night (sun at -9 deg to -9 deg) is divided into SLOT_MIN minute slots.
There is one binary variable x[i,s] for each target i and each slot s in which
the target could start and stay observable for its whole exposure.

  maximise   sum w[i,s] x[i,s]  -  OVER_PENALTY * sum_p over[p]
  subject to sum_s x[i,s] <= 1                          each target at most once
             sum of x[i,s] covering slot t <= 1          one exposure at a time
             sum_{i in p} hours[i] x[i,s] - over[p] <= budget[p]   soft program budget

w[i,s] is the compute_priorities score plus a tie-break (< 1) favouring the
scaled elevation, as UCOScheduler._select does. Program budgets are soft, like
the live scheduler, which demotes programs over their hours rather than dropping
them. B stars, calibration stars and template-only targets are left to the live
selector.

usage: python NightPlan.py --date 2026-12-14 --dir ~/test_scheduler
"""
import argparse
import datetime
import math
import os
import sys
import time
from zoneinfo import ZoneInfo

import numpy as np
import ephem
import astropy.io.ascii
from astropy.table import Table
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix

sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../Main"))
import Observability
import ParseUCOSched
import SunPos
import UCOScheduler
import Visible

SLOT_MIN = 10        # slot length, minutes
ACQUIRE_SEC = 70     # acquisition overhead per target, as in sim_nights.py
OVER_PENALTY = 200   # score lost per hour a program is planned past tonight's budget
TIE_BREAK = 0.5      # weight of the scaled-elevation tie-break, kept below 1
SITE_TZ = ZoneInfo("America/Los_Angeles")


def load_tables(datadir):
    """Read googledex.dat, rank_table and time_left.csv as the live system leaves them."""
    star_table = astropy.io.ascii.read(os.path.join(datadir, "googledex.dat"), format="ecsv")
    rank_table = astropy.io.ascii.read(os.path.join(datadir, "rank_table"))
    time_left = astropy.io.ascii.read(os.path.join(datadir, "time_left.csv"))

    # as in ParseUCOSched.make_rank_table, the booleans are read back as strings
    rank_table['too'] = [str(t) == 'True' for t in rank_table['too']]
    # as in UCOTargetTables.append_too_column
    too_sheets = set(rank_table['sheetn'][rank_table['too']])
    star_table['too'] = [s in too_sheets for s in star_table['sheetn']]
    return star_table, rank_table, time_left


def night_window(date_str):
    """Naive UT datetimes for the night starting on local date date_str:
    (start, end) with the sun at -9 deg, and (faint_start, faint_end) at -18 deg."""
    noon = datetime.datetime.strptime(date_str, "%Y-%m-%d").replace(hour=12, tzinfo=SITE_TZ)
    noon = noon.astimezone(datetime.timezone.utc).replace(tzinfo=None)
    times = []
    for horizon in ('-9', '-18'):
        sunset, sunrise = SunPos.compute_sunset_rise(noon, horizon=horizon)
        times.append(noon + datetime.timedelta(seconds=sunset))
        times.append(noon + datetime.timedelta(seconds=sunrise))
    return times


def hour_budgets(rank_table, time_left, night_hours):
    """Tonight's hours per program, as ParseUCOSched.make_hour_table computes them:
    |frac| of the night, capped by the hours the program has left."""
    left = dict(zip(time_left['runname'], time_left['left']))
    tot = np.abs(rank_table['frac']) * night_hours
    for k, sheetn in enumerate(rank_table['sheetn']):
        if sheetn in left:
            tot[k] = max(0.0, min(tot[k], left[sheetn]))
    return Table([rank_table['sheetn'], rank_table['frac'], tot, 0.0 * tot],
                 names=['sheetn', 'frac', 'tot', 'cur'])


def build_candidates(star_table, stars, rank_table, hour_table, start, end, faint_start, faint_end):
    """Return the variables as arrays (target index, start slot, weight), the slot
    times, the length of each target's observation in slots, and its duration in seconds."""
    slot_sec = SLOT_MIN * 60
    nslots = int((end - start).total_seconds() // slot_sec)
    slot_times = [start + datetime.timedelta(seconds=s * slot_sec) for s in range(nslots)]

    durations = Observability.tot_exp_times(star_table, len(star_table)) + ACQUIRE_SEC
    durations = np.asarray(durations, dtype=float)
    nslots_needed = np.ceil(durations / slot_sec).astype(int)

    score = np.asarray(UCOScheduler.compute_priorities(star_table, start, rank_table=rank_table,
                                                       hour_table=hour_table), dtype=float)
    yes = lambda col: np.isin(np.char.upper(np.asarray(star_table[col], dtype=str)), ['Y'])
    plannable = (score > 0) & ~yes('Bstar') & ~yes('cal_star') & ~yes('only_template')

    faint = (np.asarray(star_table['Vmag']) > 11.0) & ~np.asarray(star_table['too'], dtype=bool)
    ra = np.asarray(star_table['ra'])
    dec = np.asarray(star_table['dec'])

    tgt, slot, weight = [], [], []
    for s, t in enumerate(slot_times):
        apf_obs = SunPos.make_APF_obs(t)
        moon = ephem.Moon()
        moon.compute(apf_obs)

        ok = plannable.copy()
        ok &= Observability.behind_moon(moon, ra, dec)
        ok &= SunPos.sun_el_check(star_table, apf_obs, horizon='-18')
        ok &= Observability.condition_cuts(moon, 0, 1, star_table)
        finish = np.array([(t + datetime.timedelta(seconds=d)) for d in durations])
        ok &= np.where(faint, (finish <= faint_end) & (t >= faint_start), finish <= end)
        idx = np.flatnonzero(ok)
        if len(idx) == 0:
            continue

        vis, _, scaled = Visible.visible(apf_obs, [stars[i] for i in idx], durations[idx],
                                         shiftwest=True)
        vis = np.asarray(vis, dtype=bool)
        for i, se in zip(idx[vis], scaled[vis]):
            tgt.append(i)
            slot.append(s)
            weight.append(score[i] + TIE_BREAK * np.clip(se, 0, 90) / 90.0)

    return (np.array(tgt, dtype=int), np.array(slot, dtype=int), np.array(weight),
            slot_times, nslots_needed, durations)


def solve(tgt, slot, weight, nslots, nslots_needed, durations, star_table, hour_table,
          time_limit=60.0, gap=0.01):
    """Build and solve the MILP. Returns (chosen variable indices, over-budget hours, result)."""
    nx = len(tgt)
    programs = list(hour_table['sheetn'])
    nprog = len(programs)
    prog_index = {p: k for k, p in enumerate(programs)}

    rows, cols, vals, lb, ub = [], [], [], [], []
    r = 0
    # each target at most once
    for i in np.unique(tgt):
        js = np.flatnonzero(tgt == i)
        rows += [r] * len(js); cols += list(js); vals += [1.0] * len(js)
        lb.append(0); ub.append(1); r += 1
    # one exposure at a time: variable j occupies slots slot[j] .. slot[j]+len-1
    first_row = r
    for j in range(nx):
        for t in range(slot[j], min(nslots, slot[j] + nslots_needed[tgt[j]])):
            rows.append(first_row + t); cols.append(j); vals.append(1.0)
    lb += [0] * nslots; ub += [1] * nslots; r += nslots
    # soft program budgets: hours - over <= budget
    for j in range(nx):
        p = prog_index.get(star_table['sheetn'][tgt[j]])
        if p is not None:
            rows.append(r + p); cols.append(j); vals.append(durations[tgt[j]] / 3600.0)
    for p in range(nprog):
        rows.append(r + p); cols.append(nx + p); vals.append(-1.0)
    lb += [-np.inf] * nprog; ub += list(hour_table['tot']); r += nprog

    A = coo_matrix((vals, (rows, cols)), shape=(r, nx + nprog)).tocsr()
    c = np.concatenate([-weight, np.full(nprog, OVER_PENALTY)])
    integrality = np.concatenate([np.ones(nx), np.zeros(nprog)])
    bounds = Bounds(np.zeros(nx + nprog), np.concatenate([np.ones(nx), np.full(nprog, np.inf)]))

    res = milp(c, constraints=LinearConstraint(A, lb, ub), integrality=integrality,
               bounds=bounds, options={'time_limit': time_limit, 'mip_rel_gap': gap})
    if res.x is None:
        return np.array([], dtype=int), np.zeros(nprog), res
    chosen = np.flatnonzero(res.x[:nx] > 0.5)
    return chosen, res.x[nx:], res


def main():
    parser = argparse.ArgumentParser(description="Experimental MILP night planner for the APF.")
    parser.add_argument("--date", required=True, help="local date the night starts, YYYY-MM-DD")
    parser.add_argument("--dir", default=".", help="directory with googledex.dat, rank_table, time_left.csv")
    parser.add_argument("--out", default=None, help="plan CSV to write (default night_plan_<date>.csv)")
    parser.add_argument("--time_limit", type=float, default=60.0, help="solver time limit, seconds")
    args = parser.parse_args()

    star_table, rank_table, time_left = load_tables(os.path.expanduser(args.dir))
    stars = ParseUCOSched.gen_stars(star_table)
    start, end, faint_start, faint_end = night_window(args.date)
    night_hours = (end - start).total_seconds() / 3600.0
    hour_table = hour_budgets(rank_table, time_left, night_hours)

    t0 = time.time()
    tgt, slot, weight, slot_times, nslots_needed, durations = build_candidates(
        star_table, stars, rank_table, hour_table, start, end, faint_start, faint_end)
    t1 = time.time()
    chosen, over, res = solve(tgt, slot, weight, len(slot_times), nslots_needed, durations,
                              star_table, hour_table, time_limit=args.time_limit)
    t2 = time.time()

    print("Night %s: %s to %s UT (%.2f h), %d slots of %d min" %
          (args.date, start.strftime("%m-%d %H:%M"), end.strftime("%m-%d %H:%M"),
           night_hours, len(slot_times), SLOT_MIN))
    print("%d targets, %d plannable variables over %d targets; built in %.1f s" %
          (len(star_table), len(tgt), len(np.unique(tgt)), t1 - t0))
    print("HiGHS: %s; solve %.1f s; objective %.1f; gap %s" %
          (res.message, t2 - t1, -res.fun if res.fun is not None else float('nan'),
           getattr(res, 'mip_gap', 'n/a')))

    order = chosen[np.argsort(slot[chosen])]
    plan = Table(names=['start_ut', 'start_local', 'name', 'sheetn', 'minutes', 'score'],
                 dtype=[str, str, str, str, float, float])
    for j in order:
        i = tgt[j]
        t = slot_times[slot[j]]
        local = t.replace(tzinfo=datetime.timezone.utc).astimezone(SITE_TZ)
        plan.add_row([t.strftime("%H:%M"), local.strftime("%H:%M"), star_table['name'][i],
                      star_table['sheetn'][i], durations[i] / 60.0, weight[j]])
    plan['minutes'].format = '.1f'
    plan['score'].format = '.1f'
    plan.pprint(max_lines=-1, max_width=-1)

    used = sum(durations[tgt[j]] for j in chosen) / 3600.0
    print("\nPlanned %.2f h of %.2f h (%.0f%%), %d observations" %
          (used, night_hours, 100 * used / night_hours, len(chosen)))
    print("%-14s %6s %8s %8s %8s" % ("program", "rank", "budget", "planned", "over"))
    for k, p in enumerate(hour_table['sheetn']):
        hrs = sum(durations[tgt[j]] for j in chosen if star_table['sheetn'][tgt[j]] == p) / 3600.0
        rank = rank_table['rank'][rank_table['sheetn'] == p][0]
        print("%-14s %6d %8.2f %8.2f %8.2f" % (p, rank, hour_table['tot'][k], hrs, over[k]))

    out = args.out or "night_plan_%s.csv" % args.date
    plan.write(out, format='csv', overwrite=True)
    print("\nWrote %s" % out)


if __name__ == "__main__":
    main()
