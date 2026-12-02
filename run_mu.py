"""E2b: Algorithm 1 (certified bisection on [0, Tbar]) versus Algorithm 2 (uncertified galloping mu-search)
on the 30 Batangas base instances, at minute resolution, for targets P = ceil(q * OPT(Tbar)), q in {0.5, 0.75, 1.0},
and the unattainable target OPT(Tbar) + 1 (Algorithm 2 is stopped after the horizon exceeds 2^14 minutes).
Usage: python3 run_mu.py <rtdop-binary>
"""
import sys, os, glob, csv, math
from multiprocessing import Pool
import run_horizon as H
CAP = 2 ** 14

def work(path):
    base = os.path.basename(path).replace('_12h.txt', '')
    tb = int(math.ceil(H.tbar(path))); memo = {}
    # Oracle values: exact DP evaluations from E2 (results/parts_e2) are reused; between two evaluated horizons
    # with equal optimum the value is implied by monotonicity (Lemma lem:mono); above Tbar it equals OPT(Tbar)
    # by Theorem thm:elim (checked by the E2 probes). Any other horizon is evaluated by the exact DP.
    known = {}
    for r in csv.reader(open(os.path.join(H.PARTS, base + '.csv'))):
        known[int(float(r[2]))] = int(float(r[4]))
    dp_calls = [0]
    def opt(T):
        if T < 0: return -1
        T = min(T, tb)
        if T in known: return known[T]
        lo = max(k for k in known if k <= T); hi = min(k for k in known if k >= T)
        if known[lo] == known[hi]: return known[lo]
        if T not in memo: memo[T] = H.opt(path, T)[0]; dp_calls[0] += 1
        return memo[T]
    part = os.path.join(H.HERE, 'results/parts_mu', base + '.csv')
    if os.path.exists(part): return [r for r in csv.reader(open(part))]
    top = opt(tb); rows = []
    for q in (0.5, 0.75, 1.0, 'unatt'):
        P = top + 1 if q == 'unatt' else max(1, math.ceil(q * top))
        # Algorithm 1
        calls = set(); 
        def o1(T): calls.add(T); return opt(T)
        if o1(tb) < P: r1 = 'bot'
        else:
            lo, hi = -1, tb
            for _ in range(math.ceil(math.log2(tb + 1))):
                if hi - lo <= 1: break
                mid = (lo + hi) // 2
                if o1(mid) >= P: hi = mid
                else: lo = mid
            r1 = hi
        n1 = len(calls)
        # Algorithm 2
        calls2 = set()
        def o2(T): calls2.add(T); return opt(T)
        hi = 1; r2 = None
        while o2(hi) < P:
            hi *= 2
            if hi > CAP: r2 = 'no_termination_by_cap'; break
        if r2 is None:
            lo = hi // 2
            if hi == 1: lo = 0 if o2(0) < P else -1
            while hi - lo > 1:
                mid = (lo + hi) // 2
                if o2(mid) >= P: hi = mid
                else: lo = mid
            r2 = hi
        rows.append([base, tb, top, q, P, r1, n1, r2, len(calls2), dp_calls[0]])
    with open(part, 'w', newline='') as fh: csv.writer(fh).writerows(rows)
    print(base, flush=True); return rows

if __name__ == '__main__':
    files = sorted(glob.glob(os.path.join(H.INST, '*_12h.txt')))
    os.makedirs(os.path.join(H.HERE, 'results/parts_mu'), exist_ok=True)
    with Pool(4) as p: res = p.map(work, files)
    with open(os.path.join(H.HERE, 'results/e2_mu.csv'), 'w', newline='') as fh:
        w = csv.writer(fh); w.writerow(['base', 'Tbar', 'opt_Tbar', 'q', 'P', 'alg1_result', 'alg1_calls', 'alg2_result', 'alg2_calls', 'new_dp_evals_cum'])
        for r in res: w.writerows(r)
