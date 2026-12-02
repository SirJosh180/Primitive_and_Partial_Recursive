"""E2: horizon sweep and mu-search on the 30 Batangas base instances (persona x start x day).
For each base instance (the 12h file; the horizon is overridden with --T), compute
  Tbar = max_i(l_i + s_i) + max_i D_i0 / min speed factor   (Proposition: OPT(x,T) is constant for T >= Tbar)
and OPT(x,T) under time-dependent travel times for T on a 15-minute grid 0..ceil(Tbar), plus probes beyond Tbar.
Usage: python3 run_horizon.py <rtdop-binary>
"""
import subprocess, sys, os, glob, csv, io, math
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__))
B = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, 'rtdop')
INST = os.path.join(HERE, 'data', 'batangas', 'instances')
TD = '0,120,240,360,540,720:0.65,0.85,0.75,0.85,0.60,0.90'
MINF = 0.60
STEP = 15

def read(path):
    tok = open(path).read().split(); name, n, T = tok[0], int(tok[1]), float(tok[2]); k = 3; rows = []
    for i in range(n + 1): rows.append([float(v) for v in tok[k:k+5]]); k += 5
    D = [[float(tok[k + i*(n+1) + j]) for j in range(n+1)] for i in range(n+1)]
    return n, rows, D

def tbar(path):
    n, rows, D = read(path)
    last = max(rows[i][4] + rows[i][2] for i in range(1, n+1))
    back = max(D[i][0] for i in range(1, n+1)) / MINF
    return last + back

def opt(path, T):
    out = subprocess.run([B, path, 'matrix', 'ils,label_inc', '--td', TD, '--T', str(T), '--tl', '900'],
                         capture_output=True, text=True).stdout
    r = [x for x in csv.reader(io.StringIO(out)) if x[1] == 'label_inc'][0]
    return int(r[3]), int(float(r[4])), float(r[5]), int(r[6]), r[7]

PARTS = os.path.join(HERE, 'results/parts_e2')

def work(path):
    base = os.path.basename(path).replace('_12h.txt', '')
    part = os.path.join(PARTS, base + '.csv')
    if os.path.exists(part): return [r for r in csv.reader(open(part))]   # resume after interruptions
    tb = tbar(path); grid = list(range(0, int(math.ceil(tb / STEP)) * STEP + 1, STEP))
    probes = [round(tb + 60), round(tb + 240), round(2 * tb)]
    rows = []
    for T in grid + probes:
        P, ub, sec, lab, st = opt(path, T)
        rows.append([base, f'{tb:.2f}', T, 'grid' if T in grid else 'probe', P, ub, f'{sec:.4f}', lab, st])
    with open(part, 'w', newline='') as fh: csv.writer(fh).writerows(rows)
    print(base, flush=True); return rows

if __name__ == '__main__':
    files = sorted(glob.glob(os.path.join(INST, '*_12h.txt'))); os.makedirs(PARTS, exist_ok=True)
    with Pool(4) as p: res = p.map(work, files)
    with open(os.path.join(HERE, 'results/e2_horizon.csv'), 'w', newline='') as fh:
        w = csv.writer(fh); w.writerow(['base', 'Tbar', 'T', 'kind', 'opt', 'ub', 'seconds', 'labels', 'status'])
        for r in res: w.writerows(r)
