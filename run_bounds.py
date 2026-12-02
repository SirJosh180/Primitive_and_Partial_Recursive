"""E1: measured work of the exact DPs versus the primitive recursive step bounds of Section 5.
hk = Held-Karp recursion (reachable (S,i) states, bound n*2^n); label = label-setting DP with dominance, completion
bounds and A* order; label_nodom = no dominance; label_plain = no dominance, no bounds (bound floor(e*n!) labels).
Usage: python3 run_bounds.py <rtdop-binary>
"""
import subprocess, sys, os, csv, io
HERE = os.path.dirname(os.path.abspath(__file__))
B = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, 'rtdop')
DP = os.path.join(HERE, 'data')
TD = '0,120,240,360,540,720:0.65,0.85,0.75,0.85,0.60,0.90'
CASES = [('c101', DP + '/solomon/c101.txt', 'toptw', []), ('r101', DP + '/solomon/r101.txt', 'toptw', []),
         ('rc101', DP + '/solomon/rc101.txt', 'toptw', []),
         ('bat_TD', DP + '/batangas/instances/bat_heritage_Lipa_Sat_12h.txt', 'matrix', ['--td', TD]),
         ('bat_static', DP + '/batangas/instances/bat_heritage_Lipa_Sat_12h.txt', 'matrix', [])]
rows = []
for tag, path, fmt, extra in CASES:
    for n in range(6, 19, 2):
        algs = 'hk,label,label_nodom' + (',label_plain' if n <= 12 else '')
        out = subprocess.run([B, path, fmt, algs, '--n', str(n), '--tl', '60'] + extra, capture_output=True, text=True).stdout
        for r in csv.reader(io.StringIO(out)): rows.append([tag] + r[:9])
        print(tag, n, flush=True)
with open(os.path.join(HERE, 'results/e1_bounds.csv'), 'w', newline='') as fh:
    w = csv.writer(fh); w.writerow(['case', 'instance', 'alg', 'n', 'profit', 'ub', 'seconds', 'labels', 'status', 'check_ok']); w.writerows(rows)
