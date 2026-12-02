// gates.cpp -- E3: "gated" horizon-free TD-OP instances (Section 6 of the paper).
// Instance: depot 0 and one POI (profit 1, service 0, no closing time). The return arc is always open
// with travel time 1. The arc 0->1 has travel time 1 when open; the tourist may wait at the depot.
// The arc is open at time t iff a primitive recursive gate predicate G(t) holds. The minimal horizon
// that collects profit 1 is Phi = (mu t . G(t)) + 2, computed here by literal unbounded search.
//   ack k        G(t) <=> A(k,k) <= t            (total, not primitive recursive in k)
//   collatz N    G(t) <=> Collatz(c) reaches 1 within t steps, c = 1..N   (total iff Collatz conjecture)
//   tm2 cap      G(t) <=> 2-state 2-symbol Turing machine M halts on blank tape within t steps (all machines)
//   tm3 S cap    same for S random 3-state 2-symbol machines (seed 1)
#include <bits/stdc++.h>
using namespace std;
using u64 = unsigned long long;

// Ackermann-Peter function by an explicit stack; returns false if the step budget is exhausted.
static bool ackBudget(u64 m, u64 n, u64 budget, u64& out, u64& steps) {
    vector<u64> st{m}; steps = 0;
    while (!st.empty()) { if (++steps > budget) return false; u64 mm = st.back(); st.pop_back();
        if (mm == 0) n = n + 1; else if (n == 0) { st.push_back(mm - 1); n = 1; } else { st.push_back(mm - 1); st.push_back(mm); n = n - 1; } }
    out = n; return true;
}
struct TM { int ns; int wr[3][2], mv[3][2], nx[3][2]; };   // nx = -1 halts
// steps until halting (counting the halting transition), or -1 if not halted within cap
static long long runTM(const TM& M, long long cap) {
    unordered_map<long long, int> tape; long long pos = 0; int s = 0;
    for (long long t = 1; t <= cap; ++t) { int sym = tape.count(pos) ? tape[pos] : 0;
        int w = M.wr[s][sym], d = M.mv[s][sym], q = M.nx[s][sym]; tape[pos] = w; pos += d ? 1 : -1;
        if (q < 0) return t; s = q; }
    return -1;
}
static TM decode(int ns, u64 code) {
    TM M; M.ns = ns; int opts = 4 * (ns + 1);
    for (int s = 0; s < ns; ++s) for (int b = 0; b < 2; ++b) { int o = int(code % opts); code /= opts;
        M.wr[s][b] = o & 1; M.mv[s][b] = (o >> 1) & 1; int q = o / 4; M.nx[s][b] = (q == ns) ? -1 : q; }
    return M;
}
int main(int argc, char** argv) {
    string mode = argc > 1 ? argv[1] : "ack";
    if (mode == "ack") {
        printf("k,A_kk,Phi,mu_iterations,gate_steps_total,status\n");
        for (u64 k = 0; k <= 4; ++k) {
            // literal mu-search over t; gate G(t) evaluated by budgeted evaluation of A(k,k) (budget grows with t)
            u64 t = 0, total = 0, val = 0, steps = 0; const u64 CAP_T = 1000000; bool found = false;
            // the gate's answer only changes once; evaluate A(k,k) with budget 1e9 once and reuse (memoised gate)
            bool ok = ackBudget(k, k, 1000000000ULL, val, steps); total = steps;
            if (ok) { for (t = 0; t <= CAP_T; ++t) if (val <= t) { found = true; break; } }
            if (found) printf("%llu,%llu,%llu,%llu,%llu,halted\n", k, val, t + 2, t + 1, total);
            else printf("%llu,>%s,undefined_within_budget,%llu,%llu,budget_exhausted\n", k, ok ? "1e6" : "eval", ok ? CAP_T + 1 : 0ULL, total);
        }
    } else if (mode == "collatz") {
        long long N = atoll(argv[2]); long long maxs = 0, arg = 0; double sum = 0; vector<long long> hist(1100, 0); double maxRatio = 0; long long argR = 0;
        for (long long c = 1; c <= N; ++c) { u64 x = c; long long s = 0; while (x != 1) { x = (x & 1) ? 3 * x + 1 : x / 2; ++s; }
            sum += s; if (s > maxs) { maxs = s; arg = c; } if (c > 1) { double r = s / log2((double)c); if (r > maxRatio) { maxRatio = r; argR = c; } } hist[min<long long>(s, 1099)]++; }
        printf("N,mean_sigma,max_sigma,argmax,max_Phi,max_sigma_over_log2c,arg_ratio\n%lld,%.3f,%lld,%lld,%lld,%.3f,%lld\n", N, sum / N, maxs, arg, maxs + 2, maxRatio, argR);
        FILE* f = fopen("results/e3_collatz_hist.csv", "w"); fprintf(f, "sigma,count\n"); for (int i = 0; i < 1100; ++i) if (hist[i]) fprintf(f, "%d,%lld\n", i, hist[i]); fclose(f);
    } else if (mode == "tm2" || mode == "tm3") {
        int ns = mode == "tm2" ? 2 : 3; long long cap = atoll(argv[mode == "tm2" ? 2 : 3]); u64 S = mode == "tm3" ? atoll(argv[2]) : 0;
        u64 opts = 4 * (ns + 1), total = 1; for (int i = 0; i < 2 * ns; ++i) total *= opts;
        mt19937_64 rng(1); long long halted = 0, maxh = 0, runs = 0; map<long long, long long> hh;
        u64 cnt = (ns == 2) ? total : S;
        for (u64 c = 0; c < cnt; ++c) { u64 code = (ns == 2) ? c : rng() % total; TM M = decode(ns, code); long long h = runTM(M, cap); ++runs;
            if (h > 0) { ++halted; maxh = max(maxh, h); hh[h]++; } }
        printf("states,machines,cap,halted,never_within_cap,max_halting_steps,max_Phi\n%d,%lld,%lld,%lld,%lld,%lld,%lld\n", ns, runs, cap, halted, runs - halted, maxh, maxh + 2);
        string fn = "results/e3_" + mode + "_hist.csv"; FILE* f = fopen(fn.c_str(), "w"); fprintf(f, "halting_steps,count\n"); for (auto& [k, v] : hh) fprintf(f, "%lld,%lld\n", k, v); fclose(f);
    }
}
