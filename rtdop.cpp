// rtdop.cpp -- (derived from tdoptw.cpp; hk now reports reachable states) Exact dynamic programming for the (time-dependent) orienteering problem with time windows.
// Author: J. C. Abella. Companion code of "Time-Dependent Orienteering with Time Windows for Personalized
// Tourist Itineraries: An Exact Dynamic Programming Approach with Dominance Pruning".
//
// Solvers:
//   hk      Held-Karp/Bellman DP over (S, i): earliest service-completion time, exact, n <= 22
//   label   label-setting DP over (i, U, t, P) with dominance (Feillet-style unreachable sets),
//           completion bounds from a state-space relaxation, time-ordered or best-first (A*) order,
//           optional cap K on the number of stops (K-restricted DP)
//   greedy  best-ratio insertion
//   grasp   randomized insertion + swap/fill local search
//   ils     iterated local search (insert / shake), after Vansteenwegen et al. (2009)
//
// Travel times: tau_ij(t) follows the Ichoua-Gendreau-Potvin (IGP) model: arc "length" D_ij is the free-flow
// travel time and the speed factor v(t) is piecewise constant, so arrival a solves  int_t^a v(u) du = D_ij.
// The model satisfies FIFO by construction. Static instances use v == 1.
#include <bits/stdc++.h>
using namespace std;
using Clock = chrono::steady_clock;
static double secSince(Clock::time_point t) { return chrono::duration<double>(Clock::now() - t).count(); }
static const double EPS = 1e-7;

// ---------------------------------------------------------------- bitset of up to 320 nodes
struct BS {
    static const int W = 5; uint64_t w[W];
    BS() { memset(w, 0, sizeof w); }
    void set(int i) { w[i >> 6] |= 1ULL << (i & 63); }
    bool test(int i) const { return w[i >> 6] >> (i & 63) & 1; }
    bool subsetOf(const BS& o) const { for (int k = 0; k < W; ++k) if (w[k] & ~o.w[k]) return false; return true; }
    BS operator|(const BS& o) const { BS r; for (int k = 0; k < W; ++k) r.w[k] = w[k] | o.w[k]; return r; }
};

// ---------------------------------------------------------------- instance
struct Instance {
    string name; int n = 0;              // customers 1..n, depot 0 (start and end)
    vector<double> x, y, svc, e, l; vector<int> prof;
    vector<vector<double>> D;            // free-flow travel time
    double T = 0;                        // depot closing time (return deadline)
    // speed profile: breakpoints bp[0]=0 < bp[1] < ... ; factor fac[k] on [bp[k], bp[k+1]); last extends to +inf
    vector<double> bp{0.0}, fac{1.0}, F{0.0};   // F = prefix integral of v at breakpoints
    bool td = false;
    void setProfile(const vector<double>& b, const vector<double>& f) {
        bp = b; fac = f; F.assign(bp.size(), 0.0);
        for (size_t k = 1; k < bp.size(); ++k) F[k] = F[k-1] + fac[k-1] * (bp[k] - bp[k-1]);
        td = false; for (double v : fac) if (fabs(v - 1.0) > 1e-12) td = true;
    }
    double Fint(double t) const {               // int_0^t v
        int k = int(upper_bound(bp.begin(), bp.end(), t) - bp.begin()) - 1; if (k < 0) k = 0;
        return F[k] + fac[k] * (t - bp[k]);
    }
    double Finv(double z) const {
        int k = int(upper_bound(F.begin(), F.end(), z) - F.begin()) - 1; if (k < 0) k = 0;
        while (k + 1 < (int)F.size() && F[k+1] <= z) ++k;
        return bp[k] + (z - F[k]) / fac[k];
    }
    double arrive(int i, int j, double t) const { return td ? Finv(Fint(t) + D[i][j]) : t + D[i][j]; }
};

static vector<double> splitD(const string& s) { vector<double> v; stringstream ss(s); string tok; while (getline(ss, tok, ',')) v.push_back(stod(tok)); return v; }

// Vansteenwegen/Montemanni TOPTW text format (Solomon/Cordeau based):
// line1: k v N t ; line2: depot-ish header ; then rows: i x y d S f a list... O C
static Instance readTOPTW(const string& path) {
    ifstream in(path); if (!in) { fprintf(stderr, "cannot open %s\n", path.c_str()); exit(1); }
    Instance I; I.name = path.substr(path.find_last_of('/') + 1);
    string line; getline(in, line); { stringstream ss(line); int k, v, N; ss >> k >> v >> N; I.n = N; }
    getline(in, line);
    vector<vector<double>> rows;
    while (getline(in, line)) { stringstream ss(line); vector<double> r; double z; while (ss >> z) r.push_back(z); if (r.size() >= 7) rows.push_back(r); }
    int N = I.n; rows.resize(N + 1);
    I.x.resize(N+1); I.y.resize(N+1); I.svc.resize(N+1); I.e.resize(N+1); I.l.resize(N+1); I.prof.resize(N+1);
    for (int i = 0; i <= N; ++i) { auto& r = rows[i]; I.x[i] = r[1]; I.y[i] = r[2]; I.svc[i] = r[3]; I.prof[i] = (int)llround(r[4]);
        I.e[i] = r[r.size()-2]; I.l[i] = r[r.size()-1]; }
    I.prof[0] = 0; I.svc[0] = 0; I.T = I.l[0];
    I.D.assign(N+1, vector<double>(N+1, 0));
    for (int i = 0; i <= N; ++i) for (int j = 0; j <= N; ++j) I.D[i][j] = hypot(I.x[i]-I.x[j], I.y[i]-I.y[j]);
    return I;
}
// Simple matrix format (Batangas case): line1: name n T ; n+1 rows: id profit service open close ; then (n+1)^2 free-flow times
static Instance readMatrix(const string& path) {
    ifstream in(path); if (!in) { fprintf(stderr, "cannot open %s\n", path.c_str()); exit(1); }
    Instance I; in >> I.name >> I.n >> I.T; int N = I.n;
    I.x.assign(N+1, 0); I.y.assign(N+1, 0); I.svc.resize(N+1); I.e.resize(N+1); I.l.resize(N+1); I.prof.resize(N+1);
    for (int i = 0; i <= N; ++i) { int id; in >> id >> I.prof[i] >> I.svc[i] >> I.e[i] >> I.l[i]; }
    I.D.assign(N+1, vector<double>(N+1));
    for (int i = 0; i <= N; ++i) for (int j = 0; j <= N; ++j) in >> I.D[i][j];
    I.prof[0] = 0; I.svc[0] = 0;
    return I;
}
// restrict to the first m customers (scaling experiments)
static Instance prefix(const Instance& I, int m) {
    Instance J = I; J.n = m;
    auto cut = [&](auto& v) { v.resize(m + 1); };
    cut(J.x); cut(J.y); cut(J.svc); cut(J.e); cut(J.l); cut(J.prof);
    J.D.resize(m+1); for (auto& r : J.D) r.resize(m+1);
    J.name = I.name + "_n" + to_string(m); return J;
}

// ---------------------------------------------------------------- route evaluation
struct Eval { bool ok; double end; int profit; };
static Eval evalRoute(const Instance& I, const vector<int>& r) {
    double t = 0; int prev = 0, P = 0;
    for (int j : r) { double a = I.arrive(prev, j, t); double b = max(a, I.e[j]); if (b > I.l[j] + EPS) return {false, 0, 0}; t = b + I.svc[j]; P += I.prof[j]; prev = j; }
    double a = I.arrive(prev, 0, t); if (a > I.T + EPS) return {false, 0, 0};
    return {true, a, P};
}
struct Sol { vector<int> route; int profit = 0; double seconds = 0; bool optimal = false; double ub = 0; long long labels = 0; string status; };

// ---------------------------------------------------------------- Held-Karp / Bellman DP
static Sol heldKarp(const Instance& I) {
    auto t0 = Clock::now(); int n = I.n; Sol s; if (n > 21) { s.status = "too_large"; return s; }
    size_t NS = size_t(1) << n; const double INF = 1e300;
    vector<double> f(NS * n, INF);             // f[S][i] earliest completion at customer i (i in S), visiting exactly S
    vector<int> P(NS, 0);
    for (size_t S = 1; S < NS; ++S) { int b = __builtin_ctzll(S); P[S] = P[S & (S-1)] + I.prof[b+1]; }
    auto ret = [&](int i, double t) { return I.arrive(i, 0, t) <= I.T + EPS; };
    for (int i = 0; i < n; ++i) { double a = max(I.arrive(0, i+1, 0), I.e[i+1]); if (a <= I.l[i+1] + EPS && ret(i+1, a + I.svc[i+1])) f[(size_t(1) << i) * n + i] = a + I.svc[i+1]; }
    int best = 0; size_t bestS = 0; int bestI = -1;
    for (size_t S = 1; S < NS; ++S) for (int i = 0; i < n; ++i) {
        double t = f[S * n + i]; if (t >= INF) continue;
        if (P[S] > best) { best = P[S]; bestS = S; bestI = i; }
        for (int j = 0; j < n; ++j) { if (S >> j & 1) continue;
            double a = max(I.arrive(i+1, j+1, t), I.e[j+1]); if (a > I.l[j+1] + EPS) continue;
            double c = a + I.svc[j+1]; if (!ret(j+1, c)) continue;
            double& g = f[(S | (size_t(1) << j)) * n + j]; if (c < g) g = c; }
    }
    // reconstruct
    vector<int> rev; size_t S = bestS; int i = bestI;
    while (i >= 0) { rev.push_back(i+1); size_t S2 = S & ~(size_t(1) << i); if (!S2) break; int pi = -1;
        for (int k = 0; k < n && pi < 0; ++k) if (S2 >> k & 1) { double t = f[S2*n+k]; if (t >= INF) continue;
            double a = max(I.arrive(k+1, i+1, t), I.e[i+1]); if (fabs(a + I.svc[i+1] - f[S*n+i]) < 1e-9) pi = k; }
        S = S2; i = pi; }
    s.route.assign(rev.rbegin(), rev.rend()); s.profit = best; s.optimal = true; s.ub = best; s.seconds = secSince(t0);
    long long reach = 0; for (size_t q = 0; q < NS * n; ++q) if (f[q] < INF) ++reach;
    s.labels = reach; s.status = "optimal"; return s;   // labels = reachable (S,i) states
}

// ---------------------------------------------------------------- completion bound (state-space relaxation)
// g[j][k] >= max profit collectable after completing service at j at any time t >= k*dt, along a (possibly
// non-elementary) path that respects windows and the return deadline. Built backwards in k. Valid because of
// FIFO: departing at k*dt <= t never arrives later, and every step strictly advances the bucket index.
struct Bound {
    // g1/s1: best relaxed completion value and its first successor; g2: best value whose first successor
    // differs from s1 (2-cycle elimination, Christofides-Mingozzi-Toth style).
    double dt = 1; int K = 0, n = 0; vector<int> g1, g2, s1; bool on = false;
    vector<double> w; vector<int> byRatio; double maxfac = 1;   // fractional-knapsack data
    int& G1(int j, int k) { return g1[size_t(j) * (K + 1) + k]; }
    int& G2(int j, int k) { return g2[size_t(j) * (K + 1) + k]; }
    int& S1(int j, int k) { return s1[size_t(j) * (K + 1) + k]; }
    int G1c(int j, int k) const { return g1[size_t(j) * (K + 1) + k]; }
    void build(const Instance& I) {
        n = I.n; double step = 1e18; maxfac = *max_element(I.fac.begin(), I.fac.end());
        for (int i = 0; i <= n; ++i) for (int j = 1; j <= n; ++j) if (i != j) step = min(step, I.D[i][j] / maxfac + I.svc[j]);
        dt = min(step, I.T / 4000.0); if (dt <= 0) dt = 1e-3;
        K = int(ceil(I.T / dt)) + 2; size_t sz = size_t(n + 1) * (K + 1);
        g1.assign(sz, INT_MIN / 2); g2.assign(sz, INT_MIN / 2); s1.assign(sz, -1); on = true;
        for (int k = K; k >= 0; --k) {
            double t = k * dt;
            for (int j = 0; j <= n; ++j) {
                if (I.arrive(j, 0, t) > I.T + EPS) continue;
                int b1 = 0, b2 = 0, m1 = -1;   // returning directly (value 0) is "successor -1"
                for (int m = 1; m <= n; ++m) { if (m == j) continue;
                    double a = max(I.arrive(j, m, t), I.e[m]); if (a > I.l[m] + EPS) continue;
                    double c = a + I.svc[m]; int km = int(floor(c / dt + 1e-9)); if (km <= k) km = k + 1;
                    if (km > K) continue; int v = (S1(m, km) == j) ? G2(m, km) : G1(m, km); if (v < 0) continue;
                    v += I.prof[m];
                    if (v > b1) { if (m1 != m) b2 = b1; b1 = v; m1 = m; } else if (m != m1 && v > b2) b2 = v; }
                G1(j, k) = b1; G2(j, k) = b2; S1(j, k) = m1;
            }
        }
        // knapsack weights: service + cheapest possible incoming travel time
        w.assign(n + 1, 0); for (int m = 1; m <= n; ++m) { double mn = 1e18; for (int i = 0; i <= n; ++i) if (i != m) mn = min(mn, I.D[i][m] / maxfac); w[m] = I.svc[m] + mn; }
        byRatio.resize(n); iota(byRatio.begin(), byRatio.end(), 1);
        sort(byRatio.begin(), byRatio.end(), [&](int a, int b) { return I.prof[a] * w[b] > I.prof[b] * w[a]; });
    }
    int at(int j, double t) const { int k = int(floor(t / dt + 1e-9)); if (k > K) return 0; return max(0, G1c(j, k)); }
    // if the relaxed best path starts with a node already in U, the best admissible one is bounded by g2
    int at(int j, double t, const BS& U) const { int k = int(floor(t / dt + 1e-9)); if (k > K) return 0;
        size_t q = size_t(j) * (K + 1) + k; int m = s1[q]; return max(0, (m >= 1 && U.test(m)) ? g2[q] : g1[q]); }
    // fractional knapsack over the nodes not in U whose window is still open; capacity = remaining horizon
    int knap(const Instance& I, const BS& U, double t) const {
        double cap = I.T - t, val = 0;
        for (int m : byRatio) { if (U.test(m) || I.l[m] + EPS < t) continue;
            if (w[m] <= cap) { cap -= w[m]; val += I.prof[m]; } else { val += I.prof[m] * cap / w[m]; break; } }
        return int(floor(val + 1e-9));
    }
};

// ---------------------------------------------------------------- label-setting DP
struct Label { int node; int cnt; double t; int P; BS U; int pred; bool dead; int ub; };
struct LabelOpts { bool dominance = true, bound = true, astar = true; int maxStops = INT_MAX; double timeLimit = 600; long long maxLabels = 30000000; int incumbent = 0; vector<int> forbid; };

static Sol labelDP(const Instance& I, const LabelOpts& o, const Bound* B) {
    auto t0 = Clock::now(); int n = I.n; Sol s; s.profit = o.incumbent;
    vector<Label> L; L.reserve(1 << 20);
    vector<vector<int>> atNode(n + 1);
    vector<int> order(n); iota(order.begin(), order.end(), 1);
    sort(order.begin(), order.end(), [&](int a, int b) { return I.prof[a] > I.prof[b]; });
    BS forb; for (int f : o.forbid) forb.set(f);
    const bool capped = o.maxStops < INT_MAX;
    auto restUB = [&](const BS& U, int cnt) {   // sum of the best (maxStops-cnt) profits not in U
        int r = capped ? o.maxStops - cnt : INT_MAX, sum = 0; for (int j : order) { if (r <= 0) break; if (!U.test(j)) { sum += I.prof[j]; --r; } } return sum; };
    // priority: astar -> max (P+ub), tie min t ; time -> min t
    auto cmp = [&](int a, int b) {
        if (o.astar) { int fa = L[a].P + L[a].ub, fb = L[b].P + L[b].ub; if (fa != fb) return fa < fb; return L[a].t > L[b].t; }
        return L[a].t > L[b].t; };
    priority_queue<int, vector<int>, decltype(cmp)> pq(cmp);
    Label root{0, 0, 0.0, 0, forb, -1, false, 0}; root.U.set(0);
    root.ub = min(B && o.bound ? B->at(0, 0) : INT_MAX / 4, restUB(root.U, 0));
    L.push_back(root); pq.push(0); int bestLabel = -1; long long created = 1, dominated = 0, pruned = 0;
    bool aborted = false; int openUB = 0;
    vector<pair<int,double>> ext; ext.reserve(n);
    while (!pq.empty()) {
        int id = pq.top(); pq.pop();
        if (L[id].dead) continue;
        if (L[id].P + L[id].ub <= s.profit) { if (o.astar) break; ++pruned; continue; }
        if ((created & 1023) == 0 && (secSince(t0) > o.timeLimit || created > o.maxLabels)) { aborted = true; openUB = L[id].P + L[id].ub; pq.push(id); break; }
        Label cur = L[id];
        if (cur.cnt >= o.maxStops) continue;
        ext.clear(); BS Unew = cur.U;
        for (int j = 1; j <= n; ++j) { if (cur.U.test(j)) continue;
            double a = max(I.arrive(cur.node, j, cur.t), I.e[j]);
            if (a > I.l[j] + EPS) { Unew.set(j); continue; }
            double c = a + I.svc[j];
            if (I.arrive(j, 0, c) > I.T + EPS) { Unew.set(j); continue; }
            ext.push_back({j, c}); }
        for (auto [j, c] : ext) {
            Label nl{j, cur.cnt + 1, c, cur.P + I.prof[j], Unew, id, false, 0}; nl.U.set(j);
            int ub1 = restUB(nl.U, nl.cnt); int ub2 = (B && o.bound) ? min(B->at(j, c, nl.U), B->knap(I, nl.U, c)) : INT_MAX / 4;
            nl.ub = o.bound ? min(ub1, ub2) : ub1;
            if (nl.P > s.profit) { s.profit = nl.P; bestLabel = (int)L.size(); }
            if (nl.P + nl.ub <= s.profit && !(bestLabel == (int)L.size())) { ++pruned; continue; }
            if (o.dominance) {
                bool dom = false; auto& V = atNode[j];
                for (size_t q = 0; q < V.size(); ) { Label& m = L[V[q]];
                    if (m.dead) { V[q] = V.back(); V.pop_back(); continue; }
                    if (m.t <= nl.t + EPS && m.P >= nl.P && (!capped || m.cnt <= nl.cnt) && m.U.subsetOf(nl.U)) { dom = true; break; }
                    if (nl.t <= m.t + EPS && nl.P >= m.P && (!capped || nl.cnt <= m.cnt) && nl.U.subsetOf(m.U)) { m.dead = true; ++dominated; V[q] = V.back(); V.pop_back(); continue; }
                    ++q; }
                if (dom) { ++dominated; if (bestLabel == (int)L.size()) { L.push_back(nl); L.back().dead = true; } continue; }
                V.push_back((int)L.size());
            }
            L.push_back(nl); pq.push((int)L.size() - 1); ++created;
            if (nl.ub == 0) L.back().dead = true;   // nothing more to gain: no need to extend
        }
    }
    s.labels = created; s.seconds = secSince(t0);
    if (bestLabel >= 0) { vector<int> rev; for (int q = bestLabel; q > 0; q = L[q].pred) rev.push_back(L[q].node); s.route.assign(rev.rbegin(), rev.rend()); }
    if (aborted) { int ub = openUB; while (!pq.empty()) { int q = pq.top(); pq.pop(); if (!L[q].dead) ub = max(ub, L[q].P + L[q].ub); if (o.astar) break; }
        s.ub = max(ub, s.profit); s.optimal = (s.ub <= s.profit); s.status = s.optimal ? "optimal" : "limit"; }
    else { s.ub = s.profit; s.optimal = true; s.status = "optimal"; }
    (void)dominated; (void)pruned; return s;
}

// ---------------------------------------------------------------- heuristics
static mt19937_64 RNG(12345);
struct Ins { int j, pos; double ratio; };
static vector<Ins> insertions(const Instance& I, const vector<int>& r, const vector<char>& in) {
    vector<Ins> v; double end0 = evalRoute(I, r).end;
    for (int j = 1; j <= I.n; ++j) { if (in[j]) continue; double bestShift = 1e18; int bp = -1;
        for (size_t p = 0; p <= r.size(); ++p) { vector<int> r2 = r; r2.insert(r2.begin() + p, j); Eval e = evalRoute(I, r2);
            if (e.ok && e.end - end0 < bestShift) { bestShift = e.end - end0; bp = (int)p; } }
        if (bp >= 0) v.push_back({j, bp, double(I.prof[j]) * I.prof[j] / (bestShift + 1.0)}); }
    return v;
}
static void fill(const Instance& I, vector<int>& r, vector<char>& in, double alpha) {
    for (;;) { auto v = insertions(I, r, in); if (v.empty()) return;
        sort(v.begin(), v.end(), [](const Ins& a, const Ins& b) { return a.ratio > b.ratio; });
        size_t pick = 0;
        if (alpha > 0) { double thr = v[0].ratio - alpha * (v[0].ratio - v.back().ratio); size_t c = 0; while (c < v.size() && v[c].ratio >= thr) ++c; pick = RNG() % max<size_t>(1, c); }
        r.insert(r.begin() + v[pick].pos, v[pick].j); in[v[pick].j] = 1; }
}
static Sol greedy(const Instance& I) { auto t0 = Clock::now(); vector<int> r; vector<char> in(I.n + 1, 0); fill(I, r, in, 0);
    Sol s; s.route = r; s.profit = evalRoute(I, r).profit; s.seconds = secSince(t0); s.status = "heuristic"; return s; }
static bool swapImprove(const Instance& I, vector<int>& r, vector<char>& in) {   // replace a visit by an unvisited of higher profit
    for (size_t p = 0; p < r.size(); ++p) for (int j = 1; j <= I.n; ++j) { if (in[j] || I.prof[j] <= I.prof[r[p]]) continue;
        for (size_t q = 0; q < r.size(); ++q) { vector<int> r2 = r; r2.erase(r2.begin() + p); r2.insert(r2.begin() + q, j);
            if (evalRoute(I, r2).ok) { in[r[p]] = 0; in[j] = 1; r = r2; return true; } } }
    return false;
}
static Sol grasp(const Instance& I, int iters, double alpha) {
    auto t0 = Clock::now(); Sol best; best.status = "heuristic";
    for (int it = 0; it < iters; ++it) { vector<int> r; vector<char> in(I.n + 1, 0); fill(I, r, in, alpha);
        while (swapImprove(I, r, in)) fill(I, r, in, 0);
        int P = evalRoute(I, r).profit; if (P > best.profit) { best.profit = P; best.route = r; } }
    best.seconds = secSince(t0); return best;
}
static Sol ils(const Instance& I, int maxNoImp) {
    auto t0 = Clock::now(); Sol best; best.status = "heuristic";
    vector<int> r; vector<char> in(I.n + 1, 0); int S = 0, R = 1, noImp = 0;
    while (noImp < maxNoImp) {
        fill(I, r, in, 0);
        int P = evalRoute(I, r).profit;
        if (P > best.profit) { best.profit = P; best.route = r; R = 1; noImp = 0; } else ++noImp;
        if (r.empty()) break;
        // shake: remove R consecutive visits starting at S
        if (S >= (int)r.size()) S = S % (int)r.size();
        for (int k = 0; k < R && S < (int)r.size(); ++k) { in[r[S]] = 0; r.erase(r.begin() + S); }
        S += R; R += 1; if (!r.empty()) S %= max<int>(1, r.size()); else S = 0;
        if (R > max<int>(1, (int)best.route.size() / 2)) R = 1;
        // re-time is implicit: evalRoute recomputes the schedule
    }
    best.seconds = secSince(t0); return best;
}

// ---------------------------------------------------------------- CLI
static void printSol(const Instance& I, const string& alg, const Sol& s) {
    Eval e = evalRoute(I, s.route);
    printf("%s,%s,%d,%d,%d,%.6f,%lld,%s,%d,%d,\"", I.name.c_str(), alg.c_str(), I.n, s.profit, int(s.ub), s.seconds, s.labels, s.status.c_str(), e.ok ? 1 : 0, e.profit);
    for (size_t k = 0; k < s.route.size(); ++k) printf("%s%d", k ? " " : "", s.route[k]);
    printf("\"\n"); fflush(stdout);
    if (!e.ok || e.profit != s.profit) fprintf(stderr, "WARNING %s %s: route check failed (ok=%d P=%d vs %d)\n", I.name.c_str(), alg.c_str(), e.ok, e.profit, s.profit);
}

int main(int argc, char** argv) {
    // usage: tdoptw <instance> <fmt toptw|matrix> <algs comma> [--td bp1,bp2,..:f1,f2,..] [--n m] [--tl s] [--K k] [--forbid a,b] [--T tmax] [--header]
    if (argc < 4) { fprintf(stderr, "usage\n"); return 1; }
    string path = argv[1], fmt = argv[2], algs = argv[3]; double tl = 600; int K = INT_MAX, m = -1; string td; vector<int> forbid; double Tover = -1; bool header = false; string routeArg; int boostNode = -1, boostVal = 0;
    for (int a = 4; a < argc; ++a) { string s = argv[a];
        if (s == "--td") td = argv[++a]; else if (s == "--tl") tl = atof(argv[++a]); else if (s == "--K") K = atoi(argv[++a]);
        else if (s == "--n") m = atoi(argv[++a]); else if (s == "--forbid") { for (double v : splitD(argv[++a])) forbid.push_back(int(v)); }
        else if (s == "--boost") { auto v = splitD(argv[++a]); boostNode = int(v[0]); boostVal = int(v[1]); }
        else if (s == "--route") routeArg = argv[++a]; else if (s == "--T") Tover = atof(argv[++a]); else if (s == "--header") header = true; }
    Instance I = fmt == "toptw" ? readTOPTW(path) : readMatrix(path);
    if (m > 0 && m < I.n) I = prefix(I, m);
    if (Tover >= 0) { I.T = Tover; I.l[0] = Tover; }
    if (boostNode > 0) { I.prof[boostNode] += boostVal; I.name += "_boost" + to_string(boostNode); }   // forces the node in (explanations)
    if (!td.empty()) { auto c = td.find(':'); vector<double> b = splitD(td.substr(0, c)), f = splitD(td.substr(c + 1)); I.setProfile(b, f); I.name += "_td"; }
    if (header) printf("instance,alg,n,profit,ub,seconds,labels,status,check_ok,check_profit,route\n");
    Bound B; bool needB = false; { stringstream ss(algs); string a; while (getline(ss, a, ',')) if (a.rfind("label", 0) == 0 || a.rfind("ksdp", 0) == 0) needB = true; }
    double tb = 0; if (needB) { auto t0 = Clock::now(); B.build(I); tb = secSince(t0); }
    int inc = 0; Sol ilsSol; bool haveILS = false;
    stringstream ss(algs); string a;
    while (getline(ss, a, ',')) {
        LabelOpts o; o.timeLimit = tl; o.forbid = forbid;
        if (a == "hk") printSol(I, a, heldKarp(I));
        else if (a == "greedy") printSol(I, a, greedy(I));
        else if (a == "grasp") { RNG.seed(12345); printSol(I, a, grasp(I, 50, 0.3)); }
        else if (a == "ils") { RNG.seed(12345); ilsSol = ils(I, 150); haveILS = true; inc = ilsSol.profit; printSol(I, a, ilsSol); }
        else if (a == "label") { o.incumbent = 0; Sol s = labelDP(I, o, &B); s.seconds += tb; printSol(I, a, s); }         // A*, dominance, bound
        else if (a == "label_inc") { o.incumbent = haveILS ? max(0, inc - 1) : 0; Sol s = labelDP(I, o, &B); s.seconds += tb; if (haveILS && s.profit <= ilsSol.profit) { s.profit = ilsSol.profit; s.route = ilsSol.route; s.ub = max<double>(s.ub, s.profit); if (s.ub <= s.profit) { s.optimal = true; s.status = "optimal"; } } printSol(I, a, s); }
        else if (a == "label_time") { o.astar = false; Sol s = labelDP(I, o, &B); s.seconds += tb; printSol(I, a, s); }
        else if (a == "label_nobound") { o.bound = false; o.astar = false; Sol s = labelDP(I, o, nullptr); printSol(I, a, s); }
        else if (a == "label_nodom") { o.dominance = false; Sol s = labelDP(I, o, &B); s.seconds += tb; printSol(I, a, s); }
        else if (a == "label_plain") { o.dominance = false; o.bound = false; o.astar = false; Sol s = labelDP(I, o, nullptr); printSol(I, a, s); }
        else if (a == "ksdp") { o.maxStops = K; Sol s = labelDP(I, o, &B); s.seconds += tb; printSol(I, "ksdp" + to_string(K), s); }
        else if (a == "evalroute") { // evaluate a given route under this instance's travel times; repair by dropping infeasible stops
            vector<int> r; { stringstream rs(routeArg); int v; while (rs >> v) r.push_back(v); }
            Eval e0 = evalRoute(I, r); int dropped = 0;
            while (!evalRoute(I, r).ok && !r.empty()) {   // drop the first stop whose window or the deadline is violated
                double t = 0; int prev = 0; size_t bad = r.size() - 1;
                for (size_t k = 0; k < r.size(); ++k) { double aa = max(I.arrive(prev, r[k], t), I.e[r[k]]); if (aa > I.l[r[k]] + EPS) { bad = k; break; } t = aa + I.svc[r[k]]; prev = r[k]; }
                r.erase(r.begin() + bad); ++dropped; }
            Sol s; s.route = r; s.profit = evalRoute(I, r).profit; s.status = string(e0.ok ? "feasible" : "infeasible") + "_drop" + to_string(dropped); printSol(I, "static_plan", s); }
        else if (a == "dump") { // dump instance with TD-evaluated nothing; used by the ILP script
            printf("n %d T %.6f\n", I.n, I.T); for (int i = 0; i <= I.n; ++i) printf("%d %d %.6f %.6f %.6f\n", i, I.prof[i], I.svc[i], I.e[i], I.l[i]); }
        else fprintf(stderr, "unknown alg %s\n", a.c_str());
    }
    return 0;
}
