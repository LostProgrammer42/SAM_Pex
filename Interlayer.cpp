// Interlayer.cpp -- coupling between wires on ADJACENT layers from the FastCap2 inter-layer table
// (Cap_Table_Generator/interlayer_gen.py --write).  Included by Pex_Test.cpp after Quad_Trees.cpp.
//
// Tech file:   INTERLAYER_FILE <path>      (relative to the tech file's folder)
//              INTERLAYER ON|OFF           (OFF, or no file: the old eps * overlap area / gap, as before)
//              command line: --interlayer=on|off
//
// Model (see the table file's header):
//   crossing (wires at right angles, overlapping):
//       C = C0(wA, wB) * combine(phiA+, phiA-; K) * combine(phiB+, phiB-; K)          fF per crossing
//       phi = phi(nearest gap, depth) on that side of that wire, on the wire's own layer;
//       a wire wider than minimum: phi(g, depth, w) = PHIW(w, g) * PHI(g, depth) / PHI(g, 3)
//   parallel run (same direction, lateral edge gap e <= the table's last e, normally 1 um):
//       C/um = C0(e, wA, wB) * combine(psi_toward, psi_away; K(e))
//       side by side (e >= 0): toward = (A's side facing B, B's side facing A), away = the two outer sides
//       overlapping (e < 0): the full-overlap grid pairs the sides that face the same way, (A+,B+) and (A-,B-)
//       Between table positions the product C0_min(e) * combine(...) is interpolated (log), then scaled by
//       C0(e, wA, wB) / C0_min(e) for the real widths.  The run is cut where a neighbour starts or ends.
//   anything else (via pads, layer pairs not in the file): the old formula.
//   crossing ARM factor (INTERLAYER_ARM_FILE from Cap_Table_Generator/arm_study.py --write; INTERLAYER_ARM ON|OFF,
//   --arm=on|off): the table's crossing wires run 4 um past the centre on every side.  Real wires often stop
//   sooner, or end at the crossing (T, L).  C is multiplied by a factor from the four ARMS (how far each wire's
//   metal, followed through the net's shapes on that layer, runs on past the crossing area).  See ilArmFactor.
//
// "Nearest gap" = edge gap to the nearest shape (any net) on that side, on the wire's own layer; "depth" = how many
// wires continue in a row from there (the next one counts if it is within DEPTH_GAP_MULT x min spacing of the
// previous one; at most 9).  Gaps beyond the table's widest finite gap are interpolated towards OPEN, reached at
// OPEN_GAP um; beyond that the side is open.

#include <map>

static const double IL_OPEN_GAP = 4.0;        // um: a neighbour this far away (or farther) counts as no neighbour
static const double IL_DEPTH_GAP_MULT = 2.0;  // the row continues while the gap to the next wire <= this x min spacing
static const int IL_MAX_DEPTH = 9;
static const double IL_OPEN = 1e9;            // the OPEN gap in the parsed tables

// ---------------------------------------------------------------- small helpers
static double ilLerp(double x, double x0, double x1, double y0, double y1) {
    if (fabs(x1 - x0) < 1e-12) return y0;
    double f = (x - x0) / (x1 - x0);
    return y0 + f * (y1 - y0);
}
// piecewise-linear interpolation, clamped at both ends; pts sorted by x
static double ilInterp(const vector<pair<double, double>>& pts, double x) {
    if (pts.empty()) return 1.0;
    if (x <= pts.front().first) return pts.front().second;
    if (x >= pts.back().first) return pts.back().second;
    for (size_t i = 1; i < pts.size(); ++i)
        if (x <= pts[i].first) return ilLerp(x, pts[i - 1].first, pts[i].first, pts[i - 1].second, pts[i].second);
    return pts.back().second;
}
// map a gap in um (IL_OPEN = open) to the interpolation coordinate: finite gaps as they are, open at IL_OPEN_GAP
static double ilGapX(double g) { return g >= IL_OPEN / 2 ? IL_OPEN_GAP : min(g, IL_OPEN_GAP); }

static double ilCombine(double f1, double f2, double k) {
    double a = f1 - 1, b = f2 - 1;
    return 1 + a + b + k * a * b;
}

// ---------------------------------------------------------------- tables
struct ILSidePhi {                                   // phi for one side of one layer (A = lower, B = upper)
    vector<double> gaps;                             // finite gaps, sorted (um)
    vector<vector<pair<double, double>>> dep;        // per gap: (depth, phi), sorted by depth
    double open = 1.0;
    map<double, vector<pair<double, double>>> phiw;  // width -> (gapX, phi) incl. open at IL_OPEN_GAP, depth 3
    double wmin = 0;                                 // the layer's minimum width (the PHI tables' width)
};

struct ILArmCurve { vector<double> a, one, sym; };   // arm grid (um, without ref), alpha one arm short / both

struct ILArm {                   // arm factors of one layer pair (env 0 = OPEN, 1 = FULL, 2 = CUT)
    bool ok = false;
    double half = 4.0;           // the table's wires run to +-half um from the crossing centre
    double k0[3] = {1, 1, 1}, k1[3] = {0, 0, 0};
    ILArmCurve c[2][3];          // [wire A / B][env]
};

struct ILCross {
    ILArm arm;
    double k = 0;
    vector<double> wA, wB;
    vector<vector<double>> c0;   // [iA][iB]
    ILSidePhi side[2];
};

struct ILGrid {                  // psi over (gap on A's layer, gap on B's layer), as gapX
    vector<double> ga, gb;
    vector<vector<double>> v;
    double at(double xa, double xb) const;
};

struct ILPar {
    vector<pair<double, double>> K;                          // (e, k)
    map<pair<double, double>, vector<pair<double, double>>> c0;   // (wA, wB) -> (e, C0 fF/um)
    map<double, ILGrid> toward, away;                        // e -> grid
    double eMax = 1.0;
};

struct ILTables {
    map<pair<int, int>, ILCross> cross;   // (lower layer index, upper)
    map<pair<int, int>, ILPar> par;
    bool loaded = false;
    bool armOn = false;                   // INTERLAYER_ARM ON and the arm file loaded
};

double ILGrid::at(double xa, double xb) const {
    auto bracket = [](const vector<double>& g, double x, size_t& i0, double& f) {
        if (g.size() == 1 || x <= g.front()) { i0 = 0; f = 0; return; }
        if (x >= g.back()) { i0 = g.size() - 2; f = 1; return; }
        i0 = 0;
        while (i0 + 2 < g.size() && x > g[i0 + 1]) ++i0;
        f = (x - g[i0]) / (g[i0 + 1] - g[i0]);
    };
    size_t i, j; double fa, fb;
    bracket(ga, xa, i, fa); bracket(gb, xb, j, fb);
    size_t i1 = min(i + 1, ga.size() - 1), j1 = min(j + 1, gb.size() - 1);
    double v00 = v[i][j], v01 = v[i][j1], v10 = v[i1][j], v11 = v[i1][j1];
    return (1 - fa) * ((1 - fb) * v00 + fb * v01) + fa * ((1 - fb) * v10 + fb * v11);
}

// ---------------------------------------------------------------- parsing
static bool ilParseGap(const string& s, double& g) {
    if (s == "OPEN") { g = IL_OPEN; return true; }
    char* e = nullptr; g = strtod(s.c_str(), &e); return e && *e == 0 && g > 0;
}

inline bool loadInterlayer(const string& path, const vector<Layer>& layers, ILTables& T) {
    ifstream f(path);
    if (!f) { fprintf(stderr, "error: cannot open INTERLAYER_FILE '%s'\n", path.c_str()); return false; }
    auto lidx = [&](const string& n) { for (size_t i = 0; i < layers.size(); ++i) if (layers[i].name == n) return (int)i; return -1; };
    string line; int ln = 0;
    ILCross* xc = nullptr; ILPar* pc = nullptr; int curLo = -1;
    // temporary per-table collections
    map<double, vector<pair<double, double>>> phiTmp[2];
    map<double, map<double, double>> psiT, psiA;   // keyed by e, then encoded (ga,gb)
    map<double, vector<array<double, 3>>> psiRowsT, psiRowsA;
    vector<array<double, 3>> c0x;
    auto fail = [&](const string& m) { fprintf(stderr, "error: %s:%d: %s\n", path.c_str(), ln, m.c_str()); return false; };
    auto buildGrid = [](const vector<array<double, 3>>& rows, ILGrid& g) {
        set<double> sa, sb;
        for (auto& r : rows) { sa.insert(r[0]); sb.insert(r[1]); }
        g.ga.assign(sa.begin(), sa.end()); g.gb.assign(sb.begin(), sb.end());
        g.v.assign(g.ga.size(), vector<double>(g.gb.size(), NAN));
        for (auto& r : rows) {
            size_t i = lower_bound(g.ga.begin(), g.ga.end(), r[0]) - g.ga.begin();
            size_t j = lower_bound(g.gb.begin(), g.gb.end(), r[1]) - g.gb.begin();
            g.v[i][j] = r[2];
        }
        for (auto& row : g.v) for (double x : row) if (std::isnan(x)) return false;
        return true;
    };
    while (getline(f, line)) {
        ++ln;
        size_t h = line.find('#');
        if (h != string::npos) line.erase(h);
        istringstream ss(line);
        string kw;
        if (!(ss >> kw)) continue;
        if (kw == "XTABLE" || kw == "PTABLE") {
            string lo, hi;
            if (!(ss >> lo >> hi)) return fail("expected: " + kw + " <lower> <upper>");
            int a = lidx(lo), b = lidx(hi);
            if (a < 0 || b < 0) return fail("unknown layer in " + kw + " " + lo + " " + hi);
            if (b != a + 1) return fail(kw + " " + lo + " " + hi + ": layers are not adjacent in the tech file");
            curLo = a;
            if (kw == "XTABLE") { xc = &T.cross[{a, b}]; pc = nullptr; phiTmp[0].clear(); phiTmp[1].clear(); c0x.clear(); }
            else { pc = &T.par[{a, b}]; xc = nullptr; psiRowsT.clear(); psiRowsA.clear(); }
        } else if (kw == "END") {
            if (xc) {
                set<double> sa, sb;
                for (auto& r : c0x) { sa.insert(r[0]); sb.insert(r[1]); }
                xc->wA.assign(sa.begin(), sa.end()); xc->wB.assign(sb.begin(), sb.end());
                xc->c0.assign(xc->wA.size(), vector<double>(xc->wB.size(), NAN));
                for (auto& r : c0x) {
                    size_t i = lower_bound(xc->wA.begin(), xc->wA.end(), r[0]) - xc->wA.begin();
                    size_t j = lower_bound(xc->wB.begin(), xc->wB.end(), r[1]) - xc->wB.begin();
                    xc->c0[i][j] = r[2];
                }
                for (auto& row : xc->c0) for (double x : row) if (std::isnan(x)) return fail("XTABLE: C0 grid is not complete");
                for (int s = 0; s < 2; ++s) {
                    ILSidePhi& P = xc->side[s];
                    P.wmin = layers[curLo + s].defWidth;
                    for (auto& kv : phiTmp[s]) {
                        auto v = kv.second; sort(v.begin(), v.end());
                        if (kv.first >= IL_OPEN / 2) { P.open = v.front().second; continue; }
                        P.gaps.push_back(kv.first); P.dep.push_back(v);
                    }
                    if (P.gaps.empty()) return fail("XTABLE: no PHI rows for side " + string(s ? "B" : "A"));
                    for (auto& kv : P.phiw) sort(kv.second.begin(), kv.second.end());
                }
            }
            if (pc) {
                sort(pc->K.begin(), pc->K.end());
                for (auto& kv : pc->c0) sort(kv.second.begin(), kv.second.end());
                for (auto& kv : psiRowsT) if (!buildGrid(kv.second, pc->toward[kv.first])) return fail("PTABLE: incomplete TOWARD grid");
                for (auto& kv : psiRowsA) if (!buildGrid(kv.second, pc->away[kv.first])) return fail("PTABLE: incomplete AWAY grid");
                if (pc->toward.empty() || pc->c0.empty() || pc->K.empty()) return fail("PTABLE without K, C0 or PSI lines");
                pc->eMax = pc->toward.rbegin()->first;
            }
            xc = nullptr; pc = nullptr;
        } else if (xc) {
            if (kw == "K") { if (!(ss >> xc->k)) return fail("expected: K <k>"); }
            else if (kw == "C0") {
                double a, b, c; if (!(ss >> a >> b >> c) || !(c > 0)) return fail("expected: C0 <wA> <wB> <fF>");
                c0x.push_back({a, b, c});
            } else if (kw == "PHI") {
                string sd, gs; double dep, phi;
                if (!(ss >> sd >> gs >> dep >> phi) || (sd != "A" && sd != "B")) return fail("expected: PHI A|B <gap|OPEN> <depth> <phi>");
                double g; if (!ilParseGap(gs, g)) return fail("bad gap '" + gs + "'");
                phiTmp[sd == "B"][g].push_back({dep, phi});
            } else if (kw == "PHIW") {
                string sd, gs; double w, phi;
                if (!(ss >> sd >> w >> gs >> phi) || (sd != "A" && sd != "B")) return fail("expected: PHIW A|B <width> <gap|OPEN> <phi>");
                double g; if (!ilParseGap(gs, g)) return fail("bad gap '" + gs + "'");
                xc->side[sd == "B"].phiw[w].push_back({ilGapX(g), phi});
            } else return fail("unknown keyword '" + kw + "' in XTABLE");
        } else if (pc) {
            if (kw == "K") { double e, k; if (!(ss >> e >> k)) return fail("expected: K <e> <k>"); pc->K.push_back({e, k}); }
            else if (kw == "C0") {
                double a, b, e, c; if (!(ss >> a >> b >> e >> c) || !(c > 0)) return fail("expected: C0 <wA> <wB> <e> <fF/um>");
                pc->c0[{a, b}].push_back({e, c});
            } else if (kw == "PSI") {
                double e, ga, gb, v; string dr, sa, sb;
                if (!(ss >> e >> dr >> sa >> sb >> v)) return fail("expected: PSI <e> TOWARD|AWAY <gapA> <gapB> <psi>");
                if (!ilParseGap(sa, ga) || !ilParseGap(sb, gb)) return fail("bad gap in PSI line");
                if (dr == "TOWARD") psiRowsT[e].push_back({ilGapX(ga), ilGapX(gb), v});
                else if (dr == "AWAY") psiRowsA[e].push_back({ilGapX(ga), ilGapX(gb), v});
                else return fail("PSI direction must be TOWARD or AWAY");
            } else return fail("unknown keyword '" + kw + "' in PTABLE");
        } else return fail("'" + kw + "' outside an XTABLE / PTABLE block");
    }
    T.loaded = true;
    return true;
}

// ---------------------------------------------------------------- arm file
inline bool loadInterlayerArm(const string& path, const vector<Layer>& layers, ILTables& T) {
    ifstream f(path);
    if (!f) { fprintf(stderr, "error: cannot open INTERLAYER_ARM_FILE '%s'\n", path.c_str()); return false; }
    auto lidx = [&](const string& n) { for (size_t i = 0; i < layers.size(); ++i) if (layers[i].name == n) return (int)i; return -1; };
    auto envIdx = [](const string& s) { return s == "OPEN" ? 0 : s == "FULL" ? 1 : s == "CUT" ? 2 : -1; };
    string line; int ln = 0;
    ILArm* A = nullptr;
    map<double, array<double, 2>> tmp[2][3];   // arm -> (one, sym)
    auto fail = [&](const string& m) { fprintf(stderr, "error: %s:%d: %s\n", path.c_str(), ln, m.c_str()); return false; };
    int blocks = 0;
    while (getline(f, line)) {
        ++ln;
        size_t h = line.find('#');
        if (h != string::npos) line.erase(h);
        istringstream ss(line);
        string kw;
        if (!(ss >> kw)) continue;
        if (kw == "ARMTABLE") {
            string lo, hi;
            if (!(ss >> lo >> hi)) return fail("expected: ARMTABLE <lower> <upper>");
            int a = lidx(lo), b = lidx(hi);
            if (a < 0 || b < 0 || b != a + 1) return fail("ARMTABLE " + lo + " " + hi + ": unknown or not adjacent layers");
            auto it = T.cross.find({a, b});
            if (it == T.cross.end()) return fail("ARMTABLE " + lo + " " + hi + ": no crossing table (XTABLE) for this pair");
            A = &it->second.arm;
            for (auto& w : tmp) for (auto& e : w) e.clear();
        } else if (kw == "END") {
            if (!A) return fail("END without ARMTABLE");
            for (int w = 0; w < 2; ++w)
                for (int e = 0; e < 3; ++e) {
                    ILArmCurve& C = A->c[w][e];
                    C = ILArmCurve();
                    for (auto& kv : tmp[w][e]) {
                        if (std::isnan(kv.second[0]) || std::isnan(kv.second[1])) return fail("ONE and SYM must both be given for every arm");
                        C.a.push_back(kv.first); C.one.push_back(kv.second[0]); C.sym.push_back(kv.second[1]);
                    }
                    if (C.a.size() < 2) return fail("ARMTABLE needs ONE / SYM rows for A and B, OPEN, FULL and CUT");
                }
            A->ok = true; A = nullptr; ++blocks;
        } else if (!A) {
            return fail("'" + kw + "' outside an ARMTABLE block");
        } else if (kw == "HALF") {
            if (!(ss >> A->half) || A->half <= 0) return fail("expected: HALF <um>");
        } else if (kw == "K") {
            string env; double k0, k1;
            if (!(ss >> env >> k0 >> k1) || envIdx(env) < 0) return fail("expected: K OPEN|FULL|CUT <k0> <k1>");
            A->k0[envIdx(env)] = k0; A->k1[envIdx(env)] = k1;
        } else if (kw == "ONE" || kw == "SYM") {
            string w, env; double arm, v;
            if (!(ss >> w >> env >> arm >> v) || (w != "A" && w != "B") || envIdx(env) < 0 || arm < 0 || v <= 0)
                return fail("expected: " + kw + " A|B OPEN|FULL|CUT <arm> <alpha>");
            auto& slot = tmp[w == "B"][envIdx(env)][arm];
            if (slot[0] == 0 && slot[1] == 0) slot = {NAN, NAN};
            slot[kw == "SYM"] = v;
        } else return fail("unknown keyword '" + kw + "' in ARMTABLE");
    }
    if (A) return fail("ARMTABLE without END");
    if (!blocks) return fail("no ARMTABLE blocks");
    return true;
}

// ---------------------------------------------------------------- lookups
// phi of one side: gap g (um, IL_OPEN = open), depth, wire width w
static double ilPhi(const ILSidePhi& P, double g, int depth, double w) {
    auto depthAt = [&](size_t gi, double d) {   // phi at a gap row and depth; depths outside the row: s-row ratio
        const auto& row = P.dep[gi];
        if (d >= row.front().first && d <= row.back().first) return ilInterp(row, d);
        double d0 = d < row.front().first ? row.front().first : row.back().first;
        double v0 = ilInterp(row, d0);
        const auto& r0 = P.dep[0];
        double ratio = ilInterp(r0, d) / ilInterp(r0, d0);
        return v0 * ratio;
    };
    double base, base3;
    double x = ilGapX(g);
    double gLast = P.gaps.back();
    if (x >= IL_OPEN_GAP) { base = base3 = P.open; }
    else if (x > gLast) {                       // between the widest finite gap and OPEN: interpolate, depth 3 only
        double v = ilLerp(x, gLast, IL_OPEN_GAP, depthAt(P.gaps.size() - 1, 3), P.open);
        base = base3 = v;
    } else {
        size_t i = 0;
        while (i + 1 < P.gaps.size() && x > P.gaps[i + 1]) ++i;
        size_t i1 = min(i + 1, P.gaps.size() - 1);
        double f = (i1 == i || x <= P.gaps[i]) ? 0 : (x - P.gaps[i]) / (P.gaps[i1] - P.gaps[i]);
        base = (1 - f) * depthAt(i, depth) + f * depthAt(i1, depth);
        base3 = (1 - f) * depthAt(i, 3) + f * depthAt(i1, 3);
    }
    if (P.phiw.empty() || w <= P.wmin * 1.0001) return base;
    // wide wire: PHIW(w, g) at depth 3, interpolated in log(width) from the minimum width (where PHIW = phi(g, 3))
    vector<pair<double, double>> byW{{log(P.wmin), base3}};
    for (auto& kv : P.phiw) {
        vector<pair<double, double>> pts = kv.second;
        pts.insert(pts.begin(), {P.gaps.front(), 1.0});   // at the reference gap the factor is 1 by definition
        sort(pts.begin(), pts.end());
        byW.push_back({log(kv.first), ilInterp(pts, x)});
    }
    sort(byW.begin(), byW.end());
    double phiw3 = ilInterp(byW, log(w));
    return base3 > 0 ? phiw3 * base / base3 : base;
}

static double ilC0Cross(const ILCross& X, double wA, double wB) {
    auto br = [](const vector<double>& g, double w, size_t& i, double& f) {
        double x = log(max(w, 1e-6));
        if (g.size() == 1 || x <= log(g.front())) { i = 0; f = 0; return; }
        if (x >= log(g.back())) { i = g.size() - 2; f = 1; return; }
        i = 0; while (i + 2 < g.size() && x > log(g[i + 1])) ++i;
        f = (x - log(g[i])) / (log(g[i + 1]) - log(g[i]));
    };
    size_t i, j; double fa, fb;
    br(X.wA, wA, i, fa); br(X.wB, wB, j, fb);
    size_t i1 = min(i + 1, X.wA.size() - 1), j1 = min(j + 1, X.wB.size() - 1);
    double l00 = log(X.c0[i][j]), l01 = log(X.c0[i][j1]), l10 = log(X.c0[i1][j]), l11 = log(X.c0[i1][j1]);
    return exp((1 - fa) * ((1 - fb) * l00 + fb * l01) + fa * ((1 - fb) * l10 + fb * l11));
}

// Position coordinate for a parallel run: overlapping (e < 0) -> -(overlap fraction) in [-1, 0); side by side -> e.
static double ilPos(double e, double wA, double wB) {
    if (e >= 0) return e;
    double full = (wA + wB) / 2;
    return max(-1.0, e / full);
}

// C0 per um at position coordinate x for the table width pair (wa, wb)
static double ilC0ParAt(const vector<pair<double, double>>& pts, double wa, double wb, double x) {
    vector<pair<double, double>> q;
    for (auto& p : pts) q.push_back({ilPos(p.first, wa, wb), log(p.second)});
    sort(q.begin(), q.end());
    return exp(ilInterp(q, x));
}

static double ilC0Par(const ILPar& P, double wA, double wB, double x) {
    set<double> sa, sb;
    for (auto& kv : P.c0) { sa.insert(kv.first.first); sb.insert(kv.first.second); }
    vector<double> ga(sa.begin(), sa.end()), gb(sb.begin(), sb.end());
    auto br = [](const vector<double>& g, double w, size_t& i, double& f) {
        double xx = log(max(w, 1e-6));
        if (g.size() == 1 || xx <= log(g.front())) { i = 0; f = 0; return; }
        if (xx >= log(g.back())) { i = g.size() - 2; f = 1; return; }
        i = 0; while (i + 2 < g.size() && xx > log(g[i + 1])) ++i;
        f = (xx - log(g[i])) / (log(g[i + 1]) - log(g[i]));
    };
    size_t i, j; double fa, fb;
    br(ga, wA, i, fa); br(gb, wB, j, fb);
    size_t i1 = min(i + 1, ga.size() - 1), j1 = min(j + 1, gb.size() - 1);
    auto L = [&](size_t a, size_t b) { return log(ilC0ParAt(P.c0.at({ga[a], gb[b]}), ga[a], gb[b], x)); };
    return exp((1 - fa) * ((1 - fb) * L(i, j) + fb * L(i, j1)) + fa * ((1 - fb) * L(i1, j) + fb * L(i1, j1)));
}

// side states of a parallel piece: gaps (um, IL_OPEN = open) on A's + / - side and B's + / - side,
// with "+" = the side facing towards B's centre (s = +1) for A, and the same direction for B.
struct ILSides { double aP, aM, bP, bM; };

// C per um of a parallel run.  e = lateral edge gap (negative = overlap).
static double ilParPerUm(const ILPar& P, double e, double wA, double wB, const ILSides& sd) {
    if (e > P.eMax + 1e-9) return 0;
    double x = ilPos(e, wA, wB);
    // table positions (min widths) for psi / K
    vector<double> pe; for (auto& kv : P.toward) pe.push_back(kv.first);
    auto minPair = P.c0.begin()->first;    // smallest widths = the psi grids' widths
    double wa0 = minPair.first, wb0 = minPair.second;
    vector<pair<double, double>> G;        // (position coordinate, log(C0_min * combine))
    for (double ek : pe) {
        double xk = ilPos(ek, wa0, wb0);
        const ILGrid& T = P.toward.at(ek);
        const ILGrid& A = P.away.count(ek) ? P.away.at(ek) : T;
        double k = ilInterp(P.K, ek);
        double fT, fA;
        if (ek < 0) {   // full overlap grid: sides facing the same way go together
            fT = T.at(ilGapX(sd.aP), ilGapX(sd.bP));
            fA = A.at(ilGapX(sd.aM), ilGapX(sd.bM));
        } else {        // side by side: toward = A's side facing B with B's side facing A
            fT = T.at(ilGapX(sd.aP), ilGapX(sd.bM));
            fA = A.at(ilGapX(sd.aM), ilGapX(sd.bP));
        }
        double comb = max(1e-6, ilCombine(fT, fA, k));
        G.push_back({xk, log(ilC0Par(P, wa0, wb0, xk) * comb)});
    }
    sort(G.begin(), G.end());
    double g = exp(ilInterp(G, x));
    return g * ilC0Par(P, wA, wB, x) / ilC0Par(P, wa0, wb0, x);
}

// ---------------------------------------------------------------- neighbour search
using ILFinder = function<void(int layer, const Rect& r, const function<void(int)>& cb)>;

struct ILSidePiece { double lo, hi, gap; int depth; };   // gap IL_OPEN = open

// Nearest gap and depth on one side of wire w (sign +1: towards larger across-coordinate), along [lo, hi].
// Returns pieces covering [lo, hi] in order, merged where the state does not change.
static vector<ILSidePiece> ilSideStates(const vector<Segment>& segs, const ILFinder& find, const Segment& w,
                                        double minSpacing, double lo, double hi, int sign) {
    bool H = (w.dir == 'H');
    double edge = H ? (sign > 0 ? w.box.y2 : w.box.y1) : (sign > 0 ? w.box.x2 : w.box.x1);
    double reach = IL_OPEN_GAP + 4.0;
    double c1 = sign > 0 ? edge : edge - reach, c2 = sign > 0 ? edge + reach : edge;
    Rect q = H ? Rect{lo, c1, hi, c2} : Rect{c1, lo, c2, hi};
    struct Nb { double a1, a2, nearG, far; };
    vector<Nb> nb;
    find(w.layer, q, [&](int id) {
        if (id == w.id) return;
        const Rect& r = segs[id].box;
        double r1 = H ? r.y1 : r.x1, r2 = H ? r.y2 : r.x2;           // across
        double s1 = H ? r.x1 : r.y1, s2 = H ? r.x2 : r.y2;           // along
        double nearG = sign > 0 ? r1 - edge : edge - r2;
        double far = sign > 0 ? r2 - edge : edge - r1;
        if (nearG <= GEOM_EPS) return;                                // touching / overlapping w: not a neighbour
        double a1 = max(s1, lo), a2 = min(s2, hi);
        if (a2 - a1 <= GEOM_EPS && hi - lo > GEOM_EPS) return;
        if (hi - lo <= GEOM_EPS && !(s1 <= lo + GEOM_EPS && s2 >= hi - GEOM_EPS)) return;
        nb.push_back({a1, a2, nearG, far});
    });
    vector<double> cuts{lo, hi};
    for (auto& n : nb) { cuts.push_back(n.a1); cuts.push_back(n.a2); }
    sort(cuts.begin(), cuts.end());
    vector<double> pts;
    for (double x : cuts)
        if (x >= lo - GEOM_EPS && x <= hi + GEOM_EPS && (pts.empty() || x > pts.back() + GEOM_EPS)) pts.push_back(min(max(x, lo), hi));
    if (pts.size() < 2) pts = {lo, hi};
    vector<pair<double, double>> ivs;
    if (hi - lo <= GEOM_EPS) ivs.push_back({lo, hi});
    else for (size_t k = 0; k + 1 < pts.size(); ++k) ivs.push_back({pts[k], pts[k + 1]});
    vector<ILSidePiece> out;
    for (auto& iv : ivs) {
        double a = iv.first, b = iv.second, m = 0.5 * (a + b);
        vector<const Nb*> cov;
        for (auto& n : nb) if (n.a1 <= m + GEOM_EPS && n.a2 >= m - GEOM_EPS) cov.push_back(&n);
        sort(cov.begin(), cov.end(), [](const Nb* x, const Nb* y) { return x->nearG < y->nearG; });
        double gap = IL_OPEN; int depth = 0;
        if (!cov.empty() && cov[0]->nearG < IL_OPEN_GAP) {
            gap = cov[0]->nearG; depth = 1;
            double lastFar = cov[0]->far;
            for (size_t i = 1; i < cov.size() && depth < IL_MAX_DEPTH; ++i) {
                if (cov[i]->nearG <= lastFar + GEOM_EPS) { lastFar = max(lastFar, cov[i]->far); continue; }
                if (cov[i]->nearG - lastFar <= IL_DEPTH_GAP_MULT * minSpacing + GEOM_EPS) { ++depth; lastFar = cov[i]->far; }
                else break;
            }
        }
        if (!out.empty() && out.back().gap == gap && out.back().depth == depth) out.back().hi = b;
        else out.push_back({a, b, gap, depth});
    }
    return out;
}

static double ilWidth(const Segment& s) {
    if (s.width > 0) return s.width;
    return s.dir == 'H' ? s.box.h() : s.box.w();
}

// ---------------------------------------------------------------- crossing arm factor
// value of an arm curve at arm x, with (ref, 1) appended: arms >= ref are the table's own geometry
static double ilArmAt(const ILArmCurve& C, const vector<double>& v, double ref, double x) {
    if (x >= ref) return 1.0;
    vector<pair<double, double>> pts;
    for (size_t i = 0; i < C.a.size(); ++i) if (C.a[i] < ref - 1e-9) pts.push_back({C.a[i], v[i]});
    pts.push_back({ref, 1.0});
    return ilInterp(pts, max(0.0, x));
}

// one wire's factor from its two arms (x <= y): exact where both arms are equal (SYM) and where one arm is at ref
// (ONE); between them, linear in the longer arm's loss h = 1 - ONE.  hx, hy: the two arms' losses (for s).
static double ilWireAlpha(const ILArmCurve& C, double ref, double x, double y, double& hx, double& hy) {
    if (x > y) swap(x, y);
    double ox = ilArmAt(C, C.one, ref, x), oy = ilArmAt(C, C.one, ref, y), sx = ilArmAt(C, C.sym, ref, x);
    hx = 1 - ox; hy = 1 - oy;
    if (hx <= 1e-12) return 1.0;
    return sx + (ox - sx) * (hx - hy) / hx;
}

// how far wire w's net runs on past `start` (along w, direction sign), following the net's shapes on w's layer
// along w's centre line; at most cap
static double ilArmLen(const vector<Segment>& segs, const ILFinder& find, const Segment& w, double start, int sign,
                       double cap) {
    bool H = (w.dir == 'H');
    double c = H ? 0.5 * (w.box.y1 + w.box.y2) : 0.5 * (w.box.x1 + w.box.x2);
    double end = start;
    for (int it = 0; it < 1000 && fabs(end - start) < cap; ++it) {
        double p = end + sign * 1e-4;
        double x = H ? p : c, y = H ? c : p;
        double best = end; bool found = false;
        find(w.layer, Rect{x - 1e-6, y - 1e-6, x + 1e-6, y + 1e-6}, [&](int id) {
            const Segment& s = segs[id];
            if (s.net != w.net) return;
            const Rect& r = s.box;
            if (!(r.x1 <= x + 1e-9 && r.x2 >= x - 1e-9 && r.y1 <= y + 1e-9 && r.y2 >= y - 1e-9)) return;
            double far = H ? (sign > 0 ? r.x2 : r.x1) : (sign > 0 ? r.y2 : r.y1);
            if (sign * (far - best) > 0) { best = far; found = true; }
        });
        if (!found || sign * (best - end) <= 1e-9) break;
        end = best;
    }
    return min(cap, max(0.0, sign * (end - start)));
}

// How much a wire's neighbours END with it ("cut", 1) rather than run on past its end (0), over the stretch from the
// wire's end E to where the table's wire would end R.  A side counts as covered where a shape lies within the
// side's reach (1.5x its gap at the crossing, at least gap + min spacing; 3x min spacing if that side is open).
static double ilArmCut(const vector<Segment>& segs, const ILFinder& find, const Segment& w, double minSp, double E,
                       double R, double gapP, double gapM) {
    double lo = min(E, R), hi = max(E, R);
    if (hi - lo <= GEOM_EPS) return 0.0;
    double cov = 0;
    for (int sgn : {+1, -1}) {
        double g = sgn > 0 ? gapP : gapM;
        double thr = g >= IL_OPEN / 2 ? 3 * minSp : max(1.5 * g, g + minSp);
        double len = 0;
        for (auto& p : ilSideStates(segs, find, w, minSp, lo, hi, sgn))
            if (p.gap < IL_OPEN / 2 && p.gap <= thr + GEOM_EPS) len += p.hi - p.lo;
        cov += 0.5 * min(1.0, len / (hi - lo));
    }
    return 1.0 - cov;
}

struct ILArmStats { long n = 0, shortened = 0; double sumAlpha = 0; };
static ILArmStats gILArm;

// The arm factor of a crossing.  For each wire: its two arms (from the crossing area's edges), how close its
// neighbours are (u: 0 = both sides open, 1 = minimum-spaced neighbours, from the wire's own side factor F as
// (F_open - F) / (F_open - 1)), and how much they end with the wire (cut).  The wire's factor blends the three
// solved settings:  alpha = (1-u)*OPEN + u*((1-cut)*FULL + cut*CUT).  The two wires combine with
// k = k0 + k1*sA*sB (k0, k1 blended the same way).  The u and cut blends are provisional (not solved directly).
static double ilArmFactor(const ILCross& X, const vector<Segment>& segs, const ILFinder& find, const Segment& A,
                          const Segment& B, double wA, double wB, double sA, double sB, double FA, double FB,
                          const ILSidePiece& ap, const ILSidePiece& am, const ILSidePiece& bp, const ILSidePiece& bm) {
    const ILArm& R = X.arm;
    struct W { double alpha, s, u, cut; };
    auto wire = [&](int side, const Segment& w, const Segment& o, double wSelf, double wOther, double sp, double F,
                    const ILSidePiece& pP, const ILSidePiece& pM) {
        double ref = R.half - wOther / 2;
        bool H = (w.dir == 'H');
        double e1 = H ? o.box.x1 : o.box.y1, e2 = H ? o.box.x2 : o.box.y2;   // the crossing area along w
        double armM = ilArmLen(segs, find, w, e1, -1, ref + 0.01), armP = ilArmLen(segs, find, w, e2, +1, ref + 0.01);
        // u from the side factor
        double po = ilPhi(X.side[side], IL_OPEN, 3, wSelf);
        double Fo = ilCombine(po, po, X.k);
        double u = Fo > 1 + 1e-9 ? (Fo - F) / (Fo - 1) : 1.0;
        u = min(1.0, max(0.0, u));
        // cut, weighted by each arm's loss in the FULL setting
        double hM = 1 - ilArmAt(R.c[side][1], R.c[side][1].one, ref, armM);
        double hP = 1 - ilArmAt(R.c[side][1], R.c[side][1].one, ref, armP);
        double cut = 0;
        if (hM + hP > 1e-12) {
            double cM = hM > 1e-12 ? ilArmCut(segs, find, w, sp, e1 - armM, e1 - ref, pP.gap, pM.gap) : 0;
            double cP = hP > 1e-12 ? ilArmCut(segs, find, w, sp, e2 + armP, e2 + ref, pP.gap, pM.gap) : 0;
            cut = (hM * cM + hP * cP) / (hM + hP);
        }
        double a[3], h1[3], h2[3];
        for (int e = 0; e < 3; ++e) a[e] = ilWireAlpha(R.c[side][e], ref, armM, armP, h1[e], h2[e]);
        double wo = 1 - u, wf = u * (1 - cut), wc = u * cut;
        double alpha = wo * a[0] + wf * a[1] + wc * a[2];
        double l1 = wo * h1[0] + wf * h1[1] + wc * h1[2], l2 = wo * h2[0] + wf * h2[1] + wc * h2[2];
        double s = max(l1, l2) > 1e-12 ? min(l1, l2) / max(l1, l2) : 0.0;
        return W{alpha, s, u, cut};
    };
    W a = wire(0, A, B, wA, wB, sA, FA, ap, am);
    W b = wire(1, B, A, wB, wA, sB, FB, bp, bm);
    double wo = 0.5 * ((1 - a.u) + (1 - b.u)), wc = 0.5 * (a.u * a.cut + b.u * b.cut), wf = 1 - wo - wc;
    double k0 = wo * R.k0[0] + wf * R.k0[1] + wc * R.k0[2];
    double k1 = wo * R.k1[0] + wf * R.k1[1] + wc * R.k1[2];
    double alpha = ilCombine(a.alpha, b.alpha, k0 + k1 * a.s * b.s);
    alpha = min(1.0, max(0.0, alpha));
    ++gILArm.n; gILArm.sumAlpha += alpha; if (alpha < 0.999) ++gILArm.shortened;
    return alpha;
}

struct ILStats { long cross = 0, par = 0, fallback = 0; };
static ILStats gIL;

// Inter-layer coupling of two shapes on adjacent layers (fF), or < 0 if the table does not apply (caller falls back
// to the old formula).  g (optional) gets the region the RC network attaches the capacitor to.
template <class GeomT>
double interCoupling(const ILTables& T, const vector<Layer>& layers, const vector<Segment>& segs, const ILFinder& find,
                     const Segment& s1, const Segment& s2, GeomT* g) {
    const Segment& A = s1.layer < s2.layer ? s1 : s2;   // lower
    const Segment& B = s1.layer < s2.layer ? s2 : s1;   // upper
    if (A.isVia || B.isVia || A.dir == 'N' || B.dir == 'N') return -1;
    pair<int, int> key{A.layer, B.layer};
    double wA = ilWidth(A), wB = ilWidth(B);
    double sA = layers[A.layer].minSpacing, sB = layers[B.layer].minSpacing;
    double ox = min(A.box.x2, B.box.x2) - max(A.box.x1, B.box.x1);
    double oy = min(A.box.y2, B.box.y2) - max(A.box.y1, B.box.y1);
    if (A.dir != B.dir) {                                   // crossing
        auto it = T.cross.find(key);
        if (it == T.cross.end()) return -1;
        if (ox <= GEOM_EPS || oy <= GEOM_EPS) return 0;
        const ILCross& X = it->second;
        // A's sides at B's centreline, B's sides at A's centreline
        double atA = A.dir == 'H' ? 0.5 * (B.box.x1 + B.box.x2) : 0.5 * (B.box.y1 + B.box.y2);
        double atB = B.dir == 'H' ? 0.5 * (A.box.x1 + A.box.x2) : 0.5 * (A.box.y1 + A.box.y2);
        auto st = [&](const Segment& w, double sp, double at, int sign) {
            auto v = ilSideStates(segs, find, w, sp, at, at, sign);
            return v.empty() ? ILSidePiece{at, at, IL_OPEN, 0} : v[0];
        };
        ILSidePiece ap = st(A, sA, atA, +1), am = st(A, sA, atA, -1), bp = st(B, sB, atB, +1), bm = st(B, sB, atB, -1);
        auto phi = [&](int side, const ILSidePiece& p, double w) {
            return ilPhi(X.side[side], p.gap, p.gap >= IL_OPEN / 2 ? 3 : p.depth, w);
        };
        double FA = ilCombine(phi(0, ap, wA), phi(0, am, wA), X.k);
        double FB = ilCombine(phi(1, bp, wB), phi(1, bm, wB), X.k);
        double c = ilC0Cross(X, wA, wB) * FA * FB;
        if (T.armOn && X.arm.ok) c *= ilArmFactor(X, segs, find, A, B, wA, wB, sA, sB, FA, FB, ap, am, bp, bm);
        if (g) {
            g->x1 = max(A.box.x1, B.box.x1); g->x2 = min(A.box.x2, B.box.x2);
            g->y1 = max(A.box.y1, B.box.y1); g->y2 = min(A.box.y2, B.box.y2);
            g->z1 = layers[A.layer].zBottom + layers[A.layer].thickness; g->z2 = layers[B.layer].zBottom;
            g->gap = g->z2 - g->z1; g->extent = ox * oy; g->axis = 'z'; g->ilKind = 'X';
        }
        ++gIL.cross;
        return c;
    }
    // parallel run
    auto it = T.par.find(key);
    if (it == T.par.end()) return -1;
    const ILPar& P = it->second;
    bool H = (A.dir == 'H');
    double lo = H ? max(A.box.x1, B.box.x1) : max(A.box.y1, B.box.y1);
    double hi = H ? min(A.box.x2, B.box.x2) : min(A.box.y2, B.box.y2);
    if (hi - lo <= GEOM_EPS) return 0;
    double cA = H ? 0.5 * (A.box.y1 + A.box.y2) : 0.5 * (A.box.x1 + A.box.x2);
    double cB = H ? 0.5 * (B.box.y1 + B.box.y2) : 0.5 * (B.box.x1 + B.box.x2);
    double e = fabs(cB - cA) - (wA + wB) / 2;
    if (e > P.eMax + GEOM_EPS) return 0;
    int s = cB >= cA ? +1 : -1;                              // the direction from A towards B
    auto aP = ilSideStates(segs, find, A, sA, lo, hi, s), aM = ilSideStates(segs, find, A, sA, lo, hi, -s);
    auto bP = ilSideStates(segs, find, B, sB, lo, hi, s), bM = ilSideStates(segs, find, B, sB, lo, hi, -s);
    vector<double> cuts{lo, hi};
    for (auto* v : {&aP, &aM, &bP, &bM}) for (auto& p : *v) { cuts.push_back(p.lo); cuts.push_back(p.hi); }
    sort(cuts.begin(), cuts.end());
    auto stateAt = [](const vector<ILSidePiece>& v, double m) {
        for (auto& p : v) if (m >= p.lo - GEOM_EPS && m <= p.hi + GEOM_EPS) return p.gap;
        return IL_OPEN;
    };
    double c = 0, prev = lo;
    for (double x : cuts) {
        if (x <= prev + GEOM_EPS) continue;
        double m = 0.5 * (prev + x);
        ILSides sd{stateAt(aP, m), stateAt(aM, m), stateAt(bP, m), stateAt(bM, m)};
        c += ilParPerUm(P, e, wA, wB, sd) * (x - prev);
        prev = x;
    }
    if (g) {
        double a1 = H ? A.box.y1 : A.box.x1, a2 = H ? A.box.y2 : A.box.x2;
        double b1 = H ? B.box.y1 : B.box.x1, b2 = H ? B.box.y2 : B.box.x2;
        double acr1 = min(a1, b1), acr2 = max(a2, b2);
        if (H) { g->x1 = lo; g->x2 = hi; g->y1 = acr1; g->y2 = acr2; }
        else   { g->y1 = lo; g->y2 = hi; g->x1 = acr1; g->x2 = acr2; }
        g->z1 = layers[A.layer].zBottom + layers[A.layer].thickness; g->z2 = layers[B.layer].zBottom;
        g->gap = g->z2 - g->z1; g->extent = hi - lo; g->axis = 'z'; g->ilKind = 'P';
    }
    ++gIL.par;
    return c;
}