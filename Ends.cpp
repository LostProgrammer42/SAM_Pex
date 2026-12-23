// Ends.cpp -- extra coupling at the ENDS of same-layer facing stretches (SAMELAYER_END ON).
// Included by Pex_Test.cpp (unity build) after Interlayer.cpp.
//
// Why: the captable's per-um value is (C(3) - C(1.5)) / 1.5, so the field around the ends of a facing stretch is
// cancelled on purpose.  On short stretches that is most of the coupling (CapBench: stretches < 0.5 um came out at
// 0.69x RWCap), and it is largest when one wire keeps going past the end of the stretch.
// Study: Cap_Table_Generator/end_study.py (FastCap2, 975 solves).  Its --write gives the table read here.
//
// Model: at each REAL end of a same-layer facing stretch (shape pair A, B; stretch [lo, hi] along the walls):
//   follow each wire's own net metal on its layer, along its centre line, past the end (up to 4 um):
//     neither wire goes on        -> "both stop"   (O = 0)
//     exactly one goes on by o    -> that end type (O = o)
//     both go on                  -> not a real end (the stretch carries on in the next shape pair): nothing
//   an end that lies inside a blocked part of the stretch (slab blocking) gets nothing either.
//   added = e(layer, spacing, O, R) * (the pair's per-um value), R = stretch length (plus the part that carries on
//   in the next shape pair at an end where both wires go on).  e is in um of equivalent run (table: ENDTABLE).
// Interpolation: linear in spacing, O and R; outside the table the nearest row / column / spacing.
// CAP_ENV OFF: the per-um value is the pair's (no metal above / below).  CAP_ENV ON (Dec 22, a first test): the
// per-um value at each end is CAP_ENV's on the end piece (SAMELAYER_END_CAPENV LOCAL, default) or the unshielded one
// (NONE).  Switch: SAMELAYER_END ON|OFF, --ends=on|off; --end-capenv=local|none.
//
// v2 (SAMELAYER_END_ENV ON, --end-env=on|off): the end above is for two wires alone.  Surroundings take part of
// it (end_env_study.py / end_combo_study.py, FastCap2), so each real end is also looked at for:
//   inline: the nearest same-layer metal PAST the end, in the band of the wire that stops + the gap (any net, also
//           the stopping wire's own net after a break; not the wire that goes on): D = distance / minimum spacing
//   far:    the stopping wire's neighbour on its FAR side (away from the other wire), next to the end
//           (along the run within one minimum spacing of it): G = gap / minimum spacing; both stop: the closer of
//           the two wires' far-side neighbours
// Only the STRONGER of the two counts (they take largely the same field; end_combo_study.py measured both together:
// stronger-only met1 median +2.4% / -3.7% of the total, stacking them -10%):
//   one wire goes on: end *= min(ratio_inline(D), ratio_far(G));   both stop: end += min(delta_inline(D), delta_far(G))
// Tables ENDINLINE / ENDFAR in the same file (written by end_combo_study.py --write).  Nothing found within twice
// the last table row -> neutral.  Metal planes above / below are NOT in v2 (planned with CAP_ENV ON).
#pragma once

struct EndBlock {
    double s = 0;
    vector<double> R, O;
    vector<vector<double>> v;   // v[o][r]
};
struct EndEnvBlock {             // ENDINLINE / ENDFAR: one layer, spacing and type
    double s = 0, minsp = 0;
    vector<double> R, K;          // K = D (inline distance) or G (far-side gap), in multiples of the min spacing
    vector<vector<double>> v;     // v[k][r]
};
struct EndTables {
    bool loaded = false;
    vector<vector<EndBlock>> byLayer;   // per layer, sorted by spacing
    // v2 surroundings: [layer][0 = ON (ratio), 1 = STOP (delta)], sorted by spacing
    vector<array<vector<EndEnvBlock>, 2>> inl, far;
    bool hasEnv = false;
    vector<double> minsp;               // per layer, from the ENDINLINE / ENDFAR blocks (0 = none)
};
EndTables gEnd;

struct EndStats {
    long pairs = 0, endsStop = 0, endsOn = 0, skipBoth = 0, skipBlocked = 0, clamped = 0;
    double fF = 0, fFneg = 0;
    long envInline = 0, envFar = 0;     // v2: ends with metal found past the end / on the far side
    double fFalone = 0;                 // v2: what the ends would have added without the surroundings
};
EndStats gEndSt;

inline bool loadEndTable(const string& path, const vector<Layer>& layers, EndTables& T) {
    ifstream f(path);
    if (!f) { fprintf(stderr, "error: cannot open end table '%s'\n", path.c_str()); return false; }
    T.byLayer.assign(layers.size(), {});
    T.inl.assign(layers.size(), {});
    T.far.assign(layers.size(), {});
    T.minsp.assign(layers.size(), 0.0);
    string line;
    int lineNo = 0, li = -1;
    EndBlock cur;
    bool open = false;
    EndEnvBlock ecur;
    int eopen = 0, etype = 0;           // eopen: 0 none, 1 ENDINLINE, 2 ENDFAR
    string ktag;
    auto fail = [&](const string& why) {
        fprintf(stderr, "error: %s:%d: %s\n", path.c_str(), lineNo, why.c_str());
        return false;
    };
    while (getline(f, line)) {
        ++lineNo;
        size_t h = line.find('#');
        if (h != string::npos) line = line.substr(0, h);
        istringstream ss(line);
        string kw;
        if (!(ss >> kw)) continue;
        if (kw == "ENDINLINE" || kw == "ENDFAR") {
            if (open || eopen) return fail(kw + " inside another block (missing END)");
            string lay, sp, mk, tk, ty;
            double sv, mv;
            if (!(ss >> lay >> sp >> sv >> mk >> mv >> tk >> ty) || sp != "SPACING" || mk != "MINSP" || tk != "TYPE" ||
                (ty != "ON" && ty != "STOP"))
                return fail("expected: " + kw + " <layer> SPACING <um> MINSP <um> TYPE ON|STOP");
            li = -1;
            for (size_t i = 0; i < layers.size(); ++i) if (layers[i].name == lay) li = (int)i;
            ecur = EndEnvBlock();
            ecur.s = sv; ecur.minsp = mv;
            eopen = kw == "ENDINLINE" ? 1 : 2;
            etype = ty == "ON" ? 0 : 1;
            ktag = eopen == 1 ? "D" : "G";
            continue;
        }
        if (eopen) {
            if (kw == "R") {
                double r;
                while (ss >> r) ecur.R.push_back(r);
                if (ecur.R.empty()) return fail("R row with no values");
            } else if (kw == ktag) {
                if (ecur.R.empty()) return fail(ktag + " row before the R row");
                double k, v;
                if (!(ss >> k)) return fail(ktag + " row without its value");
                if (!ecur.K.empty() && k <= ecur.K.back()) return fail(ktag + " rows must increase");
                vector<double> row;
                while (ss >> v) row.push_back(v);
                if (row.size() != ecur.R.size()) return fail(ktag + " row has a different number of values than R");
                ecur.K.push_back(k);
                ecur.v.push_back(row);
            } else if (kw == "END") {
                if (ecur.K.empty()) return fail("block without " + ktag + " rows");
                if (li >= 0) {
                    (eopen == 1 ? T.inl : T.far)[li][etype].push_back(ecur);
                    T.minsp[li] = ecur.minsp;
                    T.hasEnv = true;
                }
                eopen = 0;
            } else {
                return fail("unknown keyword '" + kw + "' inside an ENDINLINE / ENDFAR block");
            }
            continue;
        }
        if (kw == "ENDTABLE") {
            if (open) return fail("ENDTABLE inside an ENDTABLE (missing END)");
            string lay, sp;
            double s;
            if (!(ss >> lay >> sp >> s) || sp != "SPACING") return fail("expected: ENDTABLE <layer> SPACING <um>");
            li = -1;
            for (size_t i = 0; i < layers.size(); ++i) if (layers[i].name == lay) li = (int)i;
            cur = EndBlock();
            cur.s = s;
            open = true;
        } else if (kw == "R") {
            if (!open) return fail("R outside an ENDTABLE");
            double r;
            while (ss >> r) cur.R.push_back(r);
            if (cur.R.empty()) return fail("R row with no values");
            for (size_t i = 1; i < cur.R.size(); ++i) if (cur.R[i] <= cur.R[i - 1]) return fail("R values must increase");
        } else if (kw == "O") {
            if (!open || cur.R.empty()) return fail("O row before the R row");
            double o;
            if (!(ss >> o)) return fail("O row without its O value");
            if (!cur.O.empty() && o <= cur.O.back()) return fail("O rows must increase");
            vector<double> row;
            double v;
            while (ss >> v) row.push_back(v);
            if (row.size() != cur.R.size()) return fail("O row has a different number of values than R");
            cur.O.push_back(o);
            cur.v.push_back(row);
        } else if (kw == "END") {
            if (!open) return fail("END without ENDTABLE");
            if (cur.O.empty()) return fail("ENDTABLE without O rows");
            if (cur.O[0] != 0) return fail("the first O row must be O 0 (both wires stop)");
            if (li >= 0) T.byLayer[li].push_back(cur);   // layers not in the tech file are ignored
            open = false;
        } else {
            return fail("unknown keyword '" + kw + "'");
        }
    }
    if (open || eopen) return fail("missing END at the end of the file");
    for (auto& v : T.byLayer)
        sort(v.begin(), v.end(), [](const EndBlock& a, const EndBlock& b) { return a.s < b.s; });
    auto bys = [](const EndEnvBlock& a, const EndEnvBlock& b) { return a.s < b.s; };
    for (auto& L : T.inl) for (auto& v : L) sort(v.begin(), v.end(), bys);
    for (auto& L : T.far) for (auto& v : L) sort(v.begin(), v.end(), bys);
    T.loaded = true;
    return true;
}

// linear interpolation position of x in sorted xs: index i and weight w (value = (1-w)*v[i] + w*v[i+1]); clamped
inline void endPos(const vector<double>& xs, double x, size_t& i, double& w) {
    if (xs.size() == 1 || x <= xs.front()) { i = 0; w = 0; return; }
    if (x >= xs.back()) { i = xs.size() - 2; w = 1; return; }
    i = 0;
    while (i + 2 < xs.size() && x > xs[i + 1]) ++i;
    w = (x - xs[i]) / (xs[i + 1] - xs[i]);
}

inline double endBlockAt(const EndBlock& B, double o, double r) {
    size_t io, ir;
    double wo, wr;
    endPos(B.O, o, io, wo);
    endPos(B.R, r, ir, wr);
    auto at = [&](size_t a, size_t b) {
        return B.v[min(a, B.O.size() - 1)][min(b, B.R.size() - 1)];
    };
    double lo = (1 - wr) * at(io, ir) + wr * at(io, ir + 1);
    if (B.O.size() == 1) return lo;
    double hi = (1 - wr) * at(io + 1, ir) + wr * at(io + 1, ir + 1);
    return (1 - wo) * lo + wo * hi;
}

// e in um of equivalent run; 0 if the layer has no table
inline double endLookup(const EndTables& T, int layer, double s, double o, double r) {
    if (layer < 0 || layer >= (int)T.byLayer.size()) return 0;
    const vector<EndBlock>& v = T.byLayer[layer];
    if (v.empty()) return 0;
    if (v.size() == 1 || s <= v.front().s) return endBlockAt(v.front(), o, r);
    if (s >= v.back().s) return endBlockAt(v.back(), o, r);
    size_t i = 0;
    while (i + 2 < v.size() && s > v[i + 1].s) ++i;
    double w = (s - v[i].s) / (v[i + 1].s - v[i].s);
    return (1 - w) * endBlockAt(v[i], o, r) + w * endBlockAt(v[i + 1], o, r);
}

// How far wire w's net goes on past `start` along the run axis (alongY: the run is along y), direction sign,
// following the net's shapes on w's layer along w's centre line (the line across the gap stays at w's centre).
using EndFinder = function<void(int layer, const Rect& r, const function<void(int)>& cb)>;
inline double endFollow(const vector<Segment>& segs, const EndFinder& find, const Segment& w, bool alongY,
                        double start, int sign, double cap) {
    double c = alongY ? 0.5 * (w.box.x1 + w.box.x2) : 0.5 * (w.box.y1 + w.box.y2);
    double end = start;
    for (int it = 0; it < 1000 && fabs(end - start) < cap; ++it) {
        double p = end + sign * 1e-4;
        double x = alongY ? c : p, y = alongY ? p : c;
        double best = end;
        bool found = false;
        find(w.layer, Rect{x - 1e-6, y - 1e-6, x + 1e-6, y + 1e-6}, [&](int id) {
            const Segment& s = segs[id];
            if (s.net != w.net) return;
            const Rect& r = s.box;
            if (!(r.x1 <= x + 1e-9 && r.x2 >= x - 1e-9 && r.y1 <= y + 1e-9 && r.y2 >= y - 1e-9)) return;
            double far = alongY ? (sign > 0 ? r.y2 : r.y1) : (sign > 0 ? r.x2 : r.x1);
            if (sign * (far - best) > 0) { best = far; found = true; }
        });
        if (!found || sign * (best - end) <= 1e-9) break;
        end = best;
    }
    return min(cap, max(0.0, sign * (end - start)));
}

// v2 factor at multiple k of the min spacing (stretch length r) for one block: linear in k and r; below the first
// row the first row; past the last row linearly to neutral at twice the last row, then neutral
inline double envBlockAt(const EndEnvBlock& B, double k, double r, double neutral) {
    size_t ir; double wr;
    endPos(B.R, r, ir, wr);
    auto rowAt = [&](size_t i) {
        const vector<double>& v = B.v[i];
        return B.R.size() == 1 ? v[0] : (1 - wr) * v[ir] + wr * v[min(ir + 1, v.size() - 1)];
    };
    double kmax = B.K.back();
    if (k >= kmax) {
        double t = min(1.0, (k - kmax) / kmax);
        return (1 - t) * rowAt(B.K.size() - 1) + t * neutral;
    }
    size_t ik; double wk;
    endPos(B.K, k, ik, wk);
    if (B.K.size() == 1) return rowAt(0);
    return (1 - wk) * rowAt(ik) + wk * rowAt(ik + 1);
}
inline double envLookup(const vector<EndEnvBlock>& v, double s, double k, double r, double neutral) {
    if (v.empty()) return neutral;
    if (v.size() == 1 || s <= v.front().s) return envBlockAt(v.front(), k, r, neutral);
    if (s >= v.back().s) return envBlockAt(v.back(), k, r, neutral);
    size_t i = 0;
    while (i + 2 < v.size() && s > v[i + 1].s) ++i;
    double w = (s - v[i].s) / (v[i + 1].s - v[i].s);
    return (1 - w) * envBlockAt(v[i], k, r, neutral) + w * envBlockAt(v[i + 1], k, r, neutral);
}

// v2: nearest same-layer metal past a stretch end (along the run, from `at`, direction sgn) inside the across-band
// [c1, c2]; skips the two shapes, and the continuing wire's own net inside its own band.  -1 = none within reach.
inline double endInlineDist(const vector<Segment>& segs, const EndFinder& find, const Segment& A, const Segment& B,
                            bool alongY, double at, int sgn, double c1, double c2, double reach,
                            const Segment* goesOn) {
    const double e = 1e-6;
    double p1 = sgn > 0 ? at : at - reach, p2 = sgn > 0 ? at + reach : at;
    Rect q = alongY ? Rect{c1 + e, p1, c2 - e, p2} : Rect{p1, c1 + e, p2, c2 - e};
    double best = -1;
    find(A.layer, q, [&](int id) {
        if (id == A.id || id == B.id) return;
        const Segment& t = segs[id];
        const Rect& b = t.box;
        double t1 = alongY ? b.x1 : b.y1, t2 = alongY ? b.x2 : b.y2;      // across
        double u1 = alongY ? b.y1 : b.x1, u2 = alongY ? b.y2 : b.x2;      // along the run
        if (t2 <= c1 + e || t1 >= c2 - e) return;
        if (sgn > 0 ? (u2 <= at + e || u1 >= p2) : (u1 >= at - e || u2 <= p1)) return;
        if (goesOn && t.net == goesOn->net) {
            double g1 = alongY ? goesOn->box.x1 : goesOn->box.y1, g2 = alongY ? goesOn->box.x2 : goesOn->box.y2;
            if (t1 < g2 - e && t2 > g1 + e) return;                          // the wire that goes on
        }
        double d = sgn > 0 ? max(0.0, u1 - at) : max(0.0, at - u2);
        if (best < 0 || d < best) best = d;
    });
    return best;
}

// v2: gap from wire W's outer edge (the side away from `other`) to the nearest same-layer shape beside it near the
// end (along the run within +-win of `at`).  -1 = none within reach.
inline double endFarGap(const vector<Segment>& segs, const EndFinder& find, const Segment& W, const Segment& other,
                        bool alongY, double at, double win, double reach) {
    const double e = 1e-6;
    double w1 = alongY ? W.box.x1 : W.box.y1, w2 = alongY ? W.box.x2 : W.box.y2;
    double o1 = alongY ? other.box.x1 : other.box.y1;
    bool outerHigh = o1 < w1;                                   // other wire on the low side -> far side is high
    double c1 = outerHigh ? w2 : w1 - reach, c2 = outerHigh ? w2 + reach : w1;
    Rect q = alongY ? Rect{c1, at - win, c2, at + win} : Rect{at - win, c1, at + win, c2};
    double best = -1;
    find(W.layer, q, [&](int id) {
        if (id == W.id || id == other.id) return;
        const Segment& t = segs[id];
        if (t.net == W.net) return;
        const Rect& b = t.box;
        double t1 = alongY ? b.x1 : b.y1, t2 = alongY ? b.x2 : b.y2;
        double u1 = alongY ? b.y1 : b.x1, u2 = alongY ? b.y2 : b.x2;
        if (u2 <= at - win + e || u1 >= at + win - e) return;
        double g = outerHigh ? t1 - w2 : w1 - t2;
        if (g < -e || g > reach) return;
        g = max(0.0, g);
        if (best < 0 || g < best) best = g;
    });
    return best;
}

// The end amounts of one same-layer facing pair (after slab blocking).  Adds them to c.side and to the RC pieces
// at the two ends.  perUm: the pair's per-um value (raw side / run).
inline void addStretchEnds(const vector<Segment>& segs, const EndFinder& find, const Segment& A, const Segment& B,
                           PairGeom& g, Coupling& c, double perUm, bool envOn = false,
                           const double* perUmEnd = nullptr) {   // CAP_ENV ON: per-um value at each end
    if (!gEnd.loaded || g.clear.empty() || perUm <= 0) return;
    bool alongY = (g.axis == 'x');                         // gap in x -> the walls run along y
    double lo = alongY ? g.y1 : g.x1, hi = alongY ? g.y2 : g.x2;
    const double CAP = 4.0, ON = 1e-3;
    double contA[2], contB[2];
    for (int e = 0; e < 2; ++e) {
        int sgn = e == 0 ? -1 : +1;
        double at = e == 0 ? lo : hi;
        contA[e] = endFollow(segs, find, A, alongY, at, sgn, CAP);
        contB[e] = endFollow(segs, find, B, alongY, at, sgn, CAP);
    }
    double r = hi - lo;
    for (int e = 0; e < 2; ++e)
        if (contA[e] > ON && contB[e] > ON) r += min(contA[e], contB[e]);
    ++gEndSt.pairs;
    double add[2] = {0, 0};
    for (int e = 0; e < 2; ++e) {
        bool clearHere = e == 0 ? g.clear.front().first <= lo + GEOM_EPS : g.clear.back().second >= hi - GEOM_EPS;
        bool aOn = contA[e] > ON, bOn = contB[e] > ON;
        if (aOn && bOn) { ++gEndSt.skipBoth; continue; }
        if (!clearHere) { ++gEndSt.skipBlocked; continue; }
        double o = aOn ? contA[e] : (bOn ? contB[e] : 0.0);
        if (o > 0) ++gEndSt.endsOn; else ++gEndSt.endsStop;
        double eu = endLookup(gEnd, A.layer, g.gap, o, r);      // um equivalent, two wires alone
        if (envOn && gEnd.hasEnv && gEnd.minsp[A.layer] > 0) {
            gEndSt.fFalone += eu * perUm;
            double ms = gEnd.minsp[A.layer];
            int typ = o > 0 ? 0 : 1;                             // 0 ON (ratio), 1 STOP (delta)
            double neutral = typ == 0 ? 1.0 : 0.0;
            double at = e == 0 ? lo : hi;
            int sgn = e == 0 ? -1 : +1;
            // across extents
            double a1 = alongY ? A.box.x1 : A.box.y1, a2 = alongY ? A.box.x2 : A.box.y2;
            double b1 = alongY ? B.box.x1 : B.box.y1, b2 = alongY ? B.box.x2 : B.box.y2;
            double gl = min(a2, b2), gh = max(a1, b1);           // the gap between the walls
            const Segment* goesOn = aOn ? &A : (bOn ? &B : nullptr);
            double c1, c2;
            if (!goesOn) { c1 = min(a1, b1); c2 = max(a2, b2); }
            else if (goesOn == &A) { c1 = min(b1, gl); c2 = max(b2, gh); }
            else { c1 = min(a1, gl); c2 = max(a2, gh); }
            double kmaxI = 0, kmaxF = 0;
            for (auto& bl : gEnd.inl[A.layer][typ]) kmaxI = max(kmaxI, bl.K.back());
            for (auto& bl : gEnd.far[A.layer][typ]) kmaxF = max(kmaxF, bl.K.back());
            double d = endInlineDist(segs, find, A, B, alongY, at, sgn, c1, c2, 2 * kmaxI * ms, goesOn);
            double gf = -1;
            if (goesOn != &B) gf = endFarGap(segs, find, B, A, alongY, at, ms, 2 * kmaxF * ms);
            if (goesOn != &A) {
                double ga = endFarGap(segs, find, A, B, alongY, at, ms, 2 * kmaxF * ms);
                if (ga >= 0 && (gf < 0 || ga < gf)) gf = ga;
            }
            double fi = d >= 0 ? envLookup(gEnd.inl[A.layer][typ], g.gap, d / ms, r, neutral) : neutral;
            double ff = gf >= 0 ? envLookup(gEnd.far[A.layer][typ], g.gap, gf / ms, r, neutral) : neutral;
            if (d >= 0) ++gEndSt.envInline;
            if (gf >= 0) ++gEndSt.envFar;
            eu = typ == 0 ? eu * min(fi, ff) : eu + min(fi, ff);   // the stronger surroundings only
        }
        add[e] = eu * (perUmEnd ? perUmEnd[e] : perUm);
    }
    double tot = add[0] + add[1];
    if (tot < 0 && c.side + tot < 0.5 * c.side) {          // never take away more than half of the stretch's value
        double k = (-0.5 * c.side) / tot;
        add[0] *= k; add[1] *= k; tot *= k;
        ++gEndSt.clamped;
    }
    if (tot == 0) return;
    c.side += tot;
    gEndSt.fF += max(0.0, add[0]) + max(0.0, add[1]);
    gEndSt.fFneg += min(0.0, add[0]) + min(0.0, add[1]);
    if (!g.pieces.empty()) {
        // the RC network: an end that adds goes on the piece at that end; an end that takes away (both wires stop,
        // wide spacing) scales every piece down evenly, so no piece can go below zero
        auto first = min_element(g.pieces.begin(), g.pieces.end(), [](const RunPiece& a, const RunPiece& b) { return a.lo < b.lo; });
        auto last = max_element(g.pieces.begin(), g.pieces.end(), [](const RunPiece& a, const RunPiece& b) { return a.hi < b.hi; });
        if (add[0] > 0) first->fF += add[0];
        if (add[1] > 0) last->fF += add[1];
        double neg = min(0.0, add[0]) + min(0.0, add[1]);
        if (neg < 0) {
            double sum = 0;
            for (auto& p : g.pieces) sum += p.fF;
            double k = sum > 0 ? (sum + neg) / sum : 1.0;
            for (auto& p : g.pieces) p.fF *= k;
        }
    }
}