// Pex_Test.cpp -- parasitic extraction driver (coupling capacitance, analytic model).
// Unity build: compile ONLY this file.
//   g++ -O2 -std=c++17 Pex_Test.cpp -o pex
//   ./pex [design.def] [tech.cfg] [out.sampex]
#include "Helpers.cpp"
#include "Quad_Trees.cpp"
#include "Connectivity.cpp"
#include "Merge.cpp"
#include "Interlayer.cpp"
#include "GroundV3.cpp"

#include <chrono>
#include <functional>

// ---------------------------------------------------------------- coupling model
struct Coupling {
    double side = 0;     // same-layer sidewall coupling, fF
    double overlap = 0;  // adjacent-layer overlap coupling, fF
    double total() const { return side + overlap; }
};

// The dielectric slab between the two facing surfaces of one contributing pair (microns).
// Exported so the 3D visualizer can show exactly which walls a capacitance is measured across.
// One piece of a sidewall run, as handed to the RC network: [lo, hi] along the run and the capacitance on it.
// CAP_ENV OFF: the pieces are the clear (unblocked) intervals and C is spread evenly over them (today's model).
// CAP_ENV ON : every blocker piece (constant set of blockers), blocked or not, with C from the v1 captable; the
//              density / blocker values are kept for the output (dBelow / dAbove are length-weighted means of the
//              piece's density windows, span = blocker span across the gap, 0 = clear).
struct RunPiece {
    double lo = 0, hi = 0, fF = 0;
    double dBelow = 0, dAbove = 0, span = 0;
};

struct PairGeom {
    double x1 = 0, y1 = 0, z1 = 0, x2 = 0, y2 = 0, z2 = 0;  // slab box (x1<=x2 ...)
    double gap = 0;     // sidewall: edge-to-edge spacing; overlap: vertical dielectric gap
    double extent = 0;  // sidewall: parallel run length;  overlap: overlap area (um^2)
    char axis = 'z';    // direction across which the two walls face each other: 'x', 'y' or 'z'
    double wA = 0, wB = 0;  // sidewall: the two wires' extents across the gap (their widths; width captables)
    double clearRun = 0;  // sidewall: parallel run left after slab blocking (== extent if nothing blocks)
    vector<pair<double, double>> clear;  // sidewall: the unblocked sub-intervals [lo,hi] along the run (sum = clearRun)
    vector<RunPiece> pieces;             // sidewall: what the RC network places caps on (see RunPiece)
    char ilKind = 0;   // inter-layer table: 'X' crossing, 'P' parallel run, 0 otherwise (old formula / same layer)
};

struct PairRec {
    int a = -1, b = -1;  // segment ids
    Coupling raw;        // before slab blocking (every facing pair counted)
    Coupling c;          // after slab blocking (what is actually accumulated)
    PairGeom g;
    vector<int> blockers;  // shapes sitting inside the slab
    bool dup = false;      // INTERLAYER_DEDUP: a duplicate crossing at the same spot (c.overlap set to 0)
};

#include "Ends.cpp"   // SAMELAYER_END: extra coupling at the ends of same-layer facing stretches

// Coupling between two shapes. Symmetric. Zero for same-net pairs.
//  same layer     : C = eps * fringe * thickness * parallel_run / spacing   (spacing <= HALO)
//  adjacent layer : C = eps * overlap_area / vertical_gap
// Different-net shapes that touch/overlap on one layer (a short) are ignored.
inline Coupling pairCoupling(const Tech& t, const Segment& a, const Segment& b, PairGeom* g = nullptr) {
    Coupling c;
    if (a.net == b.net) return c;
    if (a.layer == b.layer) {
        double sx = max(a.box.x1, b.box.x1) - min(a.box.x2, b.box.x2);  // >0: gap in x, <0: overlap in x
        double sy = max(a.box.y1, b.box.y1) - min(a.box.y2, b.box.y2);
        double spacing, prl;
        bool gapInX;
        if (sx > GEOM_EPS && sy < -GEOM_EPS) {
            spacing = sx;
            prl = -sy;
            gapInX = true;
        } else if (sy > GEOM_EPS && sx < -GEOM_EPS) {
            spacing = sy;
            prl = -sx;
            gapInX = false;
        } else {
            return c;  // diagonal neighbours, touching, or overlapping
        }
        if (spacing > t.halo) return c;
        const Layer& L = t.layers[a.layer];
        double wa = gapInX ? a.box.x2 - a.box.x1 : a.box.y2 - a.box.y1;   // extent across the gap = width
        double wb = gapInX ? b.box.x2 - b.box.x1 : b.box.y2 - b.box.y1;
        if (t.useTable)
            c.side = prl * capCouplingNone(t, a.layer, spacing, wa, wb);  // captable value is fF per um of run
        else
            c.side = t.eps() * t.fringe * L.thickness * prl / spacing;
        if (g) {
            if (gapInX) {  // slab spans the x gap, and the y overlap
                g->x1 = min(a.box.x2, b.box.x2);
                g->x2 = max(a.box.x1, b.box.x1);
                g->y1 = max(a.box.y1, b.box.y1);
                g->y2 = min(a.box.y2, b.box.y2);
            } else {
                g->y1 = min(a.box.y2, b.box.y2);
                g->y2 = max(a.box.y1, b.box.y1);
                g->x1 = max(a.box.x1, b.box.x1);
                g->x2 = min(a.box.x2, b.box.x2);
            }
            g->z1 = L.zBottom;
            g->z2 = L.zBottom + L.thickness;
            g->gap = spacing;
            g->extent = prl;
            g->axis = gapInX ? 'x' : 'y';
            g->wA = wa;
            g->wB = wb;
        }
    } else if (abs(a.layer - b.layer) == 1) {
        double ox = min(a.box.x2, b.box.x2) - max(a.box.x1, b.box.x1);
        double oy = min(a.box.y2, b.box.y2) - max(a.box.y1, b.box.y1);
        if (ox > GEOM_EPS && oy > GEOM_EPS) {
            int lo = min(a.layer, b.layer);
            c.overlap = t.eps() * ox * oy / t.gapAbove(lo);
            if (g) {  // slab = overlap rectangle, between top of lower layer and bottom of upper layer
                g->x1 = max(a.box.x1, b.box.x1);
                g->x2 = min(a.box.x2, b.box.x2);
                g->y1 = max(a.box.y1, b.box.y1);
                g->y2 = min(a.box.y2, b.box.y2);
                g->z1 = t.layers[lo].zBottom + t.layers[lo].thickness;
                g->z2 = t.layers[lo + 1].zBottom;
                g->gap = t.gapAbove(lo);
                g->extent = ox * oy;
                g->axis = 'z';
            }
        }
    }
    return c;
}

ILTables gInter;   // the inter-layer table (INTERLAYER ON)
G3Tables gGnd3;    // the ground model (GROUND ON, GROUND_V3_FILE)
vector<double> gNetGround;   // ground capacitance per net, fF (GROUND ON)

using NetPair = pair<int, int>;
using CouplingMap = map<NetPair, Coupling>;

#include "RCNet.cpp"  // needs PairRec and CouplingMap (the coupling pairs become capacitors between the resistor nodes)

// Finds shapes on `layer` whose box overlaps r and calls cb(id) for each (duplicates are harmless).
// The tree extractor answers this with a quad tree query, the brute-force one with a linear scan.
using BlockerFinder = function<void(int layer, const Rect& r, const function<void(int)>& cb)>;

// Slab blocking. A same-layer shape sitting inside the slab between two facing walls (any net,
// including the plates' own nets) intercepts the field there. Its footprint along the run
// direction is removed from the parallel run, and C is scaled by the unblocked fraction.
// A fully covered run contributes nothing.
// blk (optional) receives, per blocker: {along lo, along hi, across lo, across hi}, clipped to the slab.
inline void applyShielding(const vector<Segment>& segs, const Segment& a, const Segment& b, PairGeom& g,
                           Coupling& c, vector<int>& blockers, const BlockerFinder& find,
                           vector<array<double, 4>>* blk = nullptr) {
    g.clearRun = g.extent;
    if (c.side <= 0) return;  // only sidewall pairs: nothing sits between adjacent layers
    bool gapInX = (g.axis == 'x');
    double lo = gapInX ? g.y1 : g.x1, hi = gapInX ? g.y2 : g.x2;  // run interval along the facing walls
    Rect slab{g.x1, g.y1, g.x2, g.y2};
    g.clear.clear();
    vector<pair<double, double>> iv;
    find(a.layer, slab, [&](int id) {
        if (id == a.id || id == b.id) return;
        const Rect& r = segs[id].box;
        double ox = min(r.x2, slab.x2) - max(r.x1, slab.x1);
        double oy = min(r.y2, slab.y2) - max(r.y1, slab.y1);
        if (ox <= GEOM_EPS || oy <= GEOM_EPS) return;  // touching only, not inside the slab
        iv.push_back(gapInX ? make_pair(max(r.y1, lo), min(r.y2, hi)) : make_pair(max(r.x1, lo), min(r.x2, hi)));
        if (blk) {
            double a1 = gapInX ? max(r.x1, slab.x1) : max(r.y1, slab.y1), a2 = gapInX ? min(r.x2, slab.x2) : min(r.y2, slab.y2);
            blk->push_back({iv.back().first, iv.back().second, a1, a2});
        }
        blockers.push_back(id);
    });
    if (iv.empty()) {
        g.clear.push_back({lo, hi});
        return;
    }
    sort(blockers.begin(), blockers.end());
    blockers.erase(unique(blockers.begin(), blockers.end()), blockers.end());
    sort(iv.begin(), iv.end());
    vector<pair<double, double>> merged;  // union of blocker footprints
    for (auto& p : iv) {
        if (!merged.empty() && p.first <= merged.back().second) merged.back().second = max(merged.back().second, p.second);
        else merged.push_back(p);
    }
    double covered = 0;
    for (auto& p : merged) covered += p.second - p.first;
    double cur = lo;  // the clear intervals are what is left of [lo,hi]
    for (auto& p : merged) {
        if (p.first > cur + GEOM_EPS) g.clear.push_back({cur, p.first});
        cur = max(cur, p.second);
    }
    if (hi > cur + GEOM_EPS) g.clear.push_back({cur, hi});
    double clear = (hi - lo) - covered;
    if (clear <= GEOM_EPS) {
        c.side = 0;
        g.clearRun = 0;
        g.clear.clear();
    } else {
        c.side *= clear / (hi - lo);  // C is proportional to the run length
        g.clearRun = clear;
    }
}

// Union area of rectangles clipped to `reg` (shapes on one layer can overlap: same-net fragments, repeated edges).
inline double unionAreaIn(const vector<Rect>& rs, const Rect& reg) {
    vector<Rect> c;
    for (const Rect& r : rs) {
        Rect q{max(r.x1, reg.x1), max(r.y1, reg.y1), min(r.x2, reg.x2), min(r.y2, reg.y2)};
        if (q.x2 - q.x1 > GEOM_EPS && q.y2 - q.y1 > GEOM_EPS) c.push_back(q);
    }
    if (c.empty()) return 0;
    vector<double> xs;
    for (const Rect& r : c) { xs.push_back(r.x1); xs.push_back(r.x2); }
    sort(xs.begin(), xs.end());
    xs.erase(unique(xs.begin(), xs.end()), xs.end());
    double area = 0;
    for (size_t k = 0; k + 1 < xs.size(); ++k) {  // sweep: in each x strip, union of the y intervals
        double xm = 0.5 * (xs[k] + xs[k + 1]);
        vector<pair<double, double>> iv;
        for (const Rect& r : c)
            if (r.x1 <= xm && xm <= r.x2) iv.push_back({r.y1, r.y2});
        sort(iv.begin(), iv.end());
        double len = 0, cl = -1e300, ch = -1e300;
        for (auto& p : iv) {
            if (p.first > ch) { if (ch > cl) len += ch - cl; cl = p.first; ch = p.second; }
            else ch = max(ch, p.second);
        }
        if (ch > cl) len += ch - cl;
        area += len * (xs[k + 1] - xs[k]);
    }
    return area;
}

// CAP_ENV ON: the sidewall C of a pair from the v1 captable (study_v1 rules).
//  1. split the run [lo, hi] wherever the set of blockers changes (blocker pieces)
//  2. split each piece into equal density windows no longer than DENSITY_WINDOW
//  3. per window: metal density of the nearest layer below / above over (window length) x (A's far edge .. B's far
//     edge) -> capCouplingEnv; if blocked: x capBlockedFraction(span), span = blocker edge nearest A .. blocker edge
//     nearest B across the gap (PROVISIONAL "span rule": tested with two blockers 0.14 / 0.24 um apart only)
// Fills g.pieces (one per blocker piece) and returns the pair's total sidewall C.
inline double envSidewall(const Tech& t, const vector<Segment>& segs, const Segment& a, const Segment& b, PairGeom& g,
                          const vector<array<double, 4>>& blk, const BlockerFinder& find) {
    bool gapInX = (g.axis == 'x');
    double lo = gapInX ? g.y1 : g.x1, hi = gapInX ? g.y2 : g.x2;
    double acr1 = gapInX ? min(a.box.x1, b.box.x1) : min(a.box.y1, b.box.y1);   // far edge of one wire
    double acr2 = gapInX ? max(a.box.x2, b.box.x2) : max(a.box.y2, b.box.y2);   // far edge of the other
    vector<double> cuts{lo, hi};
    for (auto& q : blk) { cuts.push_back(q[0]); cuts.push_back(q[1]); }
    sort(cuts.begin(), cuts.end());
    vector<double> pts;
    for (double x : cuts)
        if (x >= lo - GEOM_EPS && x <= hi + GEOM_EPS && (pts.empty() || x > pts.back() + GEOM_EPS)) pts.push_back(min(max(x, lo), hi));
    // elementary intervals -> pieces with a constant blocker set
    struct Elem { double lo, hi; vector<int> set; };
    vector<Elem> pieces;
    for (size_t k = 0; k + 1 < pts.size(); ++k) {
        double m = 0.5 * (pts[k] + pts[k + 1]);
        vector<int> set;
        for (size_t q = 0; q < blk.size(); ++q)
            if (blk[q][0] <= m && m <= blk[q][1]) set.push_back((int)q);
        if (!pieces.empty() && pieces.back().set == set) pieces.back().hi = pts[k + 1];
        else pieces.push_back({pts[k], pts[k + 1], set});
    }
    int L = a.layer, nl = (int)t.layers.size();
    auto density = [&](int layer, double wlo, double whi) {
        if (layer < 0 || layer >= nl) return 0.0;
        Rect reg = gapInX ? Rect{acr1, wlo, acr2, whi} : Rect{wlo, acr1, whi, acr2};
        vector<Rect> rs;
        find(layer, reg, [&](int id) { rs.push_back(segs[id].box); });
        double ra = (reg.x2 - reg.x1) * (reg.y2 - reg.y1);
        return ra > 0 ? min(1.0, unionAreaIn(rs, reg) / ra) : 0.0;
    };
    g.pieces.clear();
    double total = 0, W = t.densityWindow > 0 ? t.densityWindow : 1e300;
    for (const Elem& p : pieces) {
        double len = p.hi - p.lo;
        if (len <= GEOM_EPS) continue;
        double span = 0;
        if (!p.set.empty()) {
            double s1 = 1e300, s2 = -1e300;
            for (int q : p.set) { s1 = min(s1, blk[q][2]); s2 = max(s2, blk[q][3]); }
            span = s2 - s1;
        }
        int n = max(1, (int)ceil(len / W - 1e-9));
        RunPiece rp;
        rp.lo = p.lo; rp.hi = p.hi; rp.span = span;
        for (int k = 0; k < n; ++k) {
            double wlo = p.lo + len * k / n, whi = p.lo + len * (k + 1) / n;
            double dB = density(L - 1, wlo, whi), dA = density(L + 1, wlo, whi);
            double cpu = capCouplingEnv(t, L, g.gap, dB, dA, g.wA, g.wB);
            if (span > 0) cpu *= capBlockedFraction(t, L, g.gap, span, dB, dA);
            rp.fF += cpu * (whi - wlo);
            rp.dBelow += dB * (whi - wlo) / len;
            rp.dAbove += dA * (whi - wlo) / len;
        }
        total += rp.fF;
        g.pieces.push_back(rp);
    }
    return total;
}

// Evaluates one candidate pair and adds it to the map. If sink is non-null, every facing pair is
// also recorded (including fully blocked ones, with C = 0) so the visualizer can show them.
inline void accumulate(CouplingMap& m, const Tech& t, const vector<Segment>& segs, int i, int j,
                       const BlockerFinder& find, vector<PairRec>* sink = nullptr) {
    if (segs[i].net == segs[j].net) return;   // a net does not couple to itself (the table path below must not either)
    PairGeom g;
    Coupling raw = pairCoupling(t, segs[i], segs[j], &g);
    if (t.interOn && gInter.loaded && abs(segs[i].layer - segs[j].layer) == 1) {
        PairGeom gi;
        double ci = interCoupling(gInter, t.layers, segs, find, segs[i], segs[j], &gi);
        if (ci >= 0) { raw.overlap = ci; g = gi; }   // table applies (crossing / parallel run); else the old formula
        else if (raw.overlap > 0) ++gIL.fallback;
    }
    if (raw.total() == 0) return;
    Coupling c = raw;
    vector<int> blockers;
    vector<array<double, 4>> blk;
    applyShielding(segs, segs[i], segs[j], g, c, blockers, find, &blk);
    if (raw.side > 0) {
        if (t.capEnvOn) {
            c.side = envSidewall(t, segs, segs[i], segs[j], g, blk, find);
            if (t.endOn && c.side > 0 && g.extent > 0 && !g.pieces.empty()) {   // ends with CAP_ENV (first test)
                double pu[2] = {raw.side / g.extent, raw.side / g.extent};
                if (t.endCapEnvLocal) {
                    auto first = min_element(g.pieces.begin(), g.pieces.end(), [](const RunPiece& x, const RunPiece& y) { return x.lo < y.lo; });
                    auto last = max_element(g.pieces.begin(), g.pieces.end(), [](const RunPiece& x, const RunPiece& y) { return x.hi < y.hi; });
                    pu[0] = first->hi > first->lo ? first->fF / (first->hi - first->lo) : 0;
                    pu[1] = last->hi > last->lo ? last->fF / (last->hi - last->lo) : 0;
                }
                addStretchEnds(segs, find, segs[i], segs[j], g, c, raw.side / g.extent, t.endEnvOn, pu);
            }
        } else {   // today's model: C spread evenly over the clear intervals
            double clearSum = 0;
            for (auto& iv : g.clear) clearSum += iv.second - iv.first;
            for (auto& iv : g.clear) {
                RunPiece rp;
                rp.lo = iv.first; rp.hi = iv.second;
                rp.fF = clearSum > 0 ? c.side * (iv.second - iv.first) / clearSum : 0;
                g.pieces.push_back(rp);
            }
            if (t.endOn && c.side > 0 && g.extent > 0)   // ends of the facing stretch (SAMELAYER_END)
                addStretchEnds(segs, find, segs[i], segs[j], g, c, raw.side / g.extent, t.endEnvOn);
        }
    }
    if (c.total() > 0) {
        NetPair key(min(segs[i].net, segs[j].net), max(segs[i].net, segs[j].net));
        Coupling& acc = m[key];
        acc.side += c.side;
        acc.overlap += c.overlap;
    }
    if (sink) {
        PairRec r;
        r.a = i;
        r.b = j;
        r.raw = raw;
        r.c = c;
        r.g = g;
        r.blockers = blockers;
        sink->push_back(r);
    }
}

// ---------------------------------------------------------------- duplicate crossings (INTERLAYER_DEDUP)
// One physical crossing can show up as several crossing shape pairs of the same two nets: a via landing pad on the
// end of a wire crosses the same upper wire as the wire itself, and thin slivers next to a shape cross it too.
// Each would get a full crossing value.  Rule: crossing records ('X', from the inter-layer table) of the same net
// pair and layer pair whose crossing areas overlap or touch form one spot; only the largest value in a spot is kept
// (ties: the lowest shape ids, so the tree and brute-force runs pick the same one), the others get c.overlap = 0
// and dup = true.  The coupling map is then rebuilt from the records.
struct DedupStats { long spots = 0, removed = 0; double removedFF = 0; };
DedupStats gDedup;

inline CouplingMap dedupeCrossings(vector<PairRec>& recs, const vector<Segment>& segs, DedupStats* st) {
    map<tuple<int, int, int>, vector<int>> groups;   // (net lo, net hi, lower layer) -> crossing record indices
    for (size_t k = 0; k < recs.size(); ++k) {
        const PairRec& r = recs[k];
        if (r.g.ilKind != 'X' || r.c.overlap <= 0) continue;
        const Segment& a = segs[r.a]; const Segment& b = segs[r.b];
        groups[make_tuple(min(a.net, b.net), max(a.net, b.net), min(a.layer, b.layer))].push_back((int)k);
    }
    for (auto& kv : groups) {
        vector<int>& ix = kv.second;
        if (ix.size() < 2) continue;
        int n = (int)ix.size();
        vector<int> par(n);
        for (int q = 0; q < n; ++q) par[q] = q;
        function<int(int)> root = [&](int x) { while (par[x] != x) x = par[x] = par[par[x]]; return x; };
        for (int p = 0; p < n; ++p)
            for (int q = p + 1; q < n; ++q) {
                const PairGeom& g1 = recs[ix[p]].g; const PairGeom& g2 = recs[ix[q]].g;
                double ox = min(g1.x2, g2.x2) - max(g1.x1, g2.x1), oy = min(g1.y2, g2.y2) - max(g1.y1, g2.y1);
                if (ox >= -1e-6 && oy >= -1e-6) par[root(p)] = root(q);
            }
        map<int, vector<int>> spots;
        for (int q = 0; q < n; ++q) spots[root(q)].push_back(ix[q]);
        for (auto& sp : spots) {
            if (sp.second.size() < 2) continue;
            auto better = [&](int x, int y) {   // true if record x should be kept over y
                double vx = recs[x].c.overlap, vy = recs[y].c.overlap;
                if (fabs(vx - vy) > 1e-12 * max(vx, vy)) return vx > vy;
                int lx = min(recs[x].a, recs[x].b), ly = min(recs[y].a, recs[y].b);
                if (lx != ly) return lx < ly;
                return max(recs[x].a, recs[x].b) < max(recs[y].a, recs[y].b);
            };
            int keep = sp.second[0];
            for (int x : sp.second) if (better(x, keep)) keep = x;
            if (st) ++st->spots;
            for (int x : sp.second) {
                if (x == keep) continue;
                if (st) { ++st->removed; st->removedFF += recs[x].c.overlap; }
                recs[x].c.overlap = 0;
                recs[x].dup = true;
            }
        }
    }
    CouplingMap m;
    for (const PairRec& r : recs) {
        if (r.c.total() <= 0) continue;
        const Segment& a = segs[r.a]; const Segment& b = segs[r.b];
        Coupling& acc = m[NetPair(min(a.net, b.net), max(a.net, b.net))];
        acc.side += r.c.side;
        acc.overlap += r.c.overlap;
    }
    return m;
}

// ---------------------------------------------------------------- extraction
long gTreeCandidates = 0, gBruteCandidates = 0;

CouplingMap extractWithTrees(const Tech& t, const vector<Segment>& segs, vector<QuadTree>& trees,
                             vector<PairRec>* sink = nullptr) {
    CouplingMap m;
    vector<PairRec> local;
    vector<PairRec>* recs = sink ? sink : &local;   // the duplicate check needs every pair record
    int nl = (int)trees.size();
    BlockerFinder find = [&](int layer, const Rect& r, const function<void(int)>& cb) {
        trees[layer].query(r, cb);
    };
    vector<int> cand;
    for (const Segment& s : segs) {
        int i = s.id;
        cand.clear();
        // same layer: neighbours within the halo; count each pair once (j > i)
        trees[s.layer].query(s.box.expanded(t.halo + GEOM_EPS), [&](int j) {
            if (j > i) cand.push_back(j);
        });
        // layer above: shapes overlapping this box (each cross-layer pair seen once, from the lower shape)
        if (s.layer + 1 < nl) {   // INTERLAYER ON: also side-by-side parallel runs, up to 1 um apart sideways
            double reach = (t.interOn && gInter.loaded) ? 1.0 + 2 * GEOM_EPS : 0.0;
            trees[s.layer + 1].query(reach > 0 ? s.box.expanded(reach) : s.box, [&](int j) { cand.push_back(j); });
        }
        // Evaluate only after the queries above have finished: slab blocking runs its own tree
        // queries, and a tree's visit stamps are not reentrant.
        for (int j : cand) {
            ++gTreeCandidates;
            accumulate(m, t, segs, i, j, find, recs);
        }
    }
    if (t.dedupOn) m = dedupeCrossings(*recs, segs, &gDedup);
    return m;
}

CouplingMap extractBrute(const Tech& t, const vector<Segment>& segs) {
    CouplingMap m;
    vector<PairRec> recs;
    BlockerFinder find = [&](int layer, const Rect& r, const function<void(int)>& cb) {
        for (const Segment& s : segs)
            if (s.layer == layer && overlapsClosed(s.box, r)) cb(s.id);
    };
    for (size_t i = 0; i < segs.size(); ++i)
        for (size_t j = i + 1; j < segs.size(); ++j) {
            if (abs(segs[i].layer - segs[j].layer) > 1) continue;
            ++gBruteCandidates;
            accumulate(m, t, segs, (int)i, (int)j, find, &recs);
        }
    if (t.dedupOn) m = dedupeCrossings(recs, segs, nullptr);
    return m;
}

bool sameResult(const CouplingMap& a, const CouplingMap& b) {
    if (a.size() != b.size()) return false;
    auto ia = a.begin();
    auto ib = b.begin();
    for (; ia != a.end(); ++ia, ++ib) {
        if (ia->first != ib->first) return false;
        double sa = ia->second.side, sb = ib->second.side;
        double oa = ia->second.overlap, ob = ib->second.overlap;
        if (fabs(sa - sb) > 1e-9 * max(1.0, fabs(sa))) return false;
        if (fabs(oa - ob) > 1e-9 * max(1.0, fabs(oa))) return false;
    }
    return true;
}

// ---------------------------------------------------------------- export
static string jsonEsc(const string& s) {
    string o;
    for (char c : s) {
        if (c == '"' || c == '\\') o += '\\';
        o += c;
    }
    return o;
}

bool writeSampex(const string& path, const Design& d, const Tech& t, const vector<QuadTree>& trees,
                 const CouplingMap& cm, const vector<PairRec>& pairs, const Connectivity& conn, const RCNet& rc) {
    FILE* f = fopen(path.c_str(), "w");
    if (!f) {
        fprintf(stderr, "error: cannot write '%s'\n", path.c_str());
        return false;
    }
    fprintf(f, "{\n\"design\":\"%s\",\n", jsonEsc(d.name).c_str());
    fprintf(f, "\"die\":[%.6f,%.6f,%.6f,%.6f],\n", d.die.x1, d.die.y1, d.die.x2, d.die.y2);
    fprintf(f, "\"layers\":[");
    for (size_t i = 0; i < t.layers.size(); ++i)
        fprintf(f, "%s\"%s\"", i ? "," : "", jsonEsc(t.layers[i].name).c_str());
    fprintf(f, "],\n\"layer_z\":[");  // [z_bottom, thickness] per layer, same order as "layers"
    for (size_t i = 0; i < t.layers.size(); ++i)
        fprintf(f, "%s[%.6f,%.6f]", i ? "," : "", t.layers[i].zBottom, t.layers[i].thickness);
    fprintf(f, "],\n\"halo\":%.6f,\n\"coupling_model\":\"%s\",\n", t.halo, t.useTable ? "table" : "analytic");
    // CAP_ENV: sidewall C from the v1 captable; the multi-blocker span rule is provisional (see envSidewall)
    fprintf(f, "\"cap_env\":%s,\n\"density_window\":%.6f,\n\"nets\":[", t.capEnvOn ? "true" : "false", t.densityWindow);
    for (size_t i = 0; i < d.netNames.size(); ++i)
        if (t.groundOn && i < gNetGround.size())
            fprintf(f, "%s{\"name\":\"%s\",\"supply\":%s,\"ground_fF\":%.9g}", i ? "," : "",
                    jsonEsc(d.netNames[i]).c_str(), d.netIsSupply[i] ? "true" : "false", gNetGround[i]);
        else
            fprintf(f, "%s{\"name\":\"%s\",\"supply\":%s}", i ? "," : "", jsonEsc(d.netNames[i]).c_str(),
                    d.netIsSupply[i] ? "true" : "false");
    fprintf(f, "],\n\"segments\":[\n");
    for (size_t i = 0; i < d.segs.size(); ++i) {
        const Segment& s = d.segs[i];
        fprintf(f, "%s{\"id\":%d,\"net\":%d,\"layer\":%d,\"via\":%s,\"llx\":%.6f,\"lly\":%.6f,\"wx\":%.6f,\"wy\":%.6f,"
                   "\"dir\":\"%c\",\"cx1\":%.6f,\"cy1\":%.6f,\"cx2\":%.6f,\"cy2\":%.6f,\"width\":%.6f,"
                   "\"via_inst\":%d,\"piece\":%d}",
                i ? ",\n" : "", s.id, s.net, s.layer, s.isVia ? "true" : "false", s.box.x1, s.box.y1,
                s.box.w(), s.box.h(), s.dir, s.cx1, s.cy1, s.cx2, s.cy2, s.width, s.viaInst, conn.piece[i]);
    }
    fprintf(f, "\n],\n\"layer_rsheet\":[");
    for (size_t i = 0; i < t.layers.size(); ++i) fprintf(f, "%s%.9g", i ? "," : "", t.layers[i].rsheet);
    fprintf(f, "],\n\"vias\":[");
    for (size_t i = 0; i < d.vias.size(); ++i) {
        const ViaInst& v = d.vias[i];
        double r = (v.nCuts > 0 && t.cutR.count(v.cutLayer)) ? t.cutR.at(v.cutLayer) / v.nCuts : 0;
        fprintf(f, "%s{\"id\":%d,\"name\":\"%s\",\"net\":%d,\"x\":%.6f,\"y\":%.6f,\"ncuts\":%d,\"r_ohm\":%.9g,\"pads\":[",
                i ? "," : "", v.id, jsonEsc(v.name).c_str(), v.net, v.x, v.y, v.nCuts, r);
        for (size_t k = 0; k < v.pads.size(); ++k) fprintf(f, "%s%d", k ? "," : "", v.pads[k]);
        fprintf(f, "]}");
    }
    fprintf(f, "],\n\"connectivity\":{\"n_pieces\":%d,\"piece_net\":[", conn.nPieces);
    for (int p = 0; p < conn.nPieces; ++p) fprintf(f, "%s%d", p ? "," : "", conn.pieceNet[p]);
    fprintf(f, "],\"shorts\":[");
    for (size_t i = 0; i < conn.shorts.size(); ++i) fprintf(f, "%s[%d,%d]", i ? "," : "", conn.shorts[i].a, conn.shorts[i].b);
    fprintf(f, "]},\n\"rc\":{\"nodes\":[");
    for (size_t i = 0; i < rc.nodes.size(); ++i) {
        const RCNode& n = rc.nodes[i];
        fprintf(f, "%s{\"id\":%d,\"x\":%.6f,\"y\":%.6f,\"layer\":%d,\"net\":%d,\"piece\":%d}", i ? "," : "", n.id, n.x, n.y, n.layer, n.net, n.piece);
    }
    fprintf(f, "],\"res\":[");
    for (size_t i = 0; i < rc.res.size(); ++i) {
        const RCRes& r = rc.res[i];
        fprintf(f, "%s{\"a\":%d,\"b\":%d,\"ohm\":%.9g,\"seg\":%d,\"via\":%d,\"x1\":%.6f,\"y1\":%.6f,\"x2\":%.6f,\"y2\":%.6f,\"len\":%.6f,\"width\":%.6f,\"layer\":%d}",
                i ? "," : "", r.a, r.b, r.ohm, r.seg, r.via, r.x1, r.y1, r.x2, r.y2, r.len, r.width, r.layer);
    }
    fprintf(f, "],\"caps\":[");
    for (size_t i = 0; i < rc.caps.size(); ++i) {
        const RCCap& cp = rc.caps[i];
        fprintf(f, "%s{\"a\":%d,\"b\":%d,\"fF\":%.9g,\"pair\":%d,\"kind\":\"%s\"}", i ? "," : "", cp.a, cp.b, cp.fF,
                cp.pair, cp.kind == 's' ? "side" : "overlap");
    }
    fprintf(f, "]},\n\"trees\":[\n");
    for (size_t i = 0; i < trees.size(); ++i) {
        fprintf(f, "%s{\"layer\":%zu,\"nodes\":", i ? ",\n" : "", i);
        trees[i].writeNodesJson(f);
        fprintf(f, "}");
    }
    fprintf(f, "\n],\n\"coupling\":[");
    bool first = true;
    for (auto& kv : cm) {
        fprintf(f, "%s{\"a\":%d,\"b\":%d,\"side_fF\":%.9g,\"overlap_fF\":%.9g}", first ? "" : ",",
                kv.first.first, kv.first.second, kv.second.side, kv.second.overlap);
        first = false;
    }
    // One entry per contributing shape pair: which two shapes, what kind, and the slab between them
    fprintf(f, "],\n\"pairs\":[\n");
    for (size_t i = 0; i < pairs.size(); ++i) {
        const PairRec& r = pairs[i];
        bool side = r.raw.side > 0;  // classify from the raw value: a fully blocked pair has final C = 0
        fprintf(f,
                "%s{\"a\":%d,\"b\":%d,\"type\":\"%s\",\"fF\":%.9g,\"raw_fF\":%.9g,\"gap\":%.6f,\"extent\":%.6f,"
                "\"clear\":%.6f,\"axis\":\"%c\",\"box\":[%.6f,%.6f,%.6f,%.6f,%.6f,%.6f],\"blockers\":[",
                i ? ",\n" : "", r.a, r.b, side ? "side" : "overlap", r.c.total(), r.raw.total(), r.g.gap,
                r.g.extent, r.g.clearRun, r.g.axis, r.g.x1, r.g.y1, r.g.z1, r.g.x2, r.g.y2, r.g.z2);
        for (size_t k = 0; k < r.blockers.size(); ++k) fprintf(f, "%s%d", k ? "," : "", r.blockers[k]);
        fprintf(f, "],\"clear_iv\":[");  // unblocked stretches of the run, along the facing walls
        for (size_t k = 0; k < r.g.clear.size(); ++k)
            fprintf(f, "%s[%.6f,%.6f]", k ? "," : "", r.g.clear[k].first, r.g.clear[k].second);
        // pieces the RC network puts caps on: [lo, hi, density below, density above, blocker span, fF]
        fprintf(f, "],\"pieces\":[");
        for (size_t k = 0; k < r.g.pieces.size(); ++k) {
            const RunPiece& q = r.g.pieces[k];
            fprintf(f, "%s[%.6f,%.6f,%.6f,%.6f,%.6f,%.9g]", k ? "," : "", q.lo, q.hi, q.dBelow, q.dAbove, q.span, q.fF);
        }
        fprintf(f, "]}");
    }
    fprintf(f, "\n]\n}\n");
    fclose(f);
    return true;
}

// ---------------------------------------------------------------- main
// usage: pex [design.def] [tech.cfg] [out.sampex] [--model=analytic|table] [--merge=on|off] [--min-run=um]
//            [--cap-env=on|off] [--interlayer=on|off] [--arm=on|off] [--dedup=on|off] [--ground=on|off]
//            [--halo=um]   (overrides HALO: how far sideways same-layer neighbours are looked for)
//            [--ends=on|off]  (overrides SAMELAYER_END: extra coupling at the ends of same-layer facing stretches)
//            [--end-env=on|off]  (overrides SAMELAYER_END_ENV: v2, scale the ends by their surroundings)
//            [--ground-mirror=on|off]  (overrides GROUND_MIRROR)
//            [--end-capenv=local|none]  (overrides SAMELAYER_END_CAPENV: ends with CAP_ENV ON)
//   --model overrides COUPLING_MODEL from the tech file, handy for comparing the two on the same design.
int main(int argc, char** argv) {
    vector<string> pos;
    string modelOverride, mergeOverride, minRunOverride, capEnvOverride, interOverride, armOverride, dedupOverride, groundOverride, haloOverride, endsOverride, endEnvOverride, gMirrorOverride, endCapEnvOverride;
    for (int i = 1; i < argc; ++i) {
        string a = argv[i];
        if (a.rfind("--model=", 0) == 0) modelOverride = a.substr(8);
        else if (a.rfind("--merge=", 0) == 0) mergeOverride = a.substr(8);
        else if (a.rfind("--min-run=", 0) == 0) minRunOverride = a.substr(10);
        else if (a.rfind("--cap-env=", 0) == 0) capEnvOverride = a.substr(10);
        else if (a.rfind("--interlayer=", 0) == 0) interOverride = a.substr(13);
        else if (a.rfind("--arm=", 0) == 0) armOverride = a.substr(6);
        else if (a.rfind("--dedup=", 0) == 0) dedupOverride = a.substr(8);
        else if (a.rfind("--ground=", 0) == 0) groundOverride = a.substr(9);
        else if (a.rfind("--ground-model=", 0) == 0) {
            fprintf(stderr, "error: --ground-model was removed (ground model v1 is shelved; v3 is the only model)\n");
            return 1;
        }
        else if (a.rfind("--end-capenv=", 0) == 0) endCapEnvOverride = a.substr(13);
        else if (a.rfind("--ground-mirror=", 0) == 0) gMirrorOverride = a.substr(16);
        else if (a.rfind("--halo=", 0) == 0) haloOverride = a.substr(7);
        else if (a.rfind("--ends=", 0) == 0) endsOverride = a.substr(7);
        else if (a.rfind("--end-env=", 0) == 0) endEnvOverride = a.substr(10);
        else if (a.rfind("--", 0) == 0) {
            fprintf(stderr, "error: unknown option '%s'\nusage: pex [design.def] [tech.cfg] [out.sampex] [--model=analytic|table] [--merge=on|off] [--min-run=um] [--cap-env=on|off] [--interlayer=on|off] [--arm=on|off] [--dedup=on|off] [--ground=on|off] [--ground-mirror=on|off] [--end-capenv=local|none] [--halo=um] [--ends=on|off] [--end-env=on|off]\n",
                    a.c_str());
            return 1;
        } else pos.push_back(a);
    }
    string defPath = pos.size() > 0 ? pos[0] : "test.def";
    string techPath = pos.size() > 1 ? pos[1] : "tech.cfg";
    string outPath = pos.size() > 2 ? pos[2] : "out.sampex";

    Tech tech;
    if (!loadTech(techPath, tech)) return 1;
    if (!modelOverride.empty()) {
        if (modelOverride == "table") tech.useTable = true;
        else if (modelOverride == "analytic") tech.useTable = false;
        else {
            fprintf(stderr, "error: --model must be analytic or table, got '%s'\n", modelOverride.c_str());
            return 1;
        }
        if (!checkCouplingModel(tech)) return 1;
    }
    if (!minRunOverride.empty()) {
        char* endp = nullptr;
        double v = strtod(minRunOverride.c_str(), &endp);
        if (*endp != 0 || !(v >= 0)) {
            fprintf(stderr, "error: --min-run must be a length in um >= 0, got '%s'\n", minRunOverride.c_str());
            return 1;
        }
        tech.minRun = v;
    }
    if (!haloOverride.empty()) {
        char* endp = nullptr;
        double v = strtod(haloOverride.c_str(), &endp);
        if (*endp != 0 || !(v > 0)) {
            fprintf(stderr, "error: --halo must be a length in um > 0, got '%s'\n", haloOverride.c_str());
            return 1;
        }
        tech.halo = v;
        if (!checkCouplingModel(tech)) return 1;   // notes a table that ends below the new HALO
    }
    if (!mergeOverride.empty()) {
        if (mergeOverride == "on") tech.mergeFragments = true;
        else if (mergeOverride == "off") tech.mergeFragments = false;
        else {
            fprintf(stderr, "error: --merge must be on or off, got '%s'\n", mergeOverride.c_str());
            return 1;
        }
    }
    if (!capEnvOverride.empty()) {
        if (capEnvOverride == "on") tech.capEnvOn = true;
        else if (capEnvOverride == "off") tech.capEnvOn = false;
        else {
            fprintf(stderr, "error: --cap-env must be on or off, got '%s'\n", capEnvOverride.c_str());
            return 1;
        }
    }
    if (!interOverride.empty()) {
        if (interOverride == "on") tech.interOn = true;
        else if (interOverride == "off") tech.interOn = false;
        else {
            fprintf(stderr, "error: --interlayer must be on or off, got '%s'\n", interOverride.c_str());
            return 1;
        }
    }
    if (tech.interOn) {
        if (tech.interlayerPath.empty()) {
            fprintf(stderr, "error: INTERLAYER ON needs an INTERLAYER_FILE line in the tech file\n");
            return 1;
        }
        if (!loadInterlayer(tech.interlayerPath, tech.layers, gInter)) return 1;
    }
    if (!armOverride.empty()) {
        if (armOverride == "on") tech.armOn = true;
        else if (armOverride == "off") tech.armOn = false;
        else {
            fprintf(stderr, "error: --arm must be on or off, got '%s'\n", armOverride.c_str());
            return 1;
        }
    }
    if (!dedupOverride.empty()) {
        if (dedupOverride == "on") tech.dedupOn = true;
        else if (dedupOverride == "off") tech.dedupOn = false;
        else {
            fprintf(stderr, "error: --dedup must be on or off, got '%s'\n", dedupOverride.c_str());
            return 1;
        }
    }
    if (!tech.interOn) tech.dedupOn = false;   // only table crossings are checked
    if (!groundOverride.empty()) {
        if (groundOverride == "on") tech.groundOn = true;
        else if (groundOverride == "off") tech.groundOn = false;
        else {
            fprintf(stderr, "error: --ground must be on or off, got '%s'\n", groundOverride.c_str());
            return 1;
        }
    }
    if (!gMirrorOverride.empty()) {
        if (gMirrorOverride == "on") tech.groundMirror = true;
        else if (gMirrorOverride == "off") tech.groundMirror = false;
        else { fprintf(stderr, "error: --ground-mirror must be on or off, got '%s'\n", gMirrorOverride.c_str()); return 1; }
    }
    if (tech.groundOn) {
        if (tech.groundV3Path.empty()) {
            fprintf(stderr, "error: GROUND ON needs a GROUND_V3_FILE line in the tech file\n");
            return 1;
        }
        if (!loadGroundV3(tech.groundV3Path, tech.layers, gGnd3)) return 1;
    }
    if (!endsOverride.empty()) {
        if (endsOverride == "on") tech.endOn = true;
        else if (endsOverride == "off") tech.endOn = false;
        else {
            fprintf(stderr, "error: --ends must be on or off, got '%s'\n", endsOverride.c_str());
            return 1;
        }
    }
    if (!endEnvOverride.empty()) {
        if (endEnvOverride == "on") tech.endEnvOn = true;
        else if (endEnvOverride == "off") tech.endEnvOn = false;
        else {
            fprintf(stderr, "error: --end-env must be on or off, got '%s'\n", endEnvOverride.c_str());
            return 1;
        }
    }
    if (!endCapEnvOverride.empty()) {
        if (endCapEnvOverride == "local") tech.endCapEnvLocal = true;
        else if (endCapEnvOverride == "none") tech.endCapEnvLocal = false;
        else { fprintf(stderr, "error: --end-capenv must be local or none, got '%s'\n", endCapEnvOverride.c_str()); return 1; }
    }
    if (tech.endOn) {
        if (tech.endPath.empty()) {
            fprintf(stderr, "error: SAMELAYER_END ON needs a SAMELAYER_END_FILE line in the tech file\n");
            return 1;
        }
        if (!loadEndTable(tech.endPath, tech.layers, gEnd)) return 1;
        if (tech.endEnvOn && !gEnd.hasEnv) {
            fprintf(stderr, "error: SAMELAYER_END_ENV ON but %s has no ENDINLINE / ENDFAR blocks "
                            "(write it with end_combo_study.py --write)\n", tech.endFile.c_str());
            return 1;
        }
    }
    if (!tech.endOn) tech.endEnvOn = false;
    if (tech.interOn && tech.armOn) {
        if (tech.armPath.empty()) {
            fprintf(stderr, "error: INTERLAYER_ARM ON needs an INTERLAYER_ARM_FILE line in the tech file\n");
            return 1;
        }
        if (!loadInterlayerArm(tech.armPath, tech.layers, gInter)) return 1;
        gInter.armOn = true;
    }
    if (tech.capEnvOn && !tech.useTable) {
        fprintf(stderr, "error: CAP_ENV ON needs COUPLING_MODEL TABLE (the v1 captable)\n");
        return 1;
    }
    printf("Coupling model: %s", tech.useTable ? "TABLE" : "ANALYTIC (parallel-plate formula)");
    if (tech.useTable) printf("  (%s)", tech.captableFile.c_str());
    if (tech.capEnvOn) printf("  CAP_ENV ON (density window %g um; multi-blocker span rule is PROVISIONAL)", tech.densityWindow);
    printf("\n");
    if (tech.interOn)
        printf("Inter-layer coupling: TABLE (%s): %zu crossing and %zu parallel layer pairs; other adjacent pairs and via pads: eps*area/gap\n",
               tech.interlayerFile.c_str(), gInter.cross.size(), gInter.par.size());
    if (tech.interOn)
        printf("Crossing arm factors: %s\n", gInter.armOn ? ("ON (" + tech.armFile + ")").c_str() : "OFF");
    if (tech.interOn) printf("Duplicate crossings (INTERLAYER_DEDUP): %s\n", tech.dedupOn ? "ON" : "OFF");
    printf("Same-layer stretch ends (SAMELAYER_END): %s%s\n", tech.endOn ? ("ON (" + tech.endFile + ")").c_str() : "OFF",
           tech.endOn ? (tech.endEnvOn ? ", surroundings (SAMELAYER_END_ENV) ON" : ", surroundings OFF (v1)") : "");
    if (tech.endOn && tech.capEnvOn)
        printf("  with CAP_ENV ON: per-um value at the ends = %s (SAMELAYER_END_CAPENV; first test, ends not studied under planes)\n",
               tech.endCapEnvLocal ? "CAP_ENV's at each end (LOCAL)" : "unshielded (NONE)");
    if (tech.groundOn)
        printf("Ground (substrate) capacitance: ON, model v3 (%s), mirror %s\n", tech.groundV3File.c_str(),
               tech.groundMirror ? "ON" : "OFF");
    else
        printf("Ground (substrate) capacitance: OFF\n");
    if (!tech.interOn)
        printf("Inter-layer coupling: eps*area/gap (INTERLAYER OFF)\n");

    Design design;
    DefParser parser(tech, design);
    if (!parser.parseFile(defPath)) return 1;
    if (design.segs.empty()) {
        fprintf(stderr, "error: no routing shapes found on tech layers\n");
        return 1;
    }

    if (tech.mergeFragments) {
        MergeStats ms = mergeFragments(design);
        printf("Fragment merge: ON  -> %d wires became %d (%d fragmented cluster%s rebuilt)\n", ms.wiresBefore,
               ms.wiresAfter, ms.clustersMerged, ms.clustersMerged == 1 ? "" : "s");
    } else {
        printf("Fragment merge: OFF (wires used exactly as in the DEF)\n");
    }

    // Tree bounds: die area united with every shape (shapes may stick out of the die)
    Rect bounds = design.die;
    for (const Segment& s : design.segs) {
        bounds.x1 = min(bounds.x1, s.box.x1);
        bounds.y1 = min(bounds.y1, s.box.y1);
        bounds.x2 = max(bounds.x2, s.box.x2);
        bounds.y2 = max(bounds.y2, s.box.y2);
    }
    bounds = bounds.expanded(0.01);

    printf("Design %s: %zu nets, %zu shapes, %zu layers, dbu=%g\n", design.name.c_str(), design.netNames.size(),
           design.segs.size(), tech.layers.size(), design.dbu);

    vector<QuadTree> trees;
    for (size_t L = 0; L < tech.layers.size(); ++L) trees.emplace_back(bounds, &design.segs, 8, 10);
    for (const Segment& s : design.segs) trees[s.layer].insert(s.id);

    printf("\nQuad tree stats (capacity 8, max depth 10):\n");
    for (size_t L = 0; L < trees.size(); ++L) {
        auto st = trees[L].stats();
        printf("  %-6s nodes=%d leaves=%d maxDepth=%d avg/leaf=%.2f max/leaf=%d dupFactor=%.2f\n",
               tech.layers[L].name.c_str(), st.nodes, st.leaves, st.maxDepth, st.avgPerLeaf, st.maxPerLeaf,
               st.dupFactor);
    }

    auto t0 = chrono::steady_clock::now();
    vector<PairRec> pairRecs;
    Connectivity conn = buildConnectivity(design, trees);
    reportConnectivity(design, tech, conn);
    printf("  validation vs brute force: %s\n", sameConnectivity(conn, buildConnectivityBrute(design)) ? "PASS" : "FAIL");

    CouplingMap viaTree = extractWithTrees(tech, design.segs, trees, &pairRecs);
    if (tech.groundOn) {
        ILFinder gfind = [&](int layer, const Rect& r, const function<void(int)>& cb) { trees[layer].query(r, cb); };
        gNetGround = computeGroundV3(gGnd3, tech.layers, design.segs, gfind, design.die, tech.groundMirror,
                                     (int)design.netNames.size(), true);
    }
    RCNet rcnet = buildRC(design, tech, conn, pairRecs);
    reportRC(design, tech, rcnet);
    printf("  graph check (one resistor component per piece): %s\n", checkRC(design, conn, rcnet) ? "PASS" : "FAIL");
    {
        double worst = 0;
        bool okc = checkCaps(design, rcnet, viaTree, &worst);
        printf("  cap check (caps in the network add up to the extracted coupling, per net pair): %s  (worst rel diff %.1e)\n",
               okc ? "PASS" : "FAIL", worst);
    }
    auto t1 = chrono::steady_clock::now();
    CouplingMap brute = extractBrute(tech, design.segs);
    auto t2 = chrono::steady_clock::now();

    bool ok = sameResult(viaTree, brute);
    if (tech.groundOn) {
        ILFinder bfind = [&](int layer, const Rect& r, const function<void(int)>& cb) {
            for (const Segment& s : design.segs)
                if (s.layer == layer && overlapsClosed(s.box, r)) cb(s.id);
        };
        vector<double> gb =
            computeGroundV3(gGnd3, tech.layers, design.segs, bfind, design.die, tech.groundMirror, (int)design.netNames.size(), false);
        bool gok = gb.size() == gNetGround.size();
        for (size_t i = 0; gok && i < gb.size(); ++i)
            if (fabs(gb[i] - gNetGround[i]) > 1e-9 * max(1.0, fabs(gb[i]))) gok = false;
        ok = ok && gok;
        double tot = 0;
        for (double v : gNetGround) tot += v;
        printf("\nGround (v3): %ld pieces, %.4f fF in total (isolated value %.4f fF: surroundings keep %.0f%%)"
               "; tree vs brute force: %s\n", gG3.pieces, tot, gG3.sumIso,
               gG3.sumIso > 0 ? 100 * tot / gG3.sumIso : 0.0, gok ? "PASS" : "FAIL");
    }
    if (tech.interOn)
        printf("\nInter-layer table: %ld crossings, %ld parallel runs evaluated (tree + brute), %ld overlaps by the old formula\n",
               gIL.cross, gIL.par, gIL.fallback);
    if (tech.dedupOn)
        printf("Duplicate crossings: %ld spots with more than one crossing shape pair, %ld shape pairs set to 0 "
               "(%.4f fF removed)\n", gDedup.spots, gDedup.removed, gDedup.removedFF);
    if (gInter.armOn && gILArm.n)
        printf("Crossing arm factors: %ld crossings, %ld shortened, mean factor %.3f (tree + brute)\n",
               gILArm.n, gILArm.shortened, gILArm.sumAlpha / gILArm.n);
    if (tech.endOn)
        printf("Same-layer stretch ends: %ld facing pairs, %ld ends where both stop, %ld where one wire goes on; "
               "skipped %ld (both go on) and %ld (blocked); %+.4f fF added, %+.4f fF taken (%ld clamped) (tree + brute)\n",
               gEndSt.pairs, gEndSt.endsStop, gEndSt.endsOn, gEndSt.skipBoth, gEndSt.skipBlocked, gEndSt.fF,
               gEndSt.fFneg, gEndSt.clamped);
    if (tech.endOn && tech.endEnvOn)
        printf("  surroundings: metal past the end at %ld ends, far-side neighbour at %ld; the ends alone would add "
               "%+.4f fF (tree + brute)\n", gEndSt.envInline, gEndSt.envFar, gEndSt.fFalone);
    printf("\nValidation vs brute force: %s\n", ok ? "PASS (identical)" : "FAIL (mismatch!)");
    printf("  candidate pairs evaluated: tree=%ld  brute=%ld\n", gTreeCandidates, gBruteCandidates);
    printf("  time: tree=%.3f ms  brute=%.3f ms\n", chrono::duration<double, milli>(t1 - t0).count(),
           chrono::duration<double, milli>(t2 - t1).count());

    // Table, largest first
    vector<pair<NetPair, Coupling>> rows(viaTree.begin(), viaTree.end());
    sort(rows.begin(), rows.end(), [](auto& a, auto& b) { return a.second.total() > b.second.total(); });
    printf("\nCoupling capacitance per net pair (fF)   [* = involves a supply net]\n");
    printf("  %-8s %-8s %12s %12s %12s\n", "netA", "netB", "sidewall", "overlap", "total");
    for (auto& r : rows) {
        bool sup = design.netIsSupply[r.first.first] || design.netIsSupply[r.first.second];
        printf("  %-8s %-8s %12.6f %12.6f %12.6f %s\n", design.netNames[r.first.first].c_str(),
               design.netNames[r.first.second].c_str(), r.second.side, r.second.overlap, r.second.total(),
               sup ? "*" : "");
    }

    // What slab blocking changed: raw = every facing pair counted (the old behaviour)
    map<NetPair, double> rawSum;
    int fullyBlocked = 0, partlyBlocked = 0;
    for (const PairRec& r : pairRecs) {
        rawSum[NetPair(min(design.segs[r.a].net, design.segs[r.b].net),
                       max(design.segs[r.a].net, design.segs[r.b].net))] += r.raw.total();
        if (r.dup) continue;   // counted in the duplicate-crossing line instead
        if (r.raw.total() > 0 && r.c.total() == 0) ++fullyBlocked;
        else if (r.c.total() < r.raw.total() * (1 - 1e-12)) ++partlyBlocked;
    }
    if (tech.capEnvOn) {  // nothing is removed: blocked pieces keep a fraction, and density below/above changes c too
        printf("\nCAP_ENV effect (raw = no layers below/above and no blocking; final = with CAP_ENV):\n");
        printf("  %-8s %-8s %12s %12s %9s\n", "netA", "netB", "raw", "final", "change");
    } else {
        printf("\nSlab blocking (raw = every facing pair counted; final = blocked runs removed):\n");
        printf("  %-8s %-8s %12s %12s %9s\n", "netA", "netB", "raw", "final", "removed");
    }
    for (auto& r : rows) {
        double raw = rawSum[r.first];
        printf("  %-8s %-8s %12.6f %12.6f %8.1f%%\n", design.netNames[r.first.first].c_str(),
               design.netNames[r.first.second].c_str(), raw, r.second.total(),
               raw > 0 ? 100.0 * (raw - r.second.total()) / raw : 0.0);
    }
    if (tech.capEnvOn) {
        int withBlk = 0, envOnly = 0;  // pairs with a blocked piece; pairs changed by density alone
        for (const PairRec& r : pairRecs) {
            bool blk = false;
            for (const RunPiece& pc : r.g.pieces) blk = blk || pc.span > 0;
            if (blk) ++withBlk;
            else if (fabs(r.c.total() - r.raw.total()) > 1e-12 * r.raw.total()) ++envOnly;
        }
        printf("  pairs with a blocked piece: %d, changed by density only: %d, total facing pairs: %zu\n", withBlk,
               envOnly, pairRecs.size());
    } else {
        printf("  pairs fully blocked: %d, partly blocked: %d, total facing pairs: %zu\n", fullyBlocked, partlyBlocked,
               pairRecs.size());
    }

    printf("\nContributing shape pairs recorded: %zu\n", pairRecs.size());
    if (writeSampex(outPath, design, tech, trees, viaTree, pairRecs, conn, rcnet)) printf("\nWrote %s\n", outPath.c_str());
    return ok ? 0 : 2;
}