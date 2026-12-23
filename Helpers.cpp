// Helpers.cpp -- geometry types, tech config, DEF parser.
// Included directly by Pex_Test.cpp (unity build). Do NOT compile this file on its own.
#pragma once

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>

using namespace std;

// ---------------------------------------------------------------- constants
// Vacuum permittivity in fF/um  (8.854e-12 F/m = 8.854e-18 F/um = 8.854e-3 fF/um)
const double EPS0_FF_PER_UM = 8.854e-3;
const double GEOM_EPS = 1e-9;  // um, tolerance for geometric comparisons

// ---------------------------------------------------------------- geometry
struct Rect {
    double x1 = 0, y1 = 0, x2 = 0, y2 = 0;  // x1<=x2, y1<=y2, microns
    double w() const { return x2 - x1; }
    double h() const { return y2 - y1; }
    Rect expanded(double d) const { return Rect{x1 - d, y1 - d, x2 + d, y2 + d}; }
};

inline Rect normRect(double a, double b, double c, double d) {
    return Rect{min(a, c), min(b, d), max(a, c), max(b, d)};
}

// Closed-interval overlap (touching counts). Used by the quad tree.
inline bool overlapsClosed(const Rect& a, const Rect& b) {
    return a.x1 <= b.x2 && b.x1 <= a.x2 && a.y1 <= b.y2 && b.y1 <= a.y2;
}

struct Segment {
    int id = -1;
    int net = -1;
    int layer = -1;      // index into Tech::layers
    bool isVia = false;  // true if this shape came from a via definition
    Rect box;            // metal rectangle, microns

    // The wire as the DEF describes it: a centreline plus a width. Direction is what tells us which
    // side of the rectangle is the length (current flows along it) and which is the width.
    char dir = 'N';                              // 'H' horizontal wire, 'V' vertical wire, 'N' none (a via pad)
    double cx1 = 0, cy1 = 0, cx2 = 0, cy2 = 0;   // centreline end points (um), (cx1,cy1) is the lower/left end;
                                                 // for a via pad both ends are the via centre
    double width = 0;                            // um, across the direction (wires only)
    int viaInst = -1;                            // index into Design::vias for via pads, -1 for wires

    double length() const { return fabs(cx2 - cx1) + fabs(cy2 - cy1); }  // um, along the centreline
};

// ---------------------------------------------------------------- technology
struct Layer {
    string name;
    double zBottom = 0, thickness = 0, minSpacing = 0, defWidth = 0;  // um
    double rsheet = 0;  // sheet resistance, ohm per square (RSHEET line in the tech file); 0 = not given
};

// Same-layer sidewall coupling per um of parallel run, as a function of edge spacing, for ONE layer.
// A real captable comes from a field solver. Rows are (spacing, fF/um), spacing strictly ascending.
// A layer's table is either width-independent (WIDTH ANY: one curve per state) or has a width axis (one curve
// per state and width, see capCurveAt / capPairState).
//
// Lookup rules (at()):
//   spacing inside [first, last] row : interpolate linearly in log-log space. Coupling falls roughly as
//                                      1/spacing, which is a straight line in log-log, so this is exact
//                                      for a pure power law and a good fit for real curves.
//   spacing above the last row       : 0 (no coupling; the last row acts as a cutoff, like HALO)
//   spacing below the first row      : clamp to the first row's value, with one warning
//   a row value of 0                 : that segment falls back to linear interpolation (log of 0 is undefined)
struct CapCurve {
    string layerName;
    vector<double> s;  // spacings (um), strictly ascending
    vector<double> c;  // coupling per um of run (fF/um), >= 0
    mutable bool warnedLow = false;

    bool empty() const { return s.empty(); }

    double at(double spacing) const {
        if (spacing > s.back() * (1 + 1e-9)) return 0.0;
        if (spacing <= s.front()) {
            if (spacing < s.front() * (1 - 1e-9) && !warnedLow) {
                warnedLow = true;
                fprintf(stderr,
                        "warning: layer %s: spacing %.4f um is below the table's first row (%.4f um); "
                        "clamping to that row (shown once)\n",
                        layerName.c_str(), spacing, s.front());
            }
            return c.front();
        }
        size_t hi = (size_t)(upper_bound(s.begin(), s.end(), spacing) - s.begin());  // first row with s > spacing
        if (hi >= s.size()) return c.back();                                        // spacing == last row
        size_t lo = hi - 1;
        if (c[lo] > 0 && c[hi] > 0) {
            double u = (log(spacing) - log(s[lo])) / (log(s[hi]) - log(s[lo]));
            return exp(log(c[lo]) + u * (log(c[hi]) - log(c[lo])));
        }
        double u = (spacing - s[lo]) / (s[hi] - s[lo]);
        return c[lo] + u * (c[hi] - c[lo]);
    }
};

// ---------------------------------------------------------------------------------------------------------------
// Captable v1 (study_v1 results): the coupling of a pair depends on what is on the NEAREST layer below and the
// NEAREST layer above (layers further away changed it by <= 1.4%).  Four vertical states, each its own curve:
enum CapEnv { ENV_NONE = 0, ENV_BELOW = 1, ENV_ABOVE = 2, ENV_BOTH = 3 };
inline const char* capEnvName(int e) {
    static const char* n[4] = {"NONE", "BELOW", "ABOVE", "BOTH"};
    return (e >= 0 && e < 4) ? n[e] : "?";
}
inline int capEnvFromName(const string& s) {
    for (int e = 0; e < 4; ++e)
        if (s == capEnvName(e)) return e;
    return -1;
}

// f(density): a partly filled neighbour layer moves the coupling this fraction of the way from the NONE curve to
// the solid-layer curve:  c = c_none - f(density) * (c_none - c_solid).  The study found f the same at every
// spacing (0.55 / 0.81 / 0.94 at 12.5 / 25 / 50% metal), so one small curve per layer and direction is enough.
// Rows (density, f), density in [0,1] strictly ascending, f in [0,1]; linear interpolation, clamped at the ends.
// No DENSITY block = present/absent only: f = 1 for any density > 0, 0 for none.
struct DensityCurve {
    vector<double> d, f;
    bool empty() const { return d.empty(); }
    double at(double x) const {
        if (x <= 0) return 0.0;
        if (d.empty()) return 1.0;
        if (x <= d.front()) return f.front();
        if (x >= d.back()) return f.back();
        size_t hi = (size_t)(upper_bound(d.begin(), d.end(), x) - d.begin()), lo = hi - 1;
        return f[lo] + (x - d[lo]) / (d[hi] - d[lo]) * (f[hi] - f[lo]);
    }
};

// BLOCKTABLE: the fraction of the unblocked coupling (same spacing, same vertical state) that survives when a
// same-layer wire of width bw sits between the pair.  Full grid spacing x blocker width; bilinear interpolation,
// clamped to the grid at the edges.  Blocker position is not an axis (study_v1: <= 1.5% effect).
struct BlockTable {
    vector<double> s, w;  // grid axes, ascending
    vector<double> frac;  // frac[i * w.size() + j] at (s[i], w[j])
    bool empty() const { return frac.empty(); }
    double at(double sp, double bw) const {
        auto axis = [](const vector<double>& a, double x, size_t& lo, double& u) {
            if (a.size() == 1 || x <= a.front()) { lo = 0; u = 0; return; }
            if (x >= a.back()) { lo = a.size() - 2; u = 1; return; }
            size_t hi = (size_t)(upper_bound(a.begin(), a.end(), x) - a.begin());
            lo = hi - 1; u = (x - a[lo]) / (a[hi] - a[lo]);
        };
        size_t i, j; double u, v;
        axis(s, sp, i, u); axis(w, bw, j, v);
        size_t W = w.size();
        auto F = [&](size_t a, size_t b) { return frac[min(a, s.size() - 1) * W + min(b, W - 1)]; };
        return (1 - u) * (1 - v) * F(i, j) + u * (1 - v) * F(i + 1, j) + (1 - u) * v * F(i, j + 1) + u * v * F(i + 1, j + 1);
    }
};

// Everything the v1 captable holds for one layer.
struct LayerCapTables {
    CapCurve env[4];            // unblocked coupling curve per vertical state (WIDTH ANY)
    map<double, CapCurve> envW[4];  // width axis: curve per (state, wire width); empty for WIDTH ANY tables
    int widthMode = -1;         // -1 = no CAPTABLE yet, 0 = WIDTH ANY, 1 = numeric widths
    bool hasEnv[4] = {false, false, false, false};
    bool legacy = false;        // the layer's table had no ENV tag: one curve used for every state
    DensityCurve dens[2];       // [0] = nearest layer below, [1] = nearest layer above
    BlockTable blk[4];          // per vertical state
    // A missing state falls back to the closest one present: BOTH -> BELOW -> ABOVE -> NONE, ABOVE/BELOW -> NONE.
    int resolve(int e) const {
        if (hasEnv[e]) return e;
        if (e == ENV_BOTH) return hasEnv[ENV_BELOW] ? ENV_BELOW : (hasEnv[ENV_ABOVE] ? ENV_ABOVE : ENV_NONE);
        return ENV_NONE;
    }
    int resolveBlk(int e) const {
        if (!blk[e].empty()) return e;
        if (e == ENV_BOTH) return !blk[ENV_BELOW].empty() ? ENV_BELOW : (!blk[ENV_ABOVE].empty() ? ENV_ABOVE : ENV_NONE);
        return ENV_NONE;
    }
};

// Weights of the four vertical states for metal densities below / above (0 = nothing, 1 = solid).  With one side
// empty this is exactly the study's formula c = c_none - f * (c_none - c_solid); with both sides partly filled it
// blends the four corners bilinearly (an assumption, not measured yet).
inline void capEnvWeights(const LayerCapTables& L, double denBelow, double denAbove, double w[4]) {
    double fb = L.dens[0].at(denBelow), fa = L.dens[1].at(denAbove);
    w[ENV_NONE] = (1 - fb) * (1 - fa); w[ENV_BELOW] = fb * (1 - fa);
    w[ENV_ABOVE] = (1 - fb) * fa;      w[ENV_BOTH] = fb * fa;
}

// Coupling per um of ONE vertical state e (already resolved) at spacing s for a wire of width w.
// Width axis: interpolated linearly in log(width) between the two nearest table widths, clamped at the ends
// (width study: <= 0.45% off between grid widths; linear in width was up to 1.4% off).
inline double capCurveAt(const LayerCapTables& L, int e, double s, double w) {
    const map<double, CapCurve>& m = L.envW[e];
    if (m.empty()) return L.env[e].at(s);
    if (m.size() == 1 || w <= m.begin()->first) return m.begin()->second.at(s);
    if (w >= m.rbegin()->first) return m.rbegin()->second.at(s);
    auto hi = m.upper_bound(w);
    auto lo = prev(hi);
    double u = log(w / lo->first) / log(hi->first / lo->first);
    double a = lo->second.at(s), b = hi->second.at(s);
    return a + u * (b - a);
}
// A facing pair of widths wA, wB (each = the wire's extent across the gap): geometric mean of the two wires'
// own-width values (width study: 0.52% mean / 1.98% worst over 64 unequal pairs; the average width was up to 11%
// off).  WIDTH ANY tables: the one curve, unchanged.
inline double capPairState(const LayerCapTables& L, int e, double s, double wA, double wB) {
    if (L.envW[e].empty()) return L.env[e].at(s);
    double a = capCurveAt(L, e, s, wA), b = capCurveAt(L, e, s, wB);
    return sqrt(a * b);
}

struct Tech {
    vector<Layer> layers;  // sorted bottom -> top by zBottom
    double epsR = 3.9;
    double fringe = 1.0;
    double halo = 1.0;
    bool mergeFragments = true;  // MERGE_FRAGMENTS ON|OFF: merge fragmented same-net wires after parsing
    double minRun = 0;     // um; facing runs shorter than this get no cuts of their own (MIN_RUN); 0 = off
    double maxSegLen = 0;  // um; if > 0, wires are cut so no resistor is longer than this (MAX_SEG_LEN)
    bool useTable = false;    // COUPLING_MODEL TABLE: same-layer coupling comes from `curves`, not the formula
    bool capEnvOn = false;    // CAP_ENV ON: sidewall C from the v1 captable (vertical state, density, blockers)
    double densityWindow = 1.0;  // DENSITY_WINDOW (um): length of the windows the layer density is measured over
    string captableFile;      // CAPTABLE_FILE (path as written in tech.cfg)
    vector<CapCurve> curves;  // one per layer index; an empty curve means "no table for this layer"
                              // (= the ENV NONE curve, or the untagged curve; width tables: the narrowest width's
                              // NONE curve -- only used for checks, extraction goes through capCouplingNone)
    vector<LayerCapTables> capEnv;  // v1 captable per layer: curves per vertical state, density, blocker tables
    map<string, double> cutR; // ohm per cut, by cut-layer name (CUT_R lines); a via's R = cutR / number of cuts
    bool interOn = false;     // INTERLAYER ON: adjacent-layer coupling from the FastCap2 inter-layer table
    string interlayerFile;    // INTERLAYER_FILE (as written); interlayerPath = resolved against the tech file's folder
    string interlayerPath;
    bool armOn = false;       // INTERLAYER_ARM ON: crossing arm factors (needs INTERLAYER ON)
    bool dedupOn = false;     // INTERLAYER_DEDUP ON: one crossing value per spot (needs INTERLAYER ON)
    bool groundOn = false;    // GROUND ON: capacitance to the substrate, model v3 (GROUND_V3_FILE, shape-based)
    string groundV3File, groundV3Path;
    bool groundMirror = false;  // GROUND_MIRROR ON (v3 only): metal past the die edge = mirror images of the die
    string armFile, armPath;  // INTERLAYER_ARM_FILE, resolved like INTERLAYER_FILE
    bool endOn = false;       // SAMELAYER_END ON: extra coupling at the ends of same-layer facing stretches
    string endFile, endPath;  // SAMELAYER_END_FILE, resolved like INTERLAYER_FILE
    bool endEnvOn = false;    // SAMELAYER_END_ENV ON: v2, the ends' surroundings (ENDINLINE / ENDFAR in the end table)
    bool endCapEnvLocal = true;  // SAMELAYER_END_CAPENV LOCAL|NONE: with CAP_ENV ON, the ends use CAP_ENV's per-um value
                                 // at each end (LOCAL) or the unshielded one (NONE)

    int layerIndex(const string& n) const {
        for (size_t i = 0; i < layers.size(); ++i)
            if (layers[i].name == n) return (int)i;
        return -1;
    }
    double eps() const { return EPS0_FF_PER_UM * epsR; }
    // Vertical dielectric gap between layer lo and lo+1
    double gapAbove(int lo) const {
        return layers[lo + 1].zBottom - (layers[lo].zBottom + layers[lo].thickness);
    }
};

// CAP_ENV OFF table lookup: the NONE curve (WIDTH ANY: exactly t.curves, as before).
inline double capCouplingNone(const Tech& t, int layer, double spacing, double wA, double wB) {
    if (layer >= (int)t.capEnv.size() || t.capEnv[layer].envW[ENV_NONE].empty()) return t.curves[layer].at(spacing);
    return capPairState(t.capEnv[layer], ENV_NONE, spacing, wA, wB);
}
// CAP_ENV ON lookup.  denBelow / denAbove: metal density (0..1) of the nearest layer below / above over the pair;
// wA, wB: the two wires' widths across the gap (only used by width tables).
inline double capCouplingEnv(const Tech& t, int layer, double spacing, double denBelow, double denAbove,
                             double wA = 0, double wB = 0) {
    const LayerCapTables& L = t.capEnv[layer];
    double w[4]; capEnvWeights(L, denBelow, denAbove, w);
    double c = 0;
    for (int e = 0; e < 4; ++e)
        if (w[e] > 0) c += w[e] * capPairState(L, L.resolve(e), spacing, wA, wB);
    return c;
}
// Fraction of the unblocked coupling that survives a same-layer blocker of width bw.  No BLOCKTABLE for the layer
// at all = 0, i.e. today's behaviour (a blocked stretch couples nothing).
inline double capBlockedFraction(const Tech& t, int layer, double spacing, double bw, double denBelow, double denAbove) {
    const LayerCapTables& L = t.capEnv[layer];
    if (L.blk[ENV_NONE].empty()) return 0.0;
    double w[4]; capEnvWeights(L, denBelow, denAbove, w);
    double f = 0;
    for (int e = 0; e < 4; ++e)
        if (w[e] > 0) f += w[e] * L.blk[L.resolveBlk(e)].at(spacing, bw);
    return f;
}

// captable.cfg format (whitespace separated, '#' starts a comment):
//
//   CAPTABLE <layer> WIDTH ANY|<width_um> [ENV NONE|BELOW|ABOVE|BOTH]
//     <spacing_um>  <coupling_fF_per_um>
//     ...                                  (>= 2 rows, spacing strictly ascending)
//   END
//
//   DENSITY <layer> BELOW|ABOVE           (optional; f vs metal density of the nearest layer below / above)
//     <density 0..1>  <f 0..1>            (>= 2 rows, density strictly ascending)
//   END
//
//   BLOCKTABLE <layer> ENV NONE|BELOW|ABOVE|BOTH      (optional; surviving fraction behind a same-layer blocker)
//     <spacing_um>  <blocker_width_um>  <fraction 0..1>
//     ...                                  (a full grid: every spacing with every width, exactly once)
//   END
//
// "WIDTH ANY" means the table does not depend on wire width.  A numeric width gives the curve for wires of that
// width (both wires of the pair that width when generated); a layer then has one CAPTABLE per width and state, and
// every state present must have the same widths as its ENV NONE.  A layer is either all WIDTH ANY or all numeric.
// A third column in the rows is rejected.
// A CAPTABLE without ENV is the old format: that one curve is used for every vertical state, and the layer may
// then have no ENV-tagged CAPTABLE. A layer with ENV-tagged tables must have ENV NONE (it is also what t.curves
// holds, i.e. what extraction uses today); missing states fall back as in LayerCapTables::resolve.
inline bool loadCapTables(const string& path, Tech& t) {
    ifstream f(path);
    if (!f) {
        fprintf(stderr, "error: cannot open captable file '%s'\n", path.c_str());
        return false;
    }
    if (!t.interlayerFile.empty()) {   // relative to the tech file's folder, like the captable
        t.interlayerPath = t.interlayerFile;
        size_t sl = path.find_last_of("/\\");
        if (t.interlayerPath[0] != '/' && sl != string::npos) t.interlayerPath = path.substr(0, sl + 1) + t.interlayerPath;
    }
    if (!t.groundV3File.empty()) {
        t.groundV3Path = t.groundV3File;
        size_t sl = path.find_last_of("/\\");
        if (t.groundV3Path[0] != '/' && sl != string::npos) t.groundV3Path = path.substr(0, sl + 1) + t.groundV3Path;
    }
    if (!t.armFile.empty()) {
        t.armPath = t.armFile;
        size_t sl = path.find_last_of("/\\");
        if (t.armPath[0] != '/' && sl != string::npos) t.armPath = path.substr(0, sl + 1) + t.armPath;
    }
    if (!t.endFile.empty()) {
        t.endPath = t.endFile;
        size_t sl = path.find_last_of("/\\");
        if (t.endPath[0] != '/' && sl != string::npos) t.endPath = path.substr(0, sl + 1) + t.endPath;
    }
    t.curves.assign(t.layers.size(), CapCurve());
    t.capEnv.assign(t.layers.size(), LayerCapTables());
    string line;
    int lineNo = 0;
    enum Mode { NONE_OPEN, CURVE, DENS, BLOCK } mode = NONE_OPEN;
    CapCurve* cur = nullptr;
    DensityCurve* dcur = nullptr;
    BlockTable* bcur = nullptr;
    vector<array<double, 3>> brows;   // rows of the BLOCKTABLE being read
    string blockName;                 // for messages, e.g. "met1 ENV BELOW"
    int curLayer = -1, curEnv = -1;
    bool curAny = true;
    set<string> seen;
    auto fail = [&](const string& msg) {
        fprintf(stderr, "error: %s:%d: %s\n", path.c_str(), lineNo, msg.c_str());
        return false;
    };
    auto layerOf = [&](const string& lname, int& li) {
        li = t.layerIndex(lname);
        return li >= 0;
    };
    while (getline(f, line)) {
        ++lineNo;
        size_t h = line.find('#');
        if (h != string::npos) line.erase(h);
        istringstream ss(line);
        string kw;
        if (!(ss >> kw)) continue;
        if (kw == "CAPTABLE" || kw == "DENSITY" || kw == "BLOCKTABLE") {
            if (mode != NONE_OPEN) return fail(kw + " found before END of the previous block (" + blockName + ")");
            string lname;
            if (!(ss >> lname)) return fail("expected a layer name after " + kw);
            int li;
            if (!layerOf(lname, li)) return fail("unknown layer '" + lname + "' (not in the tech file)");
            LayerCapTables& L = t.capEnv[li];
            if (kw == "CAPTABLE") {
                string wkw, wval, ekw, eval;
                if (!(ss >> wkw >> wval) || wkw != "WIDTH") return fail("expected: CAPTABLE <layer> WIDTH ANY|<width> [ENV <state>]");
                bool any = (wval == "ANY");
                double wid = 0;
                if (!any) {
                    char* endp = nullptr;
                    wid = strtod(wval.c_str(), &endp);
                    if (endp == wval.c_str() || *endp != 0 || !(wid > 0))
                        return fail("WIDTH must be ANY or a width in um > 0, got '" + wval + "'");
                }
                if (L.widthMode >= 0 && L.widthMode != (any ? 0 : 1))
                    return fail("layer '" + lname + "' mixes WIDTH ANY and numeric widths");
                L.widthMode = any ? 0 : 1;
                int e = -1;
                if (ss >> ekw) {
                    if (ekw != "ENV" || !(ss >> eval)) return fail("expected: CAPTABLE <layer> WIDTH <w> ENV NONE|BELOW|ABOVE|BOTH");
                    e = capEnvFromName(eval);
                    if (e < 0) return fail("unknown ENV '" + eval + "' (NONE, BELOW, ABOVE or BOTH)");
                }
                string wtag = any ? "" : " WIDTH " + wval;
                bool anyTagged = L.hasEnv[1] || L.hasEnv[2] || L.hasEnv[3] || (L.hasEnv[0] && !L.legacy);
                if (e < 0) {   // old format: one curve (per width) for every state
                    if (anyTagged) return fail("layer '" + lname + "' mixes a CAPTABLE without ENV and ENV-tagged ones");
                    if (any ? L.legacy : L.envW[ENV_NONE].count(wid) > 0)
                        return fail("second CAPTABLE for layer '" + lname + "'" + wtag);
                    L.legacy = true; L.hasEnv[ENV_NONE] = true; e = ENV_NONE;
                    blockName = lname + wtag;
                } else {
                    if (L.legacy) return fail("layer '" + lname + "' mixes a CAPTABLE without ENV and ENV-tagged ones");
                    if (any ? L.hasEnv[e] : L.envW[e].count(wid) > 0)
                        return fail("second CAPTABLE for layer '" + lname + "'" + wtag + " ENV " + capEnvName(e));
                    L.hasEnv[e] = true;
                    blockName = lname + wtag + " ENV " + capEnvName(e);
                }
                cur = any ? &L.env[e] : &L.envW[e][wid];
                cur->layerName = lname;
                curLayer = li; curEnv = e; curAny = any; mode = CURVE;
            } else if (kw == "DENSITY") {
                string dir;
                if (!(ss >> dir) || (dir != "BELOW" && dir != "ABOVE")) return fail("expected: DENSITY <layer> BELOW|ABOVE");
                int k = dir == "BELOW" ? 0 : 1;
                if (!seen.insert("DENSITY " + lname + " " + dir).second) return fail("second DENSITY " + lname + " " + dir);
                dcur = &L.dens[k]; blockName = "DENSITY " + lname + " " + dir; mode = DENS;
            } else {
                string ekw, eval;
                if (!(ss >> ekw >> eval) || ekw != "ENV") return fail("expected: BLOCKTABLE <layer> ENV NONE|BELOW|ABOVE|BOTH");
                int e = capEnvFromName(eval);
                if (e < 0) return fail("unknown ENV '" + eval + "' (NONE, BELOW, ABOVE or BOTH)");
                if (!L.blk[e].empty() || !seen.insert("BLOCK " + lname + " " + eval).second)
                    return fail("second BLOCKTABLE " + lname + " ENV " + eval);
                bcur = &L.blk[e]; brows.clear(); blockName = "BLOCKTABLE " + lname + " ENV " + eval; mode = BLOCK;
            }
        } else if (kw == "END") {
            if (mode == NONE_OPEN) return fail("END without CAPTABLE");
            if (mode == CURVE) {
                if (cur->s.size() < 2) return fail("table for '" + blockName + "' needs at least 2 rows");
                if (curEnv == ENV_NONE && curAny) t.curves[curLayer] = *cur;   // what extraction uses
            } else if (mode == DENS) {
                if (dcur->d.size() < 2) return fail(blockName + " needs at least 2 rows");
            } else {   // BLOCK: rows must form a full spacing x width grid
                if (brows.empty()) return fail(blockName + " has no rows");
                vector<double> S, W;
                for (auto& r : brows) { S.push_back(r[0]); W.push_back(r[1]); }
                auto uniq = [](vector<double>& v) {
                    sort(v.begin(), v.end());
                    vector<double> o;
                    for (double x : v) if (o.empty() || fabs(x - o.back()) > 1e-9) o.push_back(x);
                    v = o;
                };
                uniq(S); uniq(W);
                if (S.size() * W.size() != brows.size())
                    return fail(blockName + ": rows do not form a full grid (" + to_string(S.size()) + " spacings x " +
                                to_string(W.size()) + " widths needs " + to_string(S.size() * W.size()) +
                                " rows, got " + to_string(brows.size()) + ")");
                bcur->s = S; bcur->w = W; bcur->frac.assign(S.size() * W.size(), -1);
                for (auto& r : brows) {
                    size_t i = (size_t)(lower_bound(S.begin(), S.end(), r[0] - 1e-9) - S.begin());
                    size_t j = (size_t)(lower_bound(W.begin(), W.end(), r[1] - 1e-9) - W.begin());
                    double& slot = bcur->frac[i * W.size() + j];
                    if (slot >= 0) return fail(blockName + ": spacing " + to_string(r[0]) + " width " + to_string(r[1]) + " given twice");
                    slot = r[2];
                }
            }
            mode = NONE_OPEN; cur = nullptr; dcur = nullptr; bcur = nullptr;
        } else {
            if (mode == NONE_OPEN) return fail("data row outside a CAPTABLE block");
            istringstream rs(line);
            string extra;
            if (mode == CURVE) {
                double sp, cv;
                if (!(rs >> sp >> cv)) return fail("expected a row: <spacing_um> <coupling_fF_per_um>");
                if (rs >> extra) return fail("unexpected third column (a row is <spacing_um> <coupling_fF_per_um>)");
                if (!(sp > 0)) return fail("spacing must be > 0");
                if (!(cv >= 0)) return fail("coupling must be >= 0");
                if (!cur->s.empty() && !(sp > cur->s.back()))
                    return fail("spacing must be strictly increasing within a table");
                cur->s.push_back(sp);
                cur->c.push_back(cv);
            } else if (mode == DENS) {
                double d, fv;
                if (!(rs >> d >> fv) || (rs >> extra)) return fail("expected a row: <density 0..1> <f 0..1>");
                if (!(d >= 0 && d <= 1)) return fail("density must be in [0, 1]");
                if (!(fv >= 0 && fv <= 1)) return fail("f must be in [0, 1]");
                if (!dcur->d.empty() && !(d > dcur->d.back())) return fail("density must be strictly increasing");
                dcur->d.push_back(d); dcur->f.push_back(fv);
            } else {
                double sp, bw, fr;
                if (!(rs >> sp >> bw >> fr) || (rs >> extra))
                    return fail("expected a row: <spacing_um> <blocker_width_um> <fraction 0..1>");
                if (!(sp > 0) || !(bw > 0)) return fail("spacing and blocker width must be > 0");
                if (!(fr >= 0 && fr <= 1)) return fail("fraction must be in [0, 1]");
                brows.push_back({sp, bw, fr});
            }
        }
    }
    if (mode != NONE_OPEN) return fail("missing END for " + blockName);
    for (size_t i = 0; i < t.layers.size(); ++i) {
        const LayerCapTables& L = t.capEnv[i];
        bool anyEnv = L.hasEnv[1] || L.hasEnv[2] || L.hasEnv[3];
        if (anyEnv && !L.hasEnv[ENV_NONE]) {
            fprintf(stderr, "error: %s: layer %s has ENV-tagged CAPTABLEs but no ENV NONE\n", path.c_str(), t.layers[i].name.c_str());
            return false;
        }
        if (L.widthMode == 1) {   // width axis: every state present has the same widths as ENV NONE
            for (int e = 1; e < 4; ++e) {
                if (!L.hasEnv[e]) continue;
                bool same = L.envW[e].size() == L.envW[ENV_NONE].size();
                for (auto it = L.envW[e].begin(), jt = L.envW[ENV_NONE].begin(); same && it != L.envW[e].end(); ++it, ++jt)
                    same = fabs(it->first - jt->first) < 1e-12;
                if (!same) {
                    fprintf(stderr, "error: %s: layer %s ENV %s has different widths than its ENV NONE\n", path.c_str(),
                            t.layers[i].name.c_str(), capEnvName(e));
                    return false;
                }
            }
            t.curves[i] = L.envW[ENV_NONE].begin()->second;   // narrowest width: used by the checks only
        }
        bool anyBlk = !L.blk[1].empty() || !L.blk[2].empty() || !L.blk[3].empty();
        if (anyBlk && L.blk[ENV_NONE].empty()) {
            fprintf(stderr, "error: %s: layer %s has BLOCKTABLEs but no BLOCKTABLE ENV NONE\n", path.c_str(), t.layers[i].name.c_str());
            return false;
        }
    }
    return true;
}

// COUPLING_MODEL TABLE needs a table on every layer. Called after the tech file is read, and again if
// the model is switched on the command line.
inline bool checkCouplingModel(const Tech& t) {
    if (!t.useTable) return true;
    if (t.captableFile.empty()) {
        fprintf(stderr, "error: COUPLING_MODEL TABLE needs a CAPTABLE_FILE line in the tech file\n");
        return false;
    }
    for (size_t i = 0; i < t.layers.size(); ++i) {
        if (i >= t.curves.size() || t.curves[i].empty()) {
            fprintf(stderr, "error: COUPLING_MODEL TABLE but layer '%s' has no CAPTABLE in '%s'\n",
                    t.layers[i].name.c_str(), t.captableFile.c_str());
            return false;
        }
        if (t.curves[i].s.back() < t.halo)
            fprintf(stderr,
                    "note: layer %s table ends at %.3f um, below HALO %.3f um: pairs in between get no coupling\n",
                    t.layers[i].name.c_str(), t.curves[i].s.back(), t.halo);
    }
    return true;
}

inline bool loadTech(const string& path, Tech& t) {
    ifstream f(path);
    if (!f) {
        fprintf(stderr, "error: cannot open tech file '%s'\n", path.c_str());
        return false;
    }
    string line;
    vector<pair<string, double>> rsheetLines;
    while (getline(f, line)) {
        size_t h = line.find('#');
        if (h != string::npos) line.erase(h);
        istringstream ss(line);
        string kw;
        if (!(ss >> kw)) continue;
        if (kw == "LAYER") {
            Layer L;
            if (!(ss >> L.name >> L.zBottom >> L.thickness >> L.minSpacing >> L.defWidth)) {
                fprintf(stderr, "error: bad LAYER line: %s\n", line.c_str());
                return false;
            }
            t.layers.push_back(L);
        } else if (kw == "EPS_R") {
            ss >> t.epsR;
        } else if (kw == "FRINGE_FACTOR") {
            ss >> t.fringe;
        } else if (kw == "HALO") {
            ss >> t.halo;
        } else if (kw == "MERGE_FRAGMENTS") {
            string v;
            ss >> v;
            for (auto& ch : v) ch = (char)toupper((unsigned char)ch);
            if (v == "ON") t.mergeFragments = true;
            else if (v == "OFF") t.mergeFragments = false;
            else {
                fprintf(stderr, "error: bad MERGE_FRAGMENTS line (expected ON or OFF): %s\n", line.c_str());
                return false;
            }
        } else if (kw == "MIN_RUN") {
            if (!(ss >> t.minRun) || !(t.minRun >= 0)) {
                fprintf(stderr, "error: bad MIN_RUN line (expected a length in um, 0 = off): %s\n", line.c_str());
                return false;
            }
        } else if (kw == "CAP_ENV") {
            string v;
            ss >> v;
            for (auto& ch : v) ch = (char)toupper((unsigned char)ch);
            if (v == "ON") t.capEnvOn = true;
            else if (v == "OFF") t.capEnvOn = false;
            else {
                fprintf(stderr, "error: bad CAP_ENV line (expected ON or OFF): %s\n", line.c_str());
                return false;
            }
        } else if (kw == "DENSITY_WINDOW") {
            if (!(ss >> t.densityWindow) || !(t.densityWindow > 0)) {
                fprintf(stderr, "error: bad DENSITY_WINDOW line (expected a length in um > 0): %s\n", line.c_str());
                return false;
            }
        } else if (kw == "MAX_SEG_LEN") {
            if (!(ss >> t.maxSegLen) || t.maxSegLen < 0) {
                fprintf(stderr, "error: bad MAX_SEG_LEN line (expected a length in um, 0 = off): %s\n", line.c_str());
                return false;
            }
        } else if (kw == "COUPLING_MODEL") {
            string m;
            ss >> m;
            if (m == "TABLE") t.useTable = true;
            else if (m == "ANALYTIC") t.useTable = false;
            else {
                fprintf(stderr, "error: COUPLING_MODEL must be ANALYTIC or TABLE, got '%s'\n", m.c_str());
                return false;
            }
        } else if (kw == "CAPTABLE_FILE") {
            ss >> t.captableFile;
        } else if (kw == "INTERLAYER_FILE") {
            ss >> t.interlayerFile;
        } else if (kw == "INTERLAYER_ARM_FILE") {
            ss >> t.armFile;
        } else if (kw == "SAMELAYER_END_FILE") {
            ss >> t.endFile;
        } else if (kw == "SAMELAYER_END_ENV") {
            string v;
            ss >> v;
            for (auto& ch : v) ch = (char)toupper((unsigned char)ch);
            if (v == "ON") t.endEnvOn = true;
            else if (v == "OFF") t.endEnvOn = false;
            else {
                fprintf(stderr, "error: bad SAMELAYER_END_ENV line (expected ON or OFF): %s\n", line.c_str());
                return false;
            }
        } else if (kw == "SAMELAYER_END") {
            string v;
            ss >> v;
            for (auto& ch : v) ch = (char)toupper((unsigned char)ch);
            if (v == "ON") t.endOn = true;
            else if (v == "OFF") t.endOn = false;
            else {
                fprintf(stderr, "error: bad SAMELAYER_END line (expected ON or OFF): %s\n", line.c_str());
                return false;
            }
        } else if (kw == "GROUND_FILE") {
            fprintf(stderr, "error: GROUND_FILE (ground model v1) was removed -- v1 is shelved; use GROUND_V3_FILE\n");
            return false;
        } else if (kw == "SAMELAYER_END_CAPENV") {
            string v;
            ss >> v;
            for (auto& ch : v) ch = (char)toupper((unsigned char)ch);
            if (v == "LOCAL" || v == "NONE") t.endCapEnvLocal = v == "LOCAL";
            else {
                fprintf(stderr, "error: bad SAMELAYER_END_CAPENV line (expected LOCAL or NONE): %s\n", line.c_str());
                return false;
            }
        } else if (kw == "GROUND_V3_FILE") {
            ss >> t.groundV3File;
        } else if (kw == "GROUND_MODEL" || kw == "GROUND_MIRROR") {
            string v;
            ss >> v;
            for (auto& ch : v) ch = (char)toupper((unsigned char)ch);
            if (kw == "GROUND_MODEL" && v == "V3") {}   // v3 is the only model now; the line is allowed but not needed
            else if (kw == "GROUND_MIRROR" && (v == "ON" || v == "OFF")) t.groundMirror = v == "ON";
            else {
                fprintf(stderr, "error: bad %s line (expected %s): %s\n", kw.c_str(),
                        kw == "GROUND_MODEL" ? "V3 (v1 was removed)" : "ON or OFF", line.c_str());
                return false;
            }
        } else if (kw == "GROUND") {
            string v;
            ss >> v;
            for (auto& ch : v) ch = (char)toupper((unsigned char)ch);
            if (v == "ON") t.groundOn = true;
            else if (v == "OFF") t.groundOn = false;
            else {
                fprintf(stderr, "error: bad GROUND line (expected ON or OFF): %s\n", line.c_str());
                return false;
            }
        } else if (kw == "INTERLAYER_DEDUP") {
            string v;
            ss >> v;
            for (auto& ch : v) ch = (char)toupper((unsigned char)ch);
            if (v == "ON") t.dedupOn = true;
            else if (v == "OFF") t.dedupOn = false;
            else {
                fprintf(stderr, "error: bad INTERLAYER_DEDUP line (expected ON or OFF): %s\n", line.c_str());
                return false;
            }
        } else if (kw == "INTERLAYER_ARM") {
            string v;
            ss >> v;
            for (auto& ch : v) ch = (char)toupper((unsigned char)ch);
            if (v == "ON") t.armOn = true;
            else if (v == "OFF") t.armOn = false;
            else {
                fprintf(stderr, "error: bad INTERLAYER_ARM line (expected ON or OFF): %s\n", line.c_str());
                return false;
            }
        } else if (kw == "INTERLAYER") {
            string v;
            ss >> v;
            for (auto& ch : v) ch = (char)toupper((unsigned char)ch);
            if (v == "ON") t.interOn = true;
            else if (v == "OFF") t.interOn = false;
            else {
                fprintf(stderr, "error: bad INTERLAYER line (expected ON or OFF): %s\n", line.c_str());
                return false;
            }
        } else if (kw == "RSHEET") {
            string ln;
            double v;
            if (!(ss >> ln >> v) || !(v >= 0)) {
                fprintf(stderr, "error: bad RSHEET line (expected: RSHEET <layer> <ohm_per_square>): %s\n", line.c_str());
                return false;
            }
            rsheetLines.push_back({ln, v});  // applied once all layers are known
        } else if (kw == "CUT_R") {
            string cl;
            double v;
            if (!(ss >> cl >> v) || !(v >= 0)) {
                fprintf(stderr, "error: bad CUT_R line (expected: CUT_R <cut_layer> <ohm_per_cut>): %s\n", line.c_str());
                return false;
            }
            t.cutR[cl] = v;
        } else {
            fprintf(stderr, "warning: unknown tech keyword '%s'\n", kw.c_str());
        }
    }
    sort(t.layers.begin(), t.layers.end(),
         [](const Layer& a, const Layer& b) { return a.zBottom < b.zBottom; });
    if (t.layers.empty()) {
        fprintf(stderr, "error: no layers in tech file\n");
        return false;
    }
    for (auto& rl : rsheetLines) {
        int li = t.layerIndex(rl.first);
        if (li < 0) {
            fprintf(stderr, "error: RSHEET for unknown layer '%s' (declare it with LAYER first)\n", rl.first.c_str());
            return false;
        }
        t.layers[li].rsheet = rl.second;
    }
    t.curves.assign(t.layers.size(), CapCurve());
    if (!t.captableFile.empty()) {
        // a relative captable path is relative to the folder of the tech file
        string tablePath = t.captableFile;
        size_t slash = path.find_last_of("/\\");
        if (tablePath[0] != '/' && slash != string::npos) tablePath = path.substr(0, slash + 1) + tablePath;
        if (!loadCapTables(tablePath, t)) return false;
    }
    return checkCouplingModel(t);
}

// ---------------------------------------------------------------- design
// One placed via. Its metal pads are ordinary Segments (isVia = true, viaInst = this index); the cut
// between them is not a conductor for coupling but it is what carries current between the two layers.
struct ViaInst {
    int id = -1;
    string name;          // name in the DEF, e.g. mcon_170_220
    int net = -1;
    double x = 0, y = 0;  // centre (um)
    string cutLayer;      // layer of the cut rectangles (not a routing layer); "" if the via has none
    int nCuts = 0;        // number of cut rectangles
    vector<int> pads;     // segment ids of the metal pads, one per routing layer the via touches
};

struct Design {
    string name;
    double dbu = 1000;  // DEF database units per micron
    Rect die;           // microns
    vector<string> netNames;
    vector<char> netIsSupply;
    vector<Segment> segs;
    vector<ViaInst> vias;
    map<string, int> netIndex;

    int getNet(const string& n) {
        auto it = netIndex.find(n);
        if (it != netIndex.end()) return it->second;
        int id = (int)netNames.size();
        netNames.push_back(n);
        string low;
        for (char c : n) low += (char)tolower((unsigned char)c);
        netIsSupply.push_back(low == "vdd" || low == "gnd" || low == "vss" || low == "vcc");
        netIndex[n] = id;
        return id;
    }
};

// ---------------------------------------------------------------- DEF parser
// Handles the subset we need: UNITS, DIEAREA, VIAS (RECT shapes), and
// ROUTED/NEW paths in SPECIALNETS (layer width pts) and NETS (layer pts, default width).
// Segments are drawn as rectangles of exactly the stated width, flush at the ends
// (no half-width extension), which matches the abutting fragments in the sample DEF.
class DefParser {
public:
    DefParser(const Tech& t, Design& d) : tech(t), design(d) {}

    bool parseFile(const string& path) {
        ifstream f(path);
        if (!f) {
            fprintf(stderr, "error: cannot open DEF '%s'\n", path.c_str());
            return false;
        }
        stringstream buf;
        buf << f.rdbuf();
        tk = tokenize(buf.str());
        p = 0;
        try {
            run();
        } catch (const exception& e) {
            fprintf(stderr, "error: DEF parse failed near token %zu ('%s'): %s\n", p,
                    p < tk.size() ? tk[p].c_str() : "<eof>", e.what());
            return false;
        }
        return true;
    }

private:
    const Tech& tech;
    Design& design;
    vector<string> tk;
    size_t p = 0;

    struct ViaShape {
        string layer;
        Rect r;  // DBU, relative to via origin
    };
    map<string, vector<ViaShape>> vias;
    set<string> warned;

    static vector<string> tokenize(const string& s) {
        vector<string> t;
        string cur;
        auto flush = [&]() {
            if (!cur.empty()) {
                t.push_back(cur);
                cur.clear();
            }
        };
        for (size_t i = 0; i < s.size(); ++i) {
            char c = s[i];
            if (c == '#') {
                flush();
                while (i < s.size() && s[i] != '\n') ++i;
            } else if (isspace((unsigned char)c)) {
                flush();
            } else if (c == '(' || c == ')' || c == ';') {
                flush();
                t.push_back(string(1, c));
            } else if (c == '"') {
                flush();
                size_t j = i + 1;
                string q;
                while (j < s.size() && s[j] != '"') q += s[j++];
                t.push_back(q);
                i = j;
            } else {
                cur += c;
            }
        }
        flush();
        return t;
    }

    void need(size_t n) {
        if (p + n > tk.size()) throw runtime_error("unexpected end of file");
    }

    void warnOnce(const string& key, const string& msg) {
        if (warned.insert(key).second) fprintf(stderr, "warning: %s\n", msg.c_str());
    }

    // reads "( a b )" with plain numbers (no '*'), used for RECT/DIEAREA
    void readPair(double& a, double& b) {
        need(4);
        if (tk[p] != "(") throw runtime_error("expected '('");
        a = stod(tk[p + 1]);
        b = stod(tk[p + 2]);
        p += 3;
        while (p < tk.size() && tk[p] != ")") ++p;
        ++p;
    }

    void run() {
        while (p < tk.size()) {
            const string& t = tk[p];
            if (t == "END" && p + 1 < tk.size() && tk[p + 1] == "DESIGN") {
                break;  // END DESIGN
            } else if (t == "DESIGN") {
                need(2);
                design.name = tk[p + 1];
                p += 2;
            } else if (t == "UNITS") {
                // UNITS DISTANCE MICRONS n ;
                need(4);
                design.dbu = stod(tk[p + 3]);
                p += 4;
            } else if (t == "DIEAREA") {
                ++p;
                double a, b, c, d;
                readPair(a, b);
                readPair(c, d);
                design.die = normRect(a / design.dbu, b / design.dbu, c / design.dbu, d / design.dbu);
            } else if (t == "VIAS") {
                parseVias();
            } else if (t == "SPECIALNETS") {
                parseNets(true);
            } else if (t == "NETS") {
                parseNets(false);
            } else {
                ++p;
            }
        }
    }

    void parseVias() {
        p += 3;  // VIAS n ;
        while (p < tk.size() && tk[p] != "END") {
            if (tk[p] == "-") {
                need(2);
                string name = tk[p + 1];
                p += 2;
                vector<ViaShape> shapes;
                while (p < tk.size() && tk[p] != ";") {
                    if (tk[p] == "RECT") {
                        need(2);
                        string layer = tk[p + 1];
                        p += 2;
                        double a, b, c, d;
                        readPair(a, b);
                        readPair(c, d);
                        shapes.push_back({layer, normRect(a, b, c, d)});
                    } else {
                        ++p;
                    }
                }
                ++p;  // ';'
                vias[name] = shapes;
            } else {
                ++p;
            }
        }
        p += 2;  // END VIAS
    }

    void parseNets(bool special) {
        p += 3;  // SECTION n ;
        while (p < tk.size() && tk[p] != "END") {
            if (tk[p] == "-") {
                need(2);
                int net = design.getNet(tk[p + 1]);
                p += 2;
                while (p < tk.size() && tk[p] != ";") {
                    const string& t = tk[p];
                    if (t == "ROUTED" || t == "NEW" || t == "FIXED" || t == "COVER" || t == "SHIELD") {
                        ++p;
                        parsePath(net, special);
                    } else {
                        ++p;
                    }
                }
                ++p;  // ';'
            } else {
                ++p;
            }
        }
        p += 2;  // END <SECTION>
    }

    void parsePath(int net, bool special) {
        need(1);
        string layer = tk[p++];
        double widthDbu = -1;
        if (special) {
            need(1);
            widthDbu = stod(tk[p++]);
        }
        int L = tech.layerIndex(layer);
        bool havePrev = false;
        double px = 0, py = 0;
        while (p < tk.size()) {
            const string& t = tk[p];
            if (t == ";" || t == "NEW" || t == "+") break;
            if (t == "(") {
                need(4);
                double x = (tk[p + 1] == "*") ? px : stod(tk[p + 1]);
                double y = (tk[p + 2] == "*") ? py : stod(tk[p + 2]);
                p += 3;
                while (p < tk.size() && tk[p] != ")") ++p;  // skip optional extension value
                ++p;
                if (havePrev) {
                    if (L >= 0) addWire(net, L, widthDbu, px, py, x, y);
                    else warnOnce("layer:" + layer, "layer '" + layer + "' not in tech config; its wires are skipped");
                }
                px = x;
                py = y;
                havePrev = true;
            } else {
                // via name after a point
                string v = t;
                ++p;
                placeVia(net, v, px, py);
                // if the path continues, subsequent wires are on the via's other routing layer
                auto it = vias.find(v);
                if (it != vias.end()) {
                    for (auto& s : it->second) {
                        int li = tech.layerIndex(s.layer);
                        if (li >= 0 && li != L) {
                            L = li;
                            layer = s.layer;
                            break;
                        }
                    }
                }
            }
        }
    }

    void addWire(int net, int L, double widthDbu, double x1, double y1, double x2, double y2) {
        if (widthDbu < 0) widthDbu = tech.layers[L].defWidth * design.dbu;
        double half = widthDbu / 2.0;
        Rect r;
        if (fabs(y1 - y2) < 0.5 && fabs(x1 - x2) >= 0.5) {  // horizontal
            r = Rect{min(x1, x2), y1 - half, max(x1, x2), y1 + half};
        } else if (fabs(x1 - x2) < 0.5 && fabs(y1 - y2) >= 0.5) {  // vertical
            r = Rect{x1 - half, min(y1, y2), x1 + half, max(y1, y2)};
        } else if (fabs(x1 - x2) < 0.5 && fabs(y1 - y2) < 0.5) {
            return;  // zero-length wire, nothing to add
        } else {
            warnOnce("nonmanhattan", "non-Manhattan wire skipped");
            return;
        }
        bool horiz = fabs(y1 - y2) < 0.5;
        r = Rect{r.x1 / design.dbu, r.y1 / design.dbu, r.x2 / design.dbu, r.y2 / design.dbu};
        int id = pushSeg(net, L, false, r);
        Segment& s = design.segs[id];
        s.dir = horiz ? 'H' : 'V';
        s.width = widthDbu / design.dbu;
        s.cx1 = min(x1, x2) / design.dbu;  s.cx2 = max(x1, x2) / design.dbu;
        s.cy1 = min(y1, y2) / design.dbu;  s.cy2 = max(y1, y2) / design.dbu;
    }

    void placeVia(int net, const string& name, double x, double y) {
        auto it = vias.find(name);
        if (it == vias.end()) {
            warnOnce("via:" + name, "via '" + name + "' not defined in DEF VIAS; skipped");
            return;
        }
        ViaInst vi;
        vi.id = (int)design.vias.size();
        vi.name = name;
        vi.net = net;
        vi.x = x / design.dbu;
        vi.y = y / design.dbu;
        for (auto& s : it->second) {
            int L = tech.layerIndex(s.layer);
            if (L < 0) {  // a cut layer (e.g. mcon): not a conductor for coupling, but it carries current
                if (tech.cutR.count(s.layer)) {
                    vi.cutLayer = s.layer;
                    vi.nCuts++;
                }
                continue;
            }
            Rect r{(x + s.r.x1) / design.dbu, (y + s.r.y1) / design.dbu,
                   (x + s.r.x2) / design.dbu, (y + s.r.y2) / design.dbu};
            int id = pushSeg(net, L, true, r);
            Segment& sg = design.segs[id];
            sg.viaInst = vi.id;
            sg.cx1 = sg.cx2 = vi.x;
            sg.cy1 = sg.cy2 = vi.y;
            vi.pads.push_back(id);
        }
        design.vias.push_back(vi);
    }

    int pushSeg(int net, int L, bool isVia, const Rect& r) {
        Segment s;
        s.id = (int)design.segs.size();
        s.net = net;
        s.layer = L;
        s.isVia = isVia;
        s.box = r;
        design.segs.push_back(s);
        return s.id;
    }
};