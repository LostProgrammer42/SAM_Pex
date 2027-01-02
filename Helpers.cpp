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
    double xMin = 0, yMin = 0, xMax = 0, yMax = 0;  // x1<=x2, y1<=y2, microns
    double width() const { return xMax - xMin; }
    double height() const { return yMax - yMin; }
    Rect expanded(double margin) const { return Rect{xMin - margin, yMin - margin, xMax + margin, yMax + margin}; }
};

inline Rect rectFromCorners(double xA, double yA, double xB, double yB) {
    return Rect{min(xA, xB), min(yA, yB), max(xA, xB), max(yA, yB)};
}

// Closed-interval overlap (touching counts). Used by the quad tree.
inline bool rectsTouch(const Rect& first, const Rect& second) {
    return first.xMin <= second.xMax && second.xMin <= first.xMax && first.yMin <= second.yMax && second.yMin <= first.yMax;
}

struct Shape {
    int id = -1;
    int net = -1;
    int layer = -1;      // index into Tech::layers
    bool isVia = false;  // true if this shape came from a via definition
    Rect box;            // metal rectangle, microns

    // The wire as the DEF describes it: a centreline plus a width. Direction is what tells us which
    // side of the rectangle is the length (current flows along it) and which is the width.
    char direction = 'N';                              // 'H' horizontal wire, 'V' vertical wire, 'N' none (a via pad)
    double lineStartX = 0, lineStartY = 0, lineEndX = 0, lineEndY = 0;   // centreline end points (um), (cx1,cy1) is the lower/left end;
                                                 // for a via pad both ends are the via centre
    double width = 0;                            // um, across the direction (wires only)
    int viaIndex = -1;                            // index into Design::vias for via pads, -1 for wires
    bool insideOwnWire = false;                  // a via pad lying entirely inside a wire of its own net on its layer (a
                                                 // contact from a GDS layout): joins the layers and carries the via's
                                                 // resistance, but adds no capacitance (its metal is already counted)

    double lineLength() const { return fabs(lineEndX - lineStartX) + fabs(lineEndY - lineStartY); }  // um, along the centreline
};

// ---------------------------------------------------------------- technology
struct Layer {
    string name;
    double zBottom = 0, thickness = 0, minSpacing = 0, defaultWidth = 0;  // um
    double sheetResistance = 0;  // sheet resistance, ohm per square (RSHEET line in the tech file); 0 = not given
};

// Same-layer sidewall coupling per um of parallel run, as a function of edge spacing, for ONE layer.
// A real captable comes from a field solver. Rows are (spacing, fF/um), spacing strictly ascending.
// A layer's table is either width-independent (WIDTH ANY: one curve per state) or has a width axis (one curve
// per state and width, see couplingAtWidth / pairCouplingForState).
//
// Lookup rules (at()):
//   spacing inside [first, last] row : interpolate linearly in log-log space. Coupling falls roughly as
//                                      1/spacing, which is a straight line in log-log, so this is exact
//                                      for a pure power law and a good fit for real curves.
//   spacing above the last row       : 0 (no coupling; the last row acts as a cutoff, like HALO)
//   spacing below the first row      : clamp to the first row's value, with one warning
//   a row value of 0                 : that segment falls back to linear interpolation (log of 0 is undefined)
struct CouplingCurve {
    string layerName;
    vector<double> spacings;  // spacings (um), strictly ascending
    vector<double> couplingPerUm;  // coupling per um of run (fF/um), >= 0
    mutable bool warnedBelowFirstRow = false;

    bool empty() const { return spacings.empty(); }

    double valueAt(double spacing) const {
        if (spacing > spacings.back() * (1 + 1e-9)) return 0.0;
        if (spacing <= spacings.front()) {
            if (spacing < spacings.front() * (1 - 1e-9) && !warnedBelowFirstRow) {
                warnedBelowFirstRow = true;
                fprintf(stderr,
                        "warning: layer %s: spacing %.4f um is below the table's first row (%.4f um); "
                        "clamping to that row (shown once)\n",
                        layerName.c_str(), spacing, spacings.front());
            }
            return couplingPerUm.front();
        }
        size_t upperRow = (size_t)(upper_bound(spacings.begin(), spacings.end(), spacing) - spacings.begin());  // first row with s > spacing
        if (upperRow >= spacings.size()) return couplingPerUm.back();                                        // spacing == last row
        size_t lowerRow = upperRow - 1;
        if (couplingPerUm[lowerRow] > 0 && couplingPerUm[upperRow] > 0) {
            double fraction = (log(spacing) - log(spacings[lowerRow])) / (log(spacings[upperRow]) - log(spacings[lowerRow]));
            return exp(log(couplingPerUm[lowerRow]) + fraction * (log(couplingPerUm[upperRow]) - log(couplingPerUm[lowerRow])));
        }
        double fraction = (spacing - spacings[lowerRow]) / (spacings[upperRow] - spacings[lowerRow]);
        return couplingPerUm[lowerRow] + fraction * (couplingPerUm[upperRow] - couplingPerUm[lowerRow]);
    }
};

// ---------------------------------------------------------------------------------------------------------------
// Captable v1 (study_v1 results): the coupling of a pair depends on what is on the NEAREST layer below and the
// NEAREST layer above (layers further away changed it by <= 1.4%).  Four vertical states, each its own curve:
enum VerticalEnv { ENV_NONE = 0, ENV_BELOW = 1, ENV_ABOVE = 2, ENV_BOTH = 3 };
inline const char* verticalEnvName(int env) {
    static const char* names[4] = {"NONE", "BELOW", "ABOVE", "BOTH"};
    return (env >= 0 && env < 4) ? names[env] : "?";
}
inline int verticalEnvFromName(const string& name) {
    for (int env = 0; env < 4; ++env)
        if (name == verticalEnvName(env)) return env;
    return -1;
}

// f(density): a partly filled neighbour layer moves the coupling this fraction of the way from the NONE curve to
// the solid-layer curve:  c = c_none - f(density) * (c_none - c_solid).  The study found f the same at every
// spacing (0.55 / 0.81 / 0.94 at 12.5 / 25 / 50% metal), so one small curve per layer and direction is enough.
// Rows (density, f), density in [0,1] strictly ascending, f in [0,1]; linear interpolation, clamped at the ends.
// No DENSITY block = present/absent only: f = 1 for any density > 0, 0 for none.
struct DensityCurve {
    vector<double> densities, factors;
    bool empty() const { return densities.empty(); }
    double factorAt(double density) const {
        if (density <= 0) return 0.0;
        if (densities.empty()) return 1.0;
        if (density <= densities.front()) return factors.front();
        if (density >= densities.back()) return factors.back();
        size_t upperRow = (size_t)(upper_bound(densities.begin(), densities.end(), density) - densities.begin()), lowerRow = upperRow - 1;
        return factors[lowerRow] + (density - densities[lowerRow]) / (densities[upperRow] - densities[lowerRow]) * (factors[upperRow] - factors[lowerRow]);
    }
};

// BLOCKTABLE: the fraction of the unblocked coupling (same spacing, same vertical state) that survives when a
// same-layer wire of width bw sits between the pair.  Full grid spacing x blocker width; bilinear interpolation,
// clamped to the grid at the edges.  Blocker position is not an axis (study_v1: <= 1.5% effect).
struct BlockerTable {
    vector<double> spacings, blockerWidths;  // grid axes, ascending
    vector<double> survivingFraction;  // frac[i * w.size() + j] at (s[i], w[j])
    bool empty() const { return survivingFraction.empty(); }
    double fractionAt(double spacing, double blockerWidth) const {
        auto findCell = [](const vector<double>& axisValues, double value, size_t& lowerIdx, double& fractionOut) {
            if (axisValues.size() == 1 || value <= axisValues.front()) { lowerIdx = 0; fractionOut = 0; return; }
            if (value >= axisValues.back()) { lowerIdx = axisValues.size() - 2; fractionOut = 1; return; }
            size_t upperIdx = (size_t)(upper_bound(axisValues.begin(), axisValues.end(), value) - axisValues.begin());
            lowerIdx = upperIdx - 1; fractionOut = (value - axisValues[lowerIdx]) / (axisValues[upperIdx] - axisValues[lowerIdx]);
        };
        size_t spacingCell, widthCell; double spacingFraction, widthFraction;
        findCell(spacings, spacing, spacingCell, spacingFraction); findCell(blockerWidths, blockerWidth, widthCell, widthFraction);
        size_t widthCount = blockerWidths.size();
        auto gridValue = [&](size_t spacingIdx, size_t widthIdx) { return survivingFraction[min(spacingIdx, spacings.size() - 1) * widthCount + min(widthIdx, widthCount - 1)]; };
        return (1 - spacingFraction) * (1 - widthFraction) * gridValue(spacingCell, widthCell) + spacingFraction * (1 - widthFraction) * gridValue(spacingCell + 1, widthCell) + (1 - spacingFraction) * widthFraction * gridValue(spacingCell, widthCell + 1) + spacingFraction * widthFraction * gridValue(spacingCell + 1, widthCell + 1);
    }
};

// Everything the v1 captable holds for one layer.
struct LayerCapEnvTables {
    CouplingCurve curveByState[4];            // unblocked coupling curve per vertical state (WIDTH ANY)
    map<double, CouplingCurve> curvesByWidth[4];  // width axis: curve per (state, wire width); empty for WIDTH ANY tables
    int widthMode = -1;         // -1 = no CAPTABLE yet, 0 = WIDTH ANY, 1 = numeric widths
    bool hasState[4] = {false, false, false, false};
    bool untaggedTable = false;        // the layer's table had no ENV tag: one curve used for every state
    DensityCurve densityCurve[2];       // [0] = nearest layer below, [1] = nearest layer above
    BlockerTable blockerTable[4];          // per vertical state
    // A missing state falls back to the closest one present: BOTH -> BELOW -> ABOVE -> NONE, ABOVE/BELOW -> NONE.
    int presentState(int state) const {
        if (hasState[state]) return state;
        if (state == ENV_BOTH) return hasState[ENV_BELOW] ? ENV_BELOW : (hasState[ENV_ABOVE] ? ENV_ABOVE : ENV_NONE);
        return ENV_NONE;
    }
    int presentBlockerState(int state) const {
        if (!blockerTable[state].empty()) return state;
        if (state == ENV_BOTH) return !blockerTable[ENV_BELOW].empty() ? ENV_BELOW : (!blockerTable[ENV_ABOVE].empty() ? ENV_ABOVE : ENV_NONE);
        return ENV_NONE;
    }
};

// Weights of the four vertical states for metal densities below / above (0 = nothing, 1 = solid).  With one side
// empty this is exactly the study's formula c = c_none - f * (c_none - c_solid); with both sides partly filled it
// blends the four corners bilinearly (an assumption, not measured yet).
inline void verticalStateWeights(const LayerCapEnvTables& tables, double densityBelow, double densityAbove, double weights[4]) {
    double factorBelow = tables.densityCurve[0].factorAt(densityBelow), factorAbove = tables.densityCurve[1].factorAt(densityAbove);
    weights[ENV_NONE] = (1 - factorBelow) * (1 - factorAbove); weights[ENV_BELOW] = factorBelow * (1 - factorAbove);
    weights[ENV_ABOVE] = (1 - factorBelow) * factorAbove;      weights[ENV_BOTH] = factorBelow * factorAbove;
}

// Coupling per um of ONE vertical state e (already resolved) at spacing s for a wire of width w.
// Width axis: interpolated linearly in log(width) between the two nearest table widths, clamped at the ends
// (width study: <= 0.45% off between grid widths; linear in width was up to 1.4% off).
inline double couplingAtWidth(const LayerCapEnvTables& tables, int state, double spacing, double width) {
    const map<double, CouplingCurve>& curves = tables.curvesByWidth[state];
    if (curves.empty()) return tables.curveByState[state].valueAt(spacing);
    if (curves.size() == 1 || width <= curves.begin()->first) return curves.begin()->second.valueAt(spacing);
    if (width >= curves.rbegin()->first) return curves.rbegin()->second.valueAt(spacing);
    auto upperWidth = curves.upper_bound(width);
    auto lowerWidth = prev(upperWidth);
    double fraction = log(width / lowerWidth->first) / log(upperWidth->first / lowerWidth->first);
    double lowerValue = lowerWidth->second.valueAt(spacing), upperValue = upperWidth->second.valueAt(spacing);
    return lowerValue + fraction * (upperValue - lowerValue);
}
// A facing pair of widths wA, wB (each = the wire's extent across the gap): geometric mean of the two wires'
// own-width values (width study: 0.52% mean / 1.98% worst over 64 unequal pairs; the average width was up to 11%
// off).  WIDTH ANY tables: the one curve, unchanged.
inline double pairCouplingForState(const LayerCapEnvTables& tables, int state, double spacing, double widthA, double widthB) {
    if (tables.curvesByWidth[state].empty()) return tables.curveByState[state].valueAt(spacing);
    double valueA = couplingAtWidth(tables, state, spacing, widthA), valueB = couplingAtWidth(tables, state, spacing, widthB);
    return sqrt(valueA * valueB);
}

struct Tech {
    vector<Layer> layers;  // sorted bottom -> top by zBottom
    double epsilonR = 3.9;
    double fringeFactor = 1.0;
    double halo = 1.0;
    vector<double> haloOfLayer;    // HALO <layer> <um>: that layer's own reach (0 = the global HALO); empty = none given
    vector<pair<string, double>> haloLines;   // HALO <layer> <um> lines as read (resolved once the layers are known)
    double haloFor(int layer) const { return layer < (int)haloOfLayer.size() && haloOfLayer[layer] > 0 ? haloOfLayer[layer] : halo; }
    // RUNFACTOR blocks of the captable (far same-layer rows): per layer, per width, per spacing -> (run / spacing, factor)
    vector<map<double, map<double, vector<pair<double, double>>>>> runFactors;
    bool mergeFragmentsOn = true;  // MERGE_FRAGMENTS ON|OFF: merge fragmented same-net wires after parsing
    double minRunLength = 0;     // um; facing runs shorter than this get no cuts of their own (MIN_RUN); 0 = off
    double maxResistorLength = 0;  // um; if > 0, wires are cut so no resistor is longer than this (MAX_SEG_LEN)
    bool useCaptable = false;    // COUPLING_MODEL TABLE: same-layer coupling comes from `curves`, not the formula
    bool capEnvOn = false;    // CAP_ENV ON: sidewall C from the v1 captable (vertical state, density, blockers)
    double densityWindow = 1.0;  // DENSITY_WINDOW (um): length of the windows the layer density is measured over
    string captableFile;      // CAPTABLE_FILE (path as written in tech.cfg)
    vector<CouplingCurve> captableCurves;  // one per layer index; an empty curve means "no table for this layer"
                              // (= the ENV NONE curve, or the untagged curve; width tables: the narrowest width's
                              // NONE curve -- only used for checks, extraction goes through sameLayerCouplingPerUm)
    vector<LayerCapEnvTables> capEnvTables;  // v1 captable per layer: curves per vertical state, density, blocker tables
    map<string, double> viaCutResistance; // ohm per cut, by cut-layer name (CUT_R lines); a via's R = viaCutResistance / number of cuts
    bool interlayerOn = false;     // INTERLAYER ON: adjacent-layer coupling from the FastCap2 inter-layer table
    string interlayerFile;    // INTERLAYER_FILE (as written); interlayerPath = resolved against the tech file's folder
    string interlayerPath;
    bool crossingArmOn = false;       // INTERLAYER_ARM ON: crossing arm factors (needs INTERLAYER ON)
    bool crossingDedupOn = false;     // INTERLAYER_DEDUP ON: one crossing value per spot (needs INTERLAYER ON)
    bool groundOn = false;    // GROUND ON: capacitance to the substrate, model v3 (GROUND_V3_FILE, shape-based)
    string groundV3File, groundV3Path;
    bool bruteCheckOn = true;   // --check=off: skip the brute-force double checks (they compare every shape with every other: too slow for a whole chip)
    bool parallelWidthAtEdge = true;   // PARALLEL_WIDTH_AT_EDGE (ON by default): side-by-side inter-layer runs take the width ratio at e = 0 (Interlayer.cpp)
    bool groundUncounted = true;   // GROUND_UNCOUNTED (ON by default): see GroundV3.cpp (only metal pex couples to shields the ground)
    bool tipOn = false, groundNearOn = false;   // INTERLAYER_TIP, GROUND_NEAR: near misses on the next layer (Interlayer.cpp); need INTERLAYER_NEAR_FILE
    string nearFile, nearPath;
    bool groundLoneOn = false;     // GROUND_LONE ON: isolated ground corrected from the LONE rows of the ground file (GroundV3.cpp)
    double groundSection = 0;      // GROUND_SECTION <um> (0 = off, the default): see GroundV3.cpp (ground shielding per section of a long piece)
    bool groundMirror = false;  // GROUND_MIRROR ON (v3 only): metal past the die edge = mirror images of the die
    string crossingArmFile, crossingArmPath;  // INTERLAYER_ARM_FILE, resolved like INTERLAYER_FILE
    bool stretchEndsOn = false;       // SAMELAYER_END ON: extra coupling at the ends of same-layer facing stretches
    string stretchEndFile, stretchEndPath;  // SAMELAYER_END_FILE, resolved like INTERLAYER_FILE
    bool samelayerOuterOn = false;   // SAMELAYER_OUTER ON: same-layer pairs scaled for metal on the wires' outer sides (Outer.cpp)
    string samelayerOuterFile, samelayerOuterPath;  // SAMELAYER_OUTER_FILE, resolved like INTERLAYER_FILE
    bool thirdLayerOn = false;   // INTERLAYER_THIRD ON: crossings reduced for metal below / above them (Interlayer.cpp)
    string thirdLayerFile, thirdLayerPath;   // INTERLAYER_THIRD_FILE, resolved like INTERLAYER_FILE
    bool longArmOn = false;      // INTERLAYER_LONGARM ON: crossings of wires longer than the crossing table's (Interlayer.cpp)
    bool longArmExtend = false;  // INTERLAYER_LONGARM_EXTEND ON: past the table's longest wire, extend in log(length); OFF (default, Dec 31): hold the longest row
    string longArmFile, longArmPath;   // INTERLAYER_LONGARM_FILE, resolved like INTERLAYER_FILE
    bool stretchEndPlanesOn = false; // SAMELAYER_END_PLANES ON: metal below / above the tip also cuts the end extra (needs CAP_ENV)
    bool samelayerFarOn = false; // SAMELAYER_FAR ON: openings between blocking wires and wires hidden behind others count less (needs CAP_ENV)
    bool stretchEndFacingOn = false; // SAMELAYER_END_FACING ON: metal of the net that goes on also counts when it faces the fingertip (needs SAMELAYER_END_ENV)
    bool stretchEndEnvOn = false;    // SAMELAYER_END_ENV ON: v2, the ends' surroundings (ENDINLINE / ENDFAR in the end table)
    bool stretchEndUsesLocalCapEnv = true;  // SAMELAYER_END_CAPENV LOCAL|NONE: with CAP_ENV ON, the ends use CAP_ENV's per-um value
                                 // at each end (LOCAL) or the unshielded one (NONE)

    int layerIndex(const string& layerName) const {
        for (size_t idx = 0; idx < layers.size(); ++idx)
            if (layers[idx].name == layerName) return (int)idx;
        return -1;
    }
    double permittivity() const { return EPS0_FF_PER_UM * epsilonR; }
    // Vertical dielectric gap between layer lo and lo+1
    double verticalGapAbove(int lowerLayer) const {
        return layers[lowerLayer + 1].zBottom - (layers[lowerLayer].zBottom + layers[lowerLayer].thickness);
    }
};

// CAP_ENV OFF table lookup: the NONE curve (WIDTH ANY: exactly t.curves, as before).
// Short-run factor of a far same-layer row (captable RUNFACTOR blocks): a facing run of length L at spacing s couples
// per_um(s) * L * f(L / s), with f < 1 for runs short against the spacing (the per-um value of a far row comes from
// long lines).  1 where the layer has no RUNFACTOR blocks, and up to the last plain row (the rows the line-end table
// was made with); between that row and the first factor row f is blended in log(spacing).  For runs longer than the
// last row, the missing part shrinks as 1 / run (a fixed shortfall at each end).
inline double runFactorRows(const vector<pair<double, double>>& rows, double ratio) {
    if (rows.empty()) return 1.0;
    if (ratio <= rows.front().first) return rows.front().second;
    if (ratio >= rows.back().first) return 1.0 - (1.0 - rows.back().second) * rows.back().first / ratio;
    size_t idx = 0;
    while (rows[idx + 1].first < ratio) ++idx;
    double weight = log(ratio / rows[idx].first) / log(rows[idx + 1].first / rows[idx].first);
    return rows[idx].second + weight * (rows[idx + 1].second - rows[idx].second);
}
inline double runFactorAtWidth(const map<double, vector<pair<double, double>>>& bySpacing, double plainLast, double spacing, double ratio) {
    if (bySpacing.empty()) return 1.0;
    double firstFactor = bySpacing.begin()->first;
    if (spacing <= plainLast) return 1.0;
    if (spacing < firstFactor) {   // between the last plain row and the first factor row
        double weight = log(spacing / plainLast) / log(firstFactor / plainLast);
        return 1.0 + weight * (runFactorRows(bySpacing.begin()->second, ratio) - 1.0);
    }
    auto upper = bySpacing.lower_bound(spacing);
    if (upper == bySpacing.end()) return runFactorRows(prev(upper)->second, ratio);
    if (upper == bySpacing.begin() || fabs(upper->first - spacing) < 1e-9) return runFactorRows(upper->second, ratio);
    auto lower = prev(upper);
    double weight = log(spacing / lower->first) / log(upper->first / lower->first);
    return runFactorRows(lower->second, ratio) + weight * (runFactorRows(upper->second, ratio) - runFactorRows(lower->second, ratio));
}
inline double sameLayerRunFactor(const Tech& tech, int layer, double spacing, double run, double widthA, double widthB) {
    if (layer >= (int)tech.runFactors.size() || tech.runFactors[layer].empty() || spacing <= 0) return 1.0;
    const auto& byWidth = tech.runFactors[layer];
    // the last plain row: the largest NONE-curve spacing below the first factor spacing
    double firstFactor = 1e300;
    for (auto& width : byWidth) if (!width.second.empty()) firstFactor = min(firstFactor, width.second.begin()->first);
    double plainLast = 0;
    const LayerCapEnvTables& tables = tech.capEnvTables[layer];
    const CouplingCurve* curve = tables.curvesByWidth[ENV_NONE].empty() ? &tech.captableCurves[layer] : &tables.curvesByWidth[ENV_NONE].begin()->second;
    for (double rowSpacing : curve->spacings) if (rowSpacing < firstFactor - 1e-9) plainLast = rowSpacing;
    if (plainLast <= 0) plainLast = firstFactor;
    auto atWidth = [&](double width) {   // interpolated in log(width) between the table's widths, clamped at the ends
        auto upper = byWidth.lower_bound(width);
        if (upper == byWidth.end()) return runFactorAtWidth(prev(upper)->second, plainLast, spacing, run / spacing);
        if (upper == byWidth.begin() || fabs(upper->first - width) < 1e-9) return runFactorAtWidth(upper->second, plainLast, spacing, run / spacing);
        auto lower = prev(upper);
        double weight = log(width / lower->first) / log(upper->first / lower->first);
        double low = runFactorAtWidth(lower->second, plainLast, spacing, run / spacing), high = runFactorAtWidth(upper->second, plainLast, spacing, run / spacing);
        return low + weight * (high - low);
    };
    return sqrt(atWidth(widthA) * atWidth(widthB));
}

inline double sameLayerCouplingPerUm(const Tech& tech, int layer, double spacing, double widthA, double widthB) {
    if (layer >= (int)tech.capEnvTables.size() || tech.capEnvTables[layer].curvesByWidth[ENV_NONE].empty()) return tech.captableCurves[layer].valueAt(spacing);
    return pairCouplingForState(tech.capEnvTables[layer], ENV_NONE, spacing, widthA, widthB);
}
// CAP_ENV ON lookup.  denBelow / denAbove: metal density (0..1) of the nearest layer below / above over the pair;
// wA, wB: the two wires' widths across the gap (only used by width tables).
inline double capEnvCouplingPerUm(const Tech& tech, int layer, double spacing, double densityBelow, double densityAbove,
                             double widthA = 0, double widthB = 0) {
    const LayerCapEnvTables& tables = tech.capEnvTables[layer];
    double stateWeights[4]; verticalStateWeights(tables, densityBelow, densityAbove, stateWeights);
    double couplingPerUm = 0;
    for (int state = 0; state < 4; ++state)
        if (stateWeights[state] > 0) couplingPerUm += stateWeights[state] * pairCouplingForState(tables, tables.presentState(state), spacing, widthA, widthB);
    return couplingPerUm;
}
// Fraction of the unblocked coupling that survives a same-layer blocker of width bw.  No BLOCKTABLE for the layer
// at all = 0, i.e. today's behaviour (a blocked stretch couples nothing).
inline double capEnvBlockedFraction(const Tech& tech, int layer, double spacing, double blockerWidth, double densityBelow, double densityAbove) {
    const LayerCapEnvTables& tables = tech.capEnvTables[layer];
    if (tables.blockerTable[ENV_NONE].empty()) return 0.0;
    double stateWeights[4]; verticalStateWeights(tables, densityBelow, densityAbove, stateWeights);
    double fraction = 0;
    for (int state = 0; state < 4; ++state)
        if (stateWeights[state] > 0) fraction += stateWeights[state] * tables.blockerTable[tables.presentBlockerState(state)].fractionAt(spacing, blockerWidth);
    return fraction;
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
// holds, i.e. what extraction uses today); missing states fall back as in LayerCapEnvTables::presentState.
inline bool loadCaptable(const string& path, Tech& tech) {
    ifstream file(path);
    if (!file) {
        fprintf(stderr, "error: cannot open captable file '%s'\n", path.c_str());
        return false;
    }
    if (!tech.interlayerFile.empty()) {   // relative to the tech file's folder, like the captable
        tech.interlayerPath = tech.interlayerFile;
        size_t lastSlash = path.find_last_of("/\\");
        if (tech.interlayerPath[0] != '/' && lastSlash != string::npos) tech.interlayerPath = path.substr(0, lastSlash + 1) + tech.interlayerPath;
    }
    if (!tech.groundV3File.empty()) {
        tech.groundV3Path = tech.groundV3File;
        size_t lastSlash = path.find_last_of("/\\");
        if (tech.groundV3Path[0] != '/' && lastSlash != string::npos) tech.groundV3Path = path.substr(0, lastSlash + 1) + tech.groundV3Path;
    }
    if (!tech.crossingArmFile.empty()) {
        tech.crossingArmPath = tech.crossingArmFile;
        size_t lastSlash = path.find_last_of("/\\");
        if (tech.crossingArmPath[0] != '/' && lastSlash != string::npos) tech.crossingArmPath = path.substr(0, lastSlash + 1) + tech.crossingArmPath;
    }
    if (!tech.longArmFile.empty()) {
        tech.longArmPath = tech.longArmFile;
        size_t lastSlash = path.find_last_of("/\\");
        if (tech.longArmPath[0] != '/' && lastSlash != string::npos) tech.longArmPath = path.substr(0, lastSlash + 1) + tech.longArmPath;
    }
    if (!tech.nearFile.empty()) {
        tech.nearPath = tech.nearFile;
        size_t lastSlash = path.find_last_of("/\\");
        if (tech.nearPath[0] != '/' && lastSlash != string::npos) tech.nearPath = path.substr(0, lastSlash + 1) + tech.nearPath;
    }
    if (!tech.thirdLayerFile.empty()) {
        tech.thirdLayerPath = tech.thirdLayerFile;
        size_t lastSlash = path.find_last_of("/\\");
        if (tech.thirdLayerPath[0] != '/' && lastSlash != string::npos) tech.thirdLayerPath = path.substr(0, lastSlash + 1) + tech.thirdLayerPath;
    }
    if (!tech.samelayerOuterFile.empty()) {
        tech.samelayerOuterPath = tech.samelayerOuterFile;
        size_t lastSlash = path.find_last_of("/\\");
        if (tech.samelayerOuterPath[0] != '/' && lastSlash != string::npos) tech.samelayerOuterPath = path.substr(0, lastSlash + 1) + tech.samelayerOuterPath;
    }
    if (!tech.stretchEndFile.empty()) {
        tech.stretchEndPath = tech.stretchEndFile;
        size_t lastSlash = path.find_last_of("/\\");
        if (tech.stretchEndPath[0] != '/' && lastSlash != string::npos) tech.stretchEndPath = path.substr(0, lastSlash + 1) + tech.stretchEndPath;
    }
    tech.captableCurves.assign(tech.layers.size(), CouplingCurve());
    tech.capEnvTables.assign(tech.layers.size(), LayerCapEnvTables());
    tech.runFactors.assign(tech.layers.size(), {});
    vector<pair<double, double>>* runRows = nullptr;   // the RUNFACTOR block being read (nullptr: skipped, ENV other than NONE)
    bool inRunFactor = false;
    string line;
    int lineNumber = 0;
    enum Mode { NONE_OPEN, CURVE, DENS, BLOCK } openBlock = NONE_OPEN;
    CouplingCurve* curve = nullptr;
    DensityCurve* curDensity = nullptr;
    BlockerTable* curBlocker = nullptr;
    vector<array<double, 3>> blockerRows;   // rows of the BLOCKTABLE being read
    string blockName;                 // for messages, e.g. "met1 ENV BELOW"
    int curLayer = -1, curState = -1;
    bool curWidthAny = true;
    set<string> seenBlocks;
    auto fail = [&](const string& message) {
        fprintf(stderr, "error: %s:%d: %s\n", path.c_str(), lineNumber, message.c_str());
        return false;
    };
    auto findLayer = [&](const string& layerName, int& layerIdxOut) {
        layerIdxOut = tech.layerIndex(layerName);
        return layerIdxOut >= 0;
    };
    while (getline(file, line)) {
        ++lineNumber;
        size_t commentStart = line.find('#');
        if (commentStart != string::npos) line.erase(commentStart);
        istringstream lineStream(line);
        string keyword;
        if (!(lineStream >> keyword)) continue;
        // RUNFACTOR <layer> WIDTH <w> ENV <state> SPACING <s> ... END: a far row's short-run factor (run / spacing, factor)
        if (keyword == "RUNFACTOR") {
            if (openBlock != NONE_OPEN || inRunFactor) return fail("RUNFACTOR found inside another block");
            string layerName, widthKeyword, envKeyword, envValue, spacingKeyword;
            double width, spacing;
            int layerIdx;
            if (!(lineStream >> layerName >> widthKeyword >> width >> envKeyword >> envValue >> spacingKeyword >> spacing) ||
                widthKeyword != "WIDTH" || envKeyword != "ENV" || spacingKeyword != "SPACING")
                return fail("expected: RUNFACTOR <layer> WIDTH <w> ENV <state> SPACING <um>");
            if (!findLayer(layerName, layerIdx)) return fail("unknown layer '" + layerName + "' (not in the tech file)");
            runRows = envValue == "NONE" ? &tech.runFactors[layerIdx][width][spacing] : nullptr;   // extraction uses ENV NONE
            if (runRows) runRows->clear();
            inRunFactor = true; blockName = "RUNFACTOR " + layerName;
            continue;
        }
        if (inRunFactor) {
            if (keyword == "END") { inRunFactor = false; runRows = nullptr; continue; }
            double ratio, factor;
            istringstream rowStream(line);
            if (!(rowStream >> ratio >> factor) || !(ratio > 0) || !(factor >= 0)) return fail("RUNFACTOR row: expected <run/spacing> <factor>, run > 0, factor >= 0");
            if (runRows) {
                if (!runRows->empty() && ratio <= runRows->back().first) return fail("RUNFACTOR rows must have increasing run/spacing");
                runRows->push_back({ratio, factor});
            }
            continue;
        }
        if (keyword == "CAPTABLE" || keyword == "DENSITY" || keyword == "BLOCKTABLE") {
            if (openBlock != NONE_OPEN) return fail(keyword + " found before END of the previous block (" + blockName + ")");
            string layerName;
            if (!(lineStream >> layerName)) return fail("expected a layer name after " + keyword);
            int layerIdx;
            if (!findLayer(layerName, layerIdx)) return fail("unknown layer '" + layerName + "' (not in the tech file)");
            LayerCapEnvTables& tables = tech.capEnvTables[layerIdx];
            if (keyword == "CAPTABLE") {
                string widthKeyword, widthValue, envKeyword, envValue;
                if (!(lineStream >> widthKeyword >> widthValue) || widthKeyword != "WIDTH") return fail("expected: CAPTABLE <layer> WIDTH ANY|<width> [ENV <state>]");
                bool widthAny = (widthValue == "ANY");
                double width = 0;
                if (!widthAny) {
                    char* parseEnd = nullptr;
                    width = strtod(widthValue.c_str(), &parseEnd);
                    if (parseEnd == widthValue.c_str() || *parseEnd != 0 || !(width > 0))
                        return fail("WIDTH must be ANY or a width in um > 0, got '" + widthValue + "'");
                }
                if (tables.widthMode >= 0 && tables.widthMode != (widthAny ? 0 : 1))
                    return fail("layer '" + layerName + "' mixes WIDTH ANY and numeric widths");
                tables.widthMode = widthAny ? 0 : 1;
                int state = -1;
                if (lineStream >> envKeyword) {
                    if (envKeyword != "ENV" || !(lineStream >> envValue)) return fail("expected: CAPTABLE <layer> WIDTH <w> ENV NONE|BELOW|ABOVE|BOTH");
                    state = verticalEnvFromName(envValue);
                    if (state < 0) return fail("unknown ENV '" + envValue + "' (NONE, BELOW, ABOVE or BOTH)");
                }
                string widthTag = widthAny ? "" : " WIDTH " + widthValue;
                bool hasTaggedTables = tables.hasState[1] || tables.hasState[2] || tables.hasState[3] || (tables.hasState[0] && !tables.untaggedTable);
                if (state < 0) {   // old format: one curve (per width) for every state
                    if (hasTaggedTables) return fail("layer '" + layerName + "' mixes a CAPTABLE without ENV and ENV-tagged ones");
                    if (widthAny ? tables.untaggedTable : tables.curvesByWidth[ENV_NONE].count(width) > 0)
                        return fail("second CAPTABLE for layer '" + layerName + "'" + widthTag);
                    tables.untaggedTable = true; tables.hasState[ENV_NONE] = true; state = ENV_NONE;
                    blockName = layerName + widthTag;
                } else {
                    if (tables.untaggedTable) return fail("layer '" + layerName + "' mixes a CAPTABLE without ENV and ENV-tagged ones");
                    if (widthAny ? tables.hasState[state] : tables.curvesByWidth[state].count(width) > 0)
                        return fail("second CAPTABLE for layer '" + layerName + "'" + widthTag + " ENV " + verticalEnvName(state));
                    tables.hasState[state] = true;
                    blockName = layerName + widthTag + " ENV " + verticalEnvName(state);
                }
                curve = widthAny ? &tables.curveByState[state] : &tables.curvesByWidth[state][width];
                curve->layerName = layerName;
                curLayer = layerIdx; curState = state; curWidthAny = widthAny; openBlock = CURVE;
            } else if (keyword == "DENSITY") {
                string side;
                if (!(lineStream >> side) || (side != "BELOW" && side != "ABOVE")) return fail("expected: DENSITY <layer> BELOW|ABOVE");
                int sideIdx = side == "BELOW" ? 0 : 1;
                if (!seenBlocks.insert("DENSITY " + layerName + " " + side).second) return fail("second DENSITY " + layerName + " " + side);
                curDensity = &tables.densityCurve[sideIdx]; blockName = "DENSITY " + layerName + " " + side; openBlock = DENS;
            } else {
                string envKeyword, envValue;
                if (!(lineStream >> envKeyword >> envValue) || envKeyword != "ENV") return fail("expected: BLOCKTABLE <layer> ENV NONE|BELOW|ABOVE|BOTH");
                int state = verticalEnvFromName(envValue);
                if (state < 0) return fail("unknown ENV '" + envValue + "' (NONE, BELOW, ABOVE or BOTH)");
                if (!tables.blockerTable[state].empty() || !seenBlocks.insert("BLOCK " + layerName + " " + envValue).second)
                    return fail("second BLOCKTABLE " + layerName + " ENV " + envValue);
                curBlocker = &tables.blockerTable[state]; blockerRows.clear(); blockName = "BLOCKTABLE " + layerName + " ENV " + envValue; openBlock = BLOCK;
            }
        } else if (keyword == "END") {
            if (openBlock == NONE_OPEN) return fail("END without CAPTABLE");
            if (openBlock == CURVE) {
                if (curve->spacings.size() < 2) return fail("table for '" + blockName + "' needs at least 2 rows");
                if (curState == ENV_NONE && curWidthAny) tech.captableCurves[curLayer] = *curve;   // what extraction uses
            } else if (openBlock == DENS) {
                if (curDensity->densities.size() < 2) return fail(blockName + " needs at least 2 rows");
            } else {   // BLOCK: rows must form a full spacing x width grid
                if (blockerRows.empty()) return fail(blockName + " has no rows");
                vector<double> spacings, widths;
                for (auto& row : blockerRows) { spacings.push_back(row[0]); widths.push_back(row[1]); }
                auto sortUnique = [](vector<double>& values) {
                    sort(values.begin(), values.end());
                    vector<double> unique;
                    for (double value : values) if (unique.empty() || fabs(value - unique.back()) > 1e-9) unique.push_back(value);
                    values = unique;
                };
                sortUnique(spacings); sortUnique(widths);
                if (spacings.size() * widths.size() != blockerRows.size())
                    return fail(blockName + ": rows do not form a full grid (" + to_string(spacings.size()) + " spacings x " +
                                to_string(widths.size()) + " widths needs " + to_string(spacings.size() * widths.size()) +
                                " rows, got " + to_string(blockerRows.size()) + ")");
                curBlocker->spacings = spacings; curBlocker->blockerWidths = widths; curBlocker->survivingFraction.assign(spacings.size() * widths.size(), -1);
                for (auto& row : blockerRows) {
                    size_t spacingIdx = (size_t)(lower_bound(spacings.begin(), spacings.end(), row[0] - 1e-9) - spacings.begin());
                    size_t widthIdx = (size_t)(lower_bound(widths.begin(), widths.end(), row[1] - 1e-9) - widths.begin());
                    double& slot = curBlocker->survivingFraction[spacingIdx * widths.size() + widthIdx];
                    if (slot >= 0) return fail(blockName + ": spacing " + to_string(row[0]) + " width " + to_string(row[1]) + " given twice");
                    slot = row[2];
                }
            }
            openBlock = NONE_OPEN; curve = nullptr; curDensity = nullptr; curBlocker = nullptr;
        } else {
            if (openBlock == NONE_OPEN) return fail("data row outside a CAPTABLE block");
            istringstream rowStream(line);
            string extra;
            if (openBlock == CURVE) {
                double spacing, coupling;
                if (!(rowStream >> spacing >> coupling)) return fail("expected a row: <spacing_um> <coupling_fF_per_um>");
                if (rowStream >> extra) return fail("unexpected third column (a row is <spacing_um> <coupling_fF_per_um>)");
                if (!(spacing > 0)) return fail("spacing must be > 0");
                if (!(coupling >= 0)) return fail("coupling must be >= 0");
                if (!curve->spacings.empty() && !(spacing > curve->spacings.back()))
                    return fail("spacing must be strictly increasing within a table");
                curve->spacings.push_back(spacing);
                curve->couplingPerUm.push_back(coupling);
            } else if (openBlock == DENS) {
                double density, factor;
                if (!(rowStream >> density >> factor) || (rowStream >> extra)) return fail("expected a row: <density 0..1> <f 0..1>");
                if (!(density >= 0 && density <= 1)) return fail("density must be in [0, 1]");
                if (!(factor >= 0 && factor <= 1)) return fail("f must be in [0, 1]");
                if (!curDensity->densities.empty() && !(density > curDensity->densities.back())) return fail("density must be strictly increasing");
                curDensity->densities.push_back(density); curDensity->factors.push_back(factor);
            } else {
                double spacing, blockerWidth, fraction;
                if (!(rowStream >> spacing >> blockerWidth >> fraction) || (rowStream >> extra))
                    return fail("expected a row: <spacing_um> <blocker_width_um> <fraction 0..1>");
                if (!(spacing > 0) || !(blockerWidth > 0)) return fail("spacing and blocker width must be > 0");
                if (!(fraction >= 0 && fraction <= 1)) return fail("fraction must be in [0, 1]");
                blockerRows.push_back({spacing, blockerWidth, fraction});
            }
        }
    }
    if (openBlock != NONE_OPEN) return fail("missing END for " + blockName);
    for (size_t layerIdx = 0; layerIdx < tech.layers.size(); ++layerIdx) {
        const LayerCapEnvTables& tables = tech.capEnvTables[layerIdx];
        bool hasNonNoneState = tables.hasState[1] || tables.hasState[2] || tables.hasState[3];
        if (hasNonNoneState && !tables.hasState[ENV_NONE]) {
            fprintf(stderr, "error: %s: layer %s has ENV-tagged CAPTABLEs but no ENV NONE\n", path.c_str(), tech.layers[layerIdx].name.c_str());
            return false;
        }
        if (tables.widthMode == 1) {   // width axis: every state present has the same widths as ENV NONE
            for (int state = 1; state < 4; ++state) {
                if (!tables.hasState[state]) continue;
                bool same = tables.curvesByWidth[state].size() == tables.curvesByWidth[ENV_NONE].size();
                for (auto itState = tables.curvesByWidth[state].begin(), itNone = tables.curvesByWidth[ENV_NONE].begin(); same && itState != tables.curvesByWidth[state].end(); ++itState, ++itNone)
                    same = fabs(itState->first - itNone->first) < 1e-12;
                if (!same) {
                    fprintf(stderr, "error: %s: layer %s ENV %s has different widths than its ENV NONE\n", path.c_str(),
                            tech.layers[layerIdx].name.c_str(), verticalEnvName(state));
                    return false;
                }
            }
            tech.captableCurves[layerIdx] = tables.curvesByWidth[ENV_NONE].begin()->second;   // narrowest width: used by the checks only
        }
        bool hasTaggedBlockers = !tables.blockerTable[1].empty() || !tables.blockerTable[2].empty() || !tables.blockerTable[3].empty();
        if (hasTaggedBlockers && tables.blockerTable[ENV_NONE].empty()) {
            fprintf(stderr, "error: %s: layer %s has BLOCKTABLEs but no BLOCKTABLE ENV NONE\n", path.c_str(), tech.layers[layerIdx].name.c_str());
            return false;
        }
    }
    return true;
}

// COUPLING_MODEL TABLE needs a table on every layer. Called after the tech file is read, and again if
// the model is switched on the command line.
inline bool checkCaptableCoversLayers(const Tech& tech) {
    if (!tech.useCaptable) return true;
    if (tech.captableFile.empty()) {
        fprintf(stderr, "error: COUPLING_MODEL TABLE needs a CAPTABLE_FILE line in the tech file\n");
        return false;
    }
    for (size_t layerIdx = 0; layerIdx < tech.layers.size(); ++layerIdx) {
        if (layerIdx >= tech.captableCurves.size() || tech.captableCurves[layerIdx].empty()) {
            fprintf(stderr, "error: COUPLING_MODEL TABLE but layer '%s' has no CAPTABLE in '%s'\n",
                    tech.layers[layerIdx].name.c_str(), tech.captableFile.c_str());
            return false;
        }
        if (tech.captableCurves[layerIdx].spacings.back() < tech.haloFor((int)layerIdx))
            fprintf(stderr,
                    "note: layer %s table ends at %.3f um, below HALO %.3f um: pairs in between get no coupling\n",
                    tech.layers[layerIdx].name.c_str(), tech.captableCurves[layerIdx].spacings.back(), tech.haloFor((int)layerIdx));
    }
    return true;
}

inline string upperCase(string text) {
    for (char& letter : text) letter = (char)toupper((unsigned char)letter);
    return text;
}

// The tech-file keywords that are a plain ON / OFF switch, and the Tech setting each one sets (nullptr: not one).
inline bool Tech::*onOffKeywordFlag(const string& keyword) {
    static const map<string, bool Tech::*> FLAGS = {
        {"MERGE_FRAGMENTS", &Tech::mergeFragmentsOn},
        {"CAP_ENV", &Tech::capEnvOn},
        {"SAMELAYER_END_ENV", &Tech::stretchEndEnvOn},
        {"SAMELAYER_END_FACING", &Tech::stretchEndFacingOn},
        {"SAMELAYER_FAR", &Tech::samelayerFarOn},
        {"SAMELAYER_END_PLANES", &Tech::stretchEndPlanesOn},
        {"INTERLAYER_THIRD", &Tech::thirdLayerOn},
        {"GROUND_LONE", &Tech::groundLoneOn},
        {"INTERLAYER_TIP", &Tech::tipOn},
        {"GROUND_NEAR", &Tech::groundNearOn},
        {"INTERLAYER_LONGARM", &Tech::longArmOn},
        {"INTERLAYER_LONGARM_EXTEND", &Tech::longArmExtend},
        {"SAMELAYER_END", &Tech::stretchEndsOn},
        {"GROUND", &Tech::groundOn},
        {"INTERLAYER_DEDUP", &Tech::crossingDedupOn},
        {"INTERLAYER_ARM", &Tech::crossingArmOn},
        {"INTERLAYER", &Tech::interlayerOn},
        {"GROUND_MIRROR", &Tech::groundMirror},
        {"GROUND_UNCOUNTED", &Tech::groundUncounted},
        {"PARALLEL_WIDTH_AT_EDGE", &Tech::parallelWidthAtEdge},
        {"SAMELAYER_OUTER", &Tech::samelayerOuterOn},
    };
    auto found = FLAGS.find(keyword);
    return found == FLAGS.end() ? nullptr : found->second;
}

inline bool loadTech(const string& path, Tech& tech) {
    ifstream file(path);
    if (!file) {
        fprintf(stderr, "error: cannot open tech file '%s'\n", path.c_str());
        return false;
    }
    string line;
    vector<pair<string, double>> sheetResistanceLines;
    while (getline(file, line)) {
        size_t commentStart = line.find('#');
        if (commentStart != string::npos) line.erase(commentStart);
        istringstream lineStream(line);
        string keyword;
        if (!(lineStream >> keyword)) continue;
        if (bool Tech::*flag = onOffKeywordFlag(keyword)) {   // the ON / OFF switches
            string value;
            lineStream >> value;
            value = upperCase(value);
            if (value != "ON" && value != "OFF") {
                fprintf(stderr, "error: bad %s line (expected ON or OFF): %s\n", keyword.c_str(), line.c_str());
                return false;
            }
            tech.*flag = value == "ON";
        } else if (keyword == "LAYER") {
            Layer layerEntry;
            if (!(lineStream >> layerEntry.name >> layerEntry.zBottom >> layerEntry.thickness >> layerEntry.minSpacing >> layerEntry.defaultWidth)) {
                fprintf(stderr, "error: bad LAYER line: %s\n", line.c_str());
                return false;
            }
            tech.layers.push_back(layerEntry);
        } else if (keyword == "EPS_R") {
            lineStream >> tech.epsilonR;
        } else if (keyword == "FRINGE_FACTOR") {
            lineStream >> tech.fringeFactor;
        } else if (keyword == "INTERLAYER_LONGARM_FILE") {
            lineStream >> tech.longArmFile;
        } else if (keyword == "INTERLAYER_NEAR_FILE") {
            lineStream >> tech.nearFile;
        } else if (keyword == "INTERLAYER_THIRD_FILE") {
            lineStream >> tech.thirdLayerFile;
        } else if (keyword == "GROUND_SECTION") {   // GROUND_SECTION <um>: 0 = off
            if (!(lineStream >> tech.groundSection) || tech.groundSection < 0) {
                fprintf(stderr, "error: bad GROUND_SECTION line (expected GROUND_SECTION <um>, 0 = off): %s\n", line.c_str());
                return false;
            }
        } else if (keyword == "HALO") {   // HALO <um>  or  HALO <layer> <um>
            string first;
            lineStream >> first;
            char* parseEnd = nullptr;
            double value = strtod(first.c_str(), &parseEnd);
            if (parseEnd != first.c_str() && *parseEnd == 0) tech.halo = value;
            else {
                double layerHalo;
                if (!(lineStream >> layerHalo) || !(layerHalo > 0)) {
                    fprintf(stderr, "error: bad HALO line (expected HALO <um> or HALO <layer> <um>): %s\n", line.c_str());
                    return false;
                }
                tech.haloLines.push_back({first, layerHalo});
            }
        } else if (keyword == "MIN_RUN") {
            if (!(lineStream >> tech.minRunLength) || !(tech.minRunLength >= 0)) {
                fprintf(stderr, "error: bad MIN_RUN line (expected a length in um, 0 = off): %s\n", line.c_str());
                return false;
            }
        } else if (keyword == "DENSITY_WINDOW") {
            if (!(lineStream >> tech.densityWindow) || !(tech.densityWindow > 0)) {
                fprintf(stderr, "error: bad DENSITY_WINDOW line (expected a length in um > 0): %s\n", line.c_str());
                return false;
            }
        } else if (keyword == "MAX_SEG_LEN") {
            if (!(lineStream >> tech.maxResistorLength) || tech.maxResistorLength < 0) {
                fprintf(stderr, "error: bad MAX_SEG_LEN line (expected a length in um, 0 = off): %s\n", line.c_str());
                return false;
            }
        } else if (keyword == "COUPLING_MODEL") {
            string model;
            lineStream >> model;
            if (model == "TABLE") tech.useCaptable = true;
            else if (model == "ANALYTIC") tech.useCaptable = false;
            else {
                fprintf(stderr, "error: COUPLING_MODEL must be ANALYTIC or TABLE, got '%s'\n", model.c_str());
                return false;
            }
        } else if (keyword == "CAPTABLE_FILE") {
            lineStream >> tech.captableFile;
        } else if (keyword == "INTERLAYER_FILE") {
            lineStream >> tech.interlayerFile;
        } else if (keyword == "INTERLAYER_ARM_FILE") {
            lineStream >> tech.crossingArmFile;
        } else if (keyword == "SAMELAYER_END_FILE") {
            lineStream >> tech.stretchEndFile;
        } else if (keyword == "SAMELAYER_OUTER_FILE") {
            lineStream >> tech.samelayerOuterFile;
        } else if (keyword == "GROUND_FILE") {
            fprintf(stderr, "error: GROUND_FILE (ground model v1) was removed -- v1 is shelved; use GROUND_V3_FILE\n");
            return false;
        } else if (keyword == "SAMELAYER_END_CAPENV") {
            string value;
            lineStream >> value;
            value = upperCase(value);
            if (value == "LOCAL" || value == "NONE") tech.stretchEndUsesLocalCapEnv = value == "LOCAL";
            else {
                fprintf(stderr, "error: bad SAMELAYER_END_CAPENV line (expected LOCAL or NONE): %s\n", line.c_str());
                return false;
            }
        } else if (keyword == "GROUND_V3_FILE") {
            lineStream >> tech.groundV3File;
        } else if (keyword == "GROUND_MODEL") {   // v3 is the only model now: the line is allowed but not needed
            string value;
            lineStream >> value;
            if (upperCase(value) != "V3") {
                fprintf(stderr, "error: bad GROUND_MODEL line (expected V3 (v1 was removed)): %s\n", line.c_str());
                return false;
            }
        } else if (keyword == "RSHEET") {
            string layerName;
            double value;
            if (!(lineStream >> layerName >> value) || !(value >= 0)) {
                fprintf(stderr, "error: bad RSHEET line (expected: RSHEET <layer> <ohm_per_square>): %s\n", line.c_str());
                return false;
            }
            sheetResistanceLines.push_back({layerName, value});  // applied once all layers are known
        } else if (keyword == "CUT_R") {
            string cutLayer;
            double value;
            if (!(lineStream >> cutLayer >> value) || !(value >= 0)) {
                fprintf(stderr, "error: bad CUT_R line (expected: CUT_R <cut_layer> <ohm_per_cut>): %s\n", line.c_str());
                return false;
            }
            tech.viaCutResistance[cutLayer] = value;
        } else {
            fprintf(stderr, "warning: unknown tech keyword '%s'\n", keyword.c_str());
        }
    }
    sort(tech.layers.begin(), tech.layers.end(),
         [](const Layer& first, const Layer& second) { return first.zBottom < second.zBottom; });
    if (tech.layers.empty()) {
        fprintf(stderr, "error: no layers in tech file\n");
        return false;
    }
    for (auto& entry : sheetResistanceLines) {
        int layerIdx = tech.layerIndex(entry.first);
        if (layerIdx < 0) {
            fprintf(stderr, "error: RSHEET for unknown layer '%s' (declare it with LAYER first)\n", entry.first.c_str());
            return false;
        }
        tech.layers[layerIdx].sheetResistance = entry.second;
    }
    if (!tech.haloLines.empty()) {
        tech.haloOfLayer.assign(tech.layers.size(), 0.0);
        for (auto& entry : tech.haloLines) {
            int layerIdx = tech.layerIndex(entry.first);
            if (layerIdx < 0) { fprintf(stderr, "error: HALO %s: unknown layer\n", entry.first.c_str()); return false; }
            tech.haloOfLayer[layerIdx] = entry.second;
        }
    }
    tech.captableCurves.assign(tech.layers.size(), CouplingCurve());
    if (!tech.captableFile.empty()) {
        // a relative captable path is relative to the folder of the tech file
        string captablePath = tech.captableFile;
        size_t lastSlash = path.find_last_of("/\\");
        if (captablePath[0] != '/' && lastSlash != string::npos) captablePath = path.substr(0, lastSlash + 1) + captablePath;
        if (!loadCaptable(captablePath, tech)) return false;
    }
    return checkCaptableCoversLayers(tech);
}

// ---------------------------------------------------------------- design
// One placed via. Its metal pads are ordinary Shapes (isVia = true, viaIndex = this index); the cut
// between them is not a conductor for coupling but it is what carries current between the two layers.
struct Via {
    int id = -1;
    string name;          // name in the DEF, e.g. mcon_170_220
    int net = -1;
    double centerX = 0, centerY = 0;  // centre (um)
    string cutLayer;      // layer of the cut rectangles (not a routing layer); "" if the via has none
    int cutCount = 0;        // number of cut rectangles
    vector<int> padShapeIds;     // segment ids of the metal pads, one per routing layer the via touches
};

struct Design {
    string name;
    double dbuPerMicron = 1000;  // DEF database units per micron
    Rect dieArea;           // microns
    vector<string> netNames;
    vector<char> netIsSupply;
    vector<Shape> shapes;
    vector<Via> vias;
    map<string, int> netIdByName;

    int netIdFor(const string& netName) {
        auto found = netIdByName.find(netName);
        if (found != netIdByName.end()) return found->second;
        int newId = (int)netNames.size();
        netNames.push_back(netName);
        string lowerName;
        for (char letter : netName) lowerName += (char)tolower((unsigned char)letter);
        netIsSupply.push_back(lowerName == "vdd" || lowerName == "gnd" || lowerName == "vss" || lowerName == "vcc");
        netIdByName[netName] = newId;
        return newId;
    }
};

// ---------------------------------------------------------------- DEF parser
// Handles the subset we need: UNITS, DIEAREA, VIAS (RECT shapes), and
// ROUTED/NEW paths in SPECIALNETS (layer width pts) and NETS (layer pts, default width).
// Segments are drawn as rectangles of exactly the stated width, flush at the ends
// (no half-width extension), which matches the abutting fragments in the sample DEF.
class DefParser {
public:
    DefParser(const Tech& techIn, Design& designOut) : tech(techIn), design(designOut) {}

    bool parseFile(const string& path) {
        ifstream file(path);
        if (!file) {
            fprintf(stderr, "error: cannot open DEF '%s'\n", path.c_str());
            return false;
        }
        stringstream contents;
        contents << file.rdbuf();
        tokens = splitTokens(contents.str());
        tokenPos = 0;
        try {
            parseSections();
        } catch (const exception& error) {
            fprintf(stderr, "error: DEF parse failed near token %zu ('%s'): %s\n", tokenPos,
                    tokenPos < tokens.size() ? tokens[tokenPos].c_str() : "<eof>", error.what());
            return false;
        }
        return true;
    }

private:
    const Tech& tech;
    Design& design;
    vector<string> tokens;
    size_t tokenPos = 0;

    struct ViaShape {
        string layer;
        Rect rect;  // DBU, relative to via origin
    };
    map<string, vector<ViaShape>> viaShapesByName;
    set<string> warnedKeys;

    static vector<string> splitTokens(const string& text) {
        vector<string> result;
        string current;
        auto flushToken = [&]() {
            if (!current.empty()) {
                result.push_back(current);
                current.clear();
            }
        };
        for (size_t charIdx = 0; charIdx < text.size(); ++charIdx) {
            char ch = text[charIdx];
            if (ch == '#') {
                flushToken();
                while (charIdx < text.size() && text[charIdx] != '\n') ++charIdx;
            } else if (isspace((unsigned char)ch)) {
                flushToken();
            } else if (ch == '(' || ch == ')' || ch == ';') {
                flushToken();
                result.push_back(string(1, ch));
            } else if (ch == '"') {
                flushToken();
                size_t quoteEnd = charIdx + 1;
                string quoted;
                while (quoteEnd < text.size() && text[quoteEnd] != '"') quoted += text[quoteEnd++];
                result.push_back(quoted);
                charIdx = quoteEnd;
            } else {
                current += ch;
            }
        }
        flushToken();
        return result;
    }

    void requireTokens(size_t count) {
        if (tokenPos + count > tokens.size()) throw runtime_error("unexpected end of file");
    }

    void warnOnce(const string& key, const string& msg) {
        if (warnedKeys.insert(key).second) fprintf(stderr, "warning: %s\n", msg.c_str());
    }

    // reads "( a b )" with plain numbers (no '*'), used for RECT/DIEAREA
    void readPoint(double& x, double& y) {
        requireTokens(4);
        if (tokens[tokenPos] != "(") throw runtime_error("expected '('");
        x = stod(tokens[tokenPos + 1]);
        y = stod(tokens[tokenPos + 2]);
        tokenPos += 3;
        while (tokenPos < tokens.size() && tokens[tokenPos] != ")") ++tokenPos;
        ++tokenPos;
    }

    void parseSections() {
        while (tokenPos < tokens.size()) {
            const string& token = tokens[tokenPos];
            if (token == "END" && tokenPos + 1 < tokens.size() && tokens[tokenPos + 1] == "DESIGN") {
                break;  // END DESIGN
            } else if (token == "DESIGN") {
                requireTokens(2);
                design.name = tokens[tokenPos + 1];
                tokenPos += 2;
            } else if (token == "UNITS") {
                // UNITS DISTANCE MICRONS n ;
                requireTokens(4);
                design.dbuPerMicron = stod(tokens[tokenPos + 3]);
                tokenPos += 4;
            } else if (token == "DIEAREA") {
                ++tokenPos;
                double x1, y1, x2, y2;
                readPoint(x1, y1);
                readPoint(x2, y2);
                design.dieArea = rectFromCorners(x1 / design.dbuPerMicron, y1 / design.dbuPerMicron, x2 / design.dbuPerMicron, y2 / design.dbuPerMicron);
            } else if (token == "VIAS") {
                parseVias();
            } else if (token == "SPECIALNETS") {
                parseNets(true);
            } else if (token == "NETS") {
                parseNets(false);
            } else {
                ++tokenPos;
            }
        }
    }

    void parseVias() {
        tokenPos += 3;  // VIAS n ;
        while (tokenPos < tokens.size() && tokens[tokenPos] != "END") {
            if (tokens[tokenPos] == "-") {
                requireTokens(2);
                string viaName = tokens[tokenPos + 1];
                tokenPos += 2;
                vector<ViaShape> shapes;
                while (tokenPos < tokens.size() && tokens[tokenPos] != ";") {
                    if (tokens[tokenPos] == "RECT") {
                        requireTokens(2);
                        string layer = tokens[tokenPos + 1];
                        tokenPos += 2;
                        double x1, y1, x2, y2;
                        readPoint(x1, y1);
                        readPoint(x2, y2);
                        shapes.push_back({layer, rectFromCorners(x1, y1, x2, y2)});
                    } else {
                        ++tokenPos;
                    }
                }
                ++tokenPos;  // ';'
                viaShapesByName[viaName] = shapes;
            } else {
                ++tokenPos;
            }
        }
        tokenPos += 2;  // END VIAS
    }

    void parseNets(bool isSpecialNets) {
        tokenPos += 3;  // SECTION n ;
        while (tokenPos < tokens.size() && tokens[tokenPos] != "END") {
            if (tokens[tokenPos] == "-") {
                requireTokens(2);
                int netId = design.netIdFor(tokens[tokenPos + 1]);
                tokenPos += 2;
                while (tokenPos < tokens.size() && tokens[tokenPos] != ";") {
                    const string& token = tokens[tokenPos];
                    if (token == "ROUTED" || token == "NEW" || token == "FIXED" || token == "COVER" || token == "SHIELD") {
                        ++tokenPos;
                        parsePath(netId, isSpecialNets);
                    } else {
                        ++tokenPos;
                    }
                }
                ++tokenPos;  // ';'
            } else {
                ++tokenPos;
            }
        }
        tokenPos += 2;  // END <SECTION>
    }

    void parsePath(int netId, bool isSpecialNets) {
        requireTokens(1);
        string layerName = tokens[tokenPos++];
        double widthDbu = -1;
        if (isSpecialNets) {
            requireTokens(1);
            widthDbu = stod(tokens[tokenPos++]);
        }
        int layerIdx = tech.layerIndex(layerName);
        bool hasPrevPoint = false;
        double prevX = 0, prevY = 0;
        while (tokenPos < tokens.size()) {
            const string& token = tokens[tokenPos];
            if (token == ";" || token == "NEW" || token == "+") break;
            if (token == "(") {
                requireTokens(4);
                double x = (tokens[tokenPos + 1] == "*") ? prevX : stod(tokens[tokenPos + 1]);
                double y = (tokens[tokenPos + 2] == "*") ? prevY : stod(tokens[tokenPos + 2]);
                tokenPos += 3;
                while (tokenPos < tokens.size() && tokens[tokenPos] != ")") ++tokenPos;  // skip optional extension value
                ++tokenPos;
                if (hasPrevPoint) {
                    if (layerIdx >= 0) addWire(netId, layerIdx, widthDbu, prevX, prevY, x, y);
                    else warnOnce("layer:" + layerName, "layer '" + layerName + "' not in tech config; its wires are skipped");
                }
                prevX = x;
                prevY = y;
                hasPrevPoint = true;
            } else {
                // via name after a point
                string viaName = token;
                ++tokenPos;
                placeVia(netId, viaName, prevX, prevY);
                // if the path continues, subsequent wires are on the via's other routing layer
                auto viaDef = viaShapesByName.find(viaName);
                if (viaDef != viaShapesByName.end()) {
                    for (auto& viaShape : viaDef->second) {
                        int otherLayerIdx = tech.layerIndex(viaShape.layer);
                        if (otherLayerIdx >= 0 && otherLayerIdx != layerIdx) {
                            layerIdx = otherLayerIdx;
                            layerName = viaShape.layer;
                            break;
                        }
                    }
                }
            }
        }
    }

    void addWire(int netId, int layerIdx, double widthDbu, double startX, double startY, double endX, double endY) {
        if (widthDbu < 0) widthDbu = tech.layers[layerIdx].defaultWidth * design.dbuPerMicron;
        double halfWidth = widthDbu / 2.0;
        Rect rect;
        if (fabs(startY - endY) < 0.5 && fabs(startX - endX) >= 0.5) {  // horizontal
            rect = Rect{min(startX, endX), startY - halfWidth, max(startX, endX), startY + halfWidth};
        } else if (fabs(startX - endX) < 0.5 && fabs(startY - endY) >= 0.5) {  // vertical
            rect = Rect{startX - halfWidth, min(startY, endY), startX + halfWidth, max(startY, endY)};
        } else if (fabs(startX - endX) < 0.5 && fabs(startY - endY) < 0.5) {
            return;  // zero-length wire, nothing to add
        } else {
            warnOnce("nonmanhattan", "non-Manhattan wire skipped");
            return;
        }
        bool isHorizontal = fabs(startY - endY) < 0.5;
        rect = Rect{rect.xMin / design.dbuPerMicron, rect.yMin / design.dbuPerMicron, rect.xMax / design.dbuPerMicron, rect.yMax / design.dbuPerMicron};
        int shapeId = addShape(netId, layerIdx, false, rect);
        Shape& shape = design.shapes[shapeId];
        shape.direction = isHorizontal ? 'H' : 'V';
        shape.width = widthDbu / design.dbuPerMicron;
        shape.lineStartX = min(startX, endX) / design.dbuPerMicron;  shape.lineEndX = max(startX, endX) / design.dbuPerMicron;
        shape.lineStartY = min(startY, endY) / design.dbuPerMicron;  shape.lineEndY = max(startY, endY) / design.dbuPerMicron;
    }

    void placeVia(int netId, const string& viaName, double x, double y) {
        auto viaDef = viaShapesByName.find(viaName);
        if (viaDef == viaShapesByName.end()) {
            warnOnce("via:" + viaName, "via '" + viaName + "' not defined in DEF VIAS; skipped");
            return;
        }
        Via via;
        via.id = (int)design.vias.size();
        via.name = viaName;
        via.net = netId;
        via.centerX = x / design.dbuPerMicron;
        via.centerY = y / design.dbuPerMicron;
        for (auto& viaShape : viaDef->second) {
            int layerIdx = tech.layerIndex(viaShape.layer);
            if (layerIdx < 0) {  // a cut layer (e.g. mcon): not a conductor for coupling, but it carries current
                if (tech.viaCutResistance.count(viaShape.layer)) {
                    via.cutLayer = viaShape.layer;
                    via.cutCount++;
                }
                continue;
            }
            Rect rect{(x + viaShape.rect.xMin) / design.dbuPerMicron, (y + viaShape.rect.yMin) / design.dbuPerMicron,
                   (x + viaShape.rect.xMax) / design.dbuPerMicron, (y + viaShape.rect.yMax) / design.dbuPerMicron};
            int shapeId = addShape(netId, layerIdx, true, rect);
            Shape& pad = design.shapes[shapeId];
            pad.viaIndex = via.id;
            pad.lineStartX = pad.lineEndX = via.centerX;
            pad.lineStartY = pad.lineEndY = via.centerY;
            via.padShapeIds.push_back(shapeId);
        }
        design.vias.push_back(via);
    }

    int addShape(int netId, int layerIdx, bool isVia, const Rect& rect) {
        Shape shape;
        shape.id = (int)design.shapes.size();
        shape.net = netId;
        shape.layer = layerIdx;
        shape.isVia = isVia;
        shape.box = rect;
        design.shapes.push_back(shape);
        return shape.id;
    }
};
