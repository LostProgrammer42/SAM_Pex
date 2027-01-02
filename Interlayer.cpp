// Interlayer.cpp -- coupling between wires on ADJACENT layers from the FastCap2 inter-layer table
// (Cap_Table_Generator/interlayer_gen.py --write).  Included by Pex_Test.cpp after Pair_Types.cpp.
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
//   metal, followed through the net's shapes on that layer, runs on past the crossing area).  See crossingArmFactor.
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
static double linearInterp(double x, double x0, double x1, double y0, double y1) {
    if (fabs(x1 - x0) < 1e-12) return y0;
    double fraction = (x - x0) / (x1 - x0);
    return y0 + fraction * (y1 - y0);
}
// piecewise-linear interpolation, clamped at both ends; pts sorted by x
static double piecewiseInterp(const vector<pair<double, double>>& points, double x) {
    if (points.empty()) return 1.0;
    if (x <= points.front().first) return points.front().second;
    if (x >= points.back().first) return points.back().second;
    for (size_t idx = 1; idx < points.size(); ++idx)
        if (x <= points[idx].first) return linearInterp(x, points[idx - 1].first, points[idx].first, points[idx - 1].second, points[idx].second);
    return points.back().second;
}
// map a gap in um (IL_OPEN = open) to the interpolation coordinate: finite gaps as they are, open at IL_OPEN_GAP
static double gapCoordinate(double gap) { return gap >= IL_OPEN / 2 ? IL_OPEN_GAP : min(gap, IL_OPEN_GAP); }

// CORNER grid: bilinear in the two gap coordinates, clamped at the grid's ends
static double cornerExtraAt(const vector<double>& gapsA, const vector<double>& gapsB, const vector<vector<double>>& grid, double gapA, double gapB) {
    double xA = gapCoordinate(gapA), xB = gapCoordinate(gapB);
    auto locate = [](const vector<double>& axis, double v, size_t& idx, double& frac) {
        if (axis.size() == 1 || v <= axis.front()) { idx = 0; frac = 0; return; }
        if (v >= axis.back()) { idx = axis.size() - 2; frac = 1; return; }
        idx = 0; while (idx + 2 < axis.size() && v > axis[idx + 1]) ++idx;
        frac = (v - axis[idx]) / (axis[idx + 1] - axis[idx]);
    };
    size_t ia, ib; double fa, fb;
    locate(gapsA, xA, ia, fa); locate(gapsB, xB, ib, fb);
    size_t ja = min(ia + 1, gapsA.size() - 1), jb = min(ib + 1, gapsB.size() - 1);
    return (1 - fa) * ((1 - fb) * grid[ia][ib] + fb * grid[ia][jb]) + fa * ((1 - fb) * grid[ja][ib] + fb * grid[ja][jb]);
}
static double combineSideFactors(double factor1, double factor2, double interaction) {
    double excess1 = factor1 - 1, excess2 = factor2 - 1;
    return 1 + excess1 + excess2 + interaction * excess1 * excess2;
}

// ---------------------------------------------------------------- tables
struct SidePhiTable {                                   // phi for one side of one layer (A = lower, B = upper)
    vector<double> gaps;                             // finite gaps, sorted (um)
    vector<vector<pair<double, double>>> phiByDepth;        // per gap: (depth, phi), sorted by depth
    double phiOpen = 1.0;
    map<double, vector<pair<double, double>>> widePhiByWidth;  // width -> (gapX, phi) incl. open at IL_OPEN_GAP, depth 3
    double minWidth = 0;                                 // the layer's minimum width (the PHI tables' width)
};

struct ArmCurve { vector<double> arms, oneArmShort, bothArmsShort; };   // arm grid (um, without ref), alpha one arm short / both

struct ArmFactorTable {                   // arm factors of one layer pair (env 0 = OPEN, 1 = FULL, 2 = CUT)
    bool loaded = false;
    double tableHalfLength = 4.0;           // the table's wires run to +-half um from the crossing centre
    double combineK0[3] = {1, 1, 1}, combineK1[3] = {0, 0, 0};
    ArmCurve curves[2][3];          // [wire A / B][env]
};

struct CrossingTable {
    ArmFactorTable armTable;
    // CORNER / CORNERK lines (Dec 28): extra coupling where an open-ish side of A meets an open-ish side of B, per corner
    // in units of C0 at minimum widths (it does not grow with the widths), scaled by the far sides:
    // (1 + etaA (phiA(far A side) - 1)) (1 + etaB (phiB(far B side) - 1))
    bool hasCorners = false;
    vector<double> cornerGapsA, cornerGapsB;     // gap coordinates (gapCoordinate), incl. minimum spacing (extra 0)
    vector<vector<double>> cornerExtra;          // [iA][iB]
    double cornerEtaA = 0, cornerEtaB = 0;
    double sideInteraction = 0;
    vector<double> widthsA, widthsB;
    vector<vector<double>> c0ByWidths;   // [iA][iB]
    SidePhiTable sidePhi[2];
};

struct PsiGrid {                  // psi over (gap on A's layer, gap on B's layer), as gapX
    vector<double> gapsA, gapsB;
    vector<vector<double>> values;
    double valueAt(double gapA, double gapB) const;
};

struct ParallelTable {
    vector<pair<double, double>> interactionByGap;                          // (e, k)
    map<pair<double, double>, vector<pair<double, double>>> c0ByWidths;   // (wA, wB) -> (e, C0 fF/um)
    map<double, PsiGrid> psiToward, psiAway;                        // e -> grid
    double maxEdgeGap = 1.0;
};

struct InterlayerTables {
    map<pair<int, int>, CrossingTable> crossing;   // (lower layer index, upper)
    map<pair<int, int>, ParallelTable> parallel;
    bool loaded = false;
    bool armOn = false;                   // INTERLAYER_ARM ON and the arm file loaded
    // INTERLAYER_THIRD (Dec 31): metal on the layer below the lower wire / above the upper wire of a crossing
    struct ThirdSide {
        bool loaded = false;
        double planeShare = 0;                              // KX: share of the open crossing's fringe part (C - C0) a plane takes
        vector<pair<double, double>> bySideGap[2], byArm[2], effectByDensity;   // [wire A / B]: rows (gap in min spacings, share), (arm um, share)
    };
    map<pair<int, int>, array<ThirdSide, 2>> third;   // (lower, upper) -> [0] below, [1] above
    double thirdRadius = 2.0;                          // um around the crossing where the third-layer metal is measured
    bool thirdOn = false;
    // INTERLAYER_LONGARM (Dec 31): crossings of wires longer than the crossing table's 8 um wires
    struct LongArmEnv { double gapMult = 0; int depth = 0; vector<array<double, 4>> rows; };   // rows: L, fA, fB, fBoth
    struct LongArmTable { double refLength = 8; vector<LongArmEnv> envs; };
    map<pair<int, int>, LongArmTable> longArm;
    bool longArmOn = false, longArmExtend = false;
    double longArmMaxLength = 0;   // the longest wire in the table (for the warning)
};

double PsiGrid::valueAt(double gapA, double gapB) const {
    auto bracketCell = [](const vector<double>& grid, double value, size_t& lowIdx, double& fraction) {
        if (grid.size() == 1 || value <= grid.front()) { lowIdx = 0; fraction = 0; return; }
        if (value >= grid.back()) { lowIdx = grid.size() - 2; fraction = 1; return; }
        lowIdx = 0;
        while (lowIdx + 2 < grid.size() && value > grid[lowIdx + 1]) ++lowIdx;
        fraction = (value - grid[lowIdx]) / (grid[lowIdx + 1] - grid[lowIdx]);
    };
    size_t idxA, idxB; double fracA, fracB;
    bracketCell(gapsA, gapA, idxA, fracA); bracketCell(gapsB, gapB, idxB, fracB);
    size_t nextA = min(idxA + 1, gapsA.size() - 1), nextB = min(idxB + 1, gapsB.size() - 1);
    double v00 = values[idxA][idxB], v01 = values[idxA][nextB], v10 = values[nextA][idxB], v11 = values[nextA][nextB];
    return (1 - fracA) * ((1 - fracB) * v00 + fracB * v01) + fracA * ((1 - fracB) * v10 + fracB * v11);
}

// ---------------------------------------------------------------- parsing
static bool parseGapValue(const string& text, double& gap) {
    if (text == "OPEN") { gap = IL_OPEN; return true; }
    char* parseEnd = nullptr; gap = strtod(text.c_str(), &parseEnd); return parseEnd && *parseEnd == 0 && gap > 0;
}

inline bool loadInterlayer(const string& path, const vector<Layer>& layers, InterlayerTables& tables) {
    ifstream file(path);
    if (!file) { fprintf(stderr, "error: cannot open INTERLAYER_FILE '%s'\n", path.c_str()); return false; }
    auto layerIdxOf = [&](const string& name) { for (size_t idx = 0; idx < layers.size(); ++idx) if (layers[idx].name == name) return (int)idx; return -1; };
    string line; int lineNumber = 0;
    CrossingTable* crossTable = nullptr; ParallelTable* parTable = nullptr; int lowerLayer = -1;
    // temporary per-table collections
    map<double, vector<pair<double, double>>> phiRows[2];
    map<double, map<double, double>> unusedPsiToward, unusedPsiAway;   // keyed by e, then encoded (ga,gb)
    map<double, vector<array<double, 3>>> psiTowardRows, psiAwayRows;
    vector<array<double, 3>> crossC0Rows;
    vector<array<double, 3>> cornerRows;     // CORNER <gapA> <gapB> <extra> of the XTABLE being read
    auto fail = [&](const string& message) { fprintf(stderr, "error: %s:%d: %s\n", path.c_str(), lineNumber, message.c_str()); return false; };
    auto buildPsiGrid = [](const vector<array<double, 3>>& rows, PsiGrid& grid) {
        set<double> firstAxis, secondAxis;
        for (auto& row : rows) { firstAxis.insert(row[0]); secondAxis.insert(row[1]); }
        grid.gapsA.assign(firstAxis.begin(), firstAxis.end()); grid.gapsB.assign(secondAxis.begin(), secondAxis.end());
        grid.values.assign(grid.gapsA.size(), vector<double>(grid.gapsB.size(), NAN));
        for (auto& row : rows) {
            size_t idx = lower_bound(grid.gapsA.begin(), grid.gapsA.end(), row[0]) - grid.gapsA.begin();
            size_t idx2 = lower_bound(grid.gapsB.begin(), grid.gapsB.end(), row[1]) - grid.gapsB.begin();
            grid.values[idx][idx2] = row[2];
        }
        for (auto& gridRow : grid.values) for (double value : gridRow) if (std::isnan(value)) return false;
        return true;
    };
    while (getline(file, line)) {
        ++lineNumber;
        size_t commentStart = line.find('#');
        if (commentStart != string::npos) line.erase(commentStart);
        istringstream lineStream(line);
        string keyword;
        if (!(lineStream >> keyword)) continue;
        if (keyword == "XTABLE" || keyword == "PTABLE") {
            string lowerName, upperName;
            if (!(lineStream >> lowerName >> upperName)) return fail("expected: " + keyword + " <lower> <upper>");
            int lowerIdx = layerIdxOf(lowerName), upperIdx = layerIdxOf(upperName);
            if (lowerIdx < 0 || upperIdx < 0) return fail("unknown layer in " + keyword + " " + lowerName + " " + upperName);
            if (upperIdx != lowerIdx + 1) return fail(keyword + " " + lowerName + " " + upperName + ": layers are not adjacent in the tech file");
            lowerLayer = lowerIdx;
            if (keyword == "XTABLE") { crossTable = &tables.crossing[{lowerIdx, upperIdx}]; parTable = nullptr; phiRows[0].clear(); phiRows[1].clear(); crossC0Rows.clear(); cornerRows.clear(); }
            else { parTable = &tables.parallel[{lowerIdx, upperIdx}]; crossTable = nullptr; psiTowardRows.clear(); psiAwayRows.clear(); }
        } else if (keyword == "END") {
            if (crossTable) {
                set<double> firstAxis, secondAxis;
                for (auto& row : crossC0Rows) { firstAxis.insert(row[0]); secondAxis.insert(row[1]); }
                crossTable->widthsA.assign(firstAxis.begin(), firstAxis.end()); crossTable->widthsB.assign(secondAxis.begin(), secondAxis.end());
                crossTable->c0ByWidths.assign(crossTable->widthsA.size(), vector<double>(crossTable->widthsB.size(), NAN));
                for (auto& row : crossC0Rows) {
                    size_t idx = lower_bound(crossTable->widthsA.begin(), crossTable->widthsA.end(), row[0]) - crossTable->widthsA.begin();
                    size_t idx2 = lower_bound(crossTable->widthsB.begin(), crossTable->widthsB.end(), row[1]) - crossTable->widthsB.begin();
                    crossTable->c0ByWidths[idx][idx2] = row[2];
                }
                for (auto& gridRow : crossTable->c0ByWidths) for (double value : gridRow) if (std::isnan(value)) return fail("XTABLE: C0 grid is not complete");
                for (int side = 0; side < 2; ++side) {
                    SidePhiTable& sidePhi = crossTable->sidePhi[side];
                    sidePhi.minWidth = layers[lowerLayer + side].defaultWidth;
                    for (auto& entry : phiRows[side]) {
                        auto rowsByDepth = entry.second; sort(rowsByDepth.begin(), rowsByDepth.end());
                        if (entry.first >= IL_OPEN / 2) { sidePhi.phiOpen = rowsByDepth.front().second; continue; }
                        sidePhi.gaps.push_back(entry.first); sidePhi.phiByDepth.push_back(rowsByDepth);
                    }
                    if (sidePhi.gaps.empty()) return fail("XTABLE: no PHI rows for side " + string(side ? "B" : "A"));
                    for (auto& entry : sidePhi.widePhiByWidth) sort(entry.second.begin(), entry.second.end());
                }
                if (!cornerRows.empty()) {   // the grid, with the minimum-spacing row and column (no extra) added
                    double minA = gapCoordinate(crossTable->sidePhi[0].gaps.front()), minB = gapCoordinate(crossTable->sidePhi[1].gaps.front());
                    set<double> axisA{minA}, axisB{minB};
                    for (auto& row : cornerRows) { axisA.insert(row[0]); axisB.insert(row[1]); }
                    crossTable->cornerGapsA.assign(axisA.begin(), axisA.end()); crossTable->cornerGapsB.assign(axisB.begin(), axisB.end());
                    crossTable->cornerExtra.assign(axisA.size(), vector<double>(axisB.size(), NAN));
                    auto at = [](const vector<double>& axis, double v) { return size_t(lower_bound(axis.begin(), axis.end(), v - 1e-9) - axis.begin()); };
                    for (size_t ib = 0; ib < axisB.size(); ++ib) crossTable->cornerExtra[at(crossTable->cornerGapsA, minA)][ib] = 0;
                    for (size_t ia = 0; ia < axisA.size(); ++ia) crossTable->cornerExtra[ia][at(crossTable->cornerGapsB, minB)] = 0;
                    for (auto& row : cornerRows) crossTable->cornerExtra[at(crossTable->cornerGapsA, row[0])][at(crossTable->cornerGapsB, row[1])] = row[2];
                    for (auto& gridRow : crossTable->cornerExtra) for (double value : gridRow) if (std::isnan(value)) return fail("XTABLE: CORNER grid is not complete");
                    crossTable->hasCorners = true;
                }
            }
            if (parTable) {
                sort(parTable->interactionByGap.begin(), parTable->interactionByGap.end());
                for (auto& entry : parTable->c0ByWidths) sort(entry.second.begin(), entry.second.end());
                for (auto& entry : psiTowardRows) if (!buildPsiGrid(entry.second, parTable->psiToward[entry.first])) return fail("PTABLE: incomplete TOWARD grid");
                for (auto& entry : psiAwayRows) if (!buildPsiGrid(entry.second, parTable->psiAway[entry.first])) return fail("PTABLE: incomplete AWAY grid");
                if (parTable->psiToward.empty() || parTable->c0ByWidths.empty() || parTable->interactionByGap.empty()) return fail("PTABLE without K, C0 or PSI lines");
                parTable->maxEdgeGap = parTable->psiToward.rbegin()->first;
            }
            crossTable = nullptr; parTable = nullptr;
        } else if (crossTable) {
            if (keyword == "K") { if (!(lineStream >> crossTable->sideInteraction)) return fail("expected: K <k>"); }
            else if (keyword == "CORNER") {
                string gapAText, gapBText; double extra, gapA, gapB;
                if (!(lineStream >> gapAText >> gapBText >> extra) || !parseGapValue(gapAText, gapA) || !parseGapValue(gapBText, gapB))
                    return fail("expected: CORNER <gap on A's layer|OPEN> <gap on B's layer|OPEN> <extra>");
                cornerRows.push_back({gapCoordinate(gapA), gapCoordinate(gapB), extra});
            } else if (keyword == "CORNERK") {
                if (!(lineStream >> crossTable->cornerEtaA >> crossTable->cornerEtaB)) return fail("expected: CORNERK <etaA> <etaB>");
            }
            else if (keyword == "C0") {
                double widthA, widthB, c0Value; if (!(lineStream >> widthA >> widthB >> c0Value) || !(c0Value > 0)) return fail("expected: C0 <wA> <wB> <fF>");
                crossC0Rows.push_back({widthA, widthB, c0Value});
            } else if (keyword == "PHI") {
                string sideText, gapText; double depth, phiValue;
                if (!(lineStream >> sideText >> gapText >> depth >> phiValue) || (sideText != "A" && sideText != "B")) return fail("expected: PHI A|B <gap|OPEN> <depth> <phi>");
                double gap; if (!parseGapValue(gapText, gap)) return fail("bad gap '" + gapText + "'");
                phiRows[sideText == "B"][gap].push_back({depth, phiValue});
            } else if (keyword == "PHIW") {
                string sideText, gapText; double width, phiValue;
                if (!(lineStream >> sideText >> width >> gapText >> phiValue) || (sideText != "A" && sideText != "B")) return fail("expected: PHIW A|B <width> <gap|OPEN> <phi>");
                double gap; if (!parseGapValue(gapText, gap)) return fail("bad gap '" + gapText + "'");
                crossTable->sidePhi[sideText == "B"].widePhiByWidth[width].push_back({gapCoordinate(gap), phiValue});
            } else return fail("unknown keyword '" + keyword + "' in XTABLE");
        } else if (parTable) {
            if (keyword == "K") { double edgeGap, interaction; if (!(lineStream >> edgeGap >> interaction)) return fail("expected: K <e> <k>"); parTable->interactionByGap.push_back({edgeGap, interaction}); }
            else if (keyword == "C0") {
                double widthA, widthB, edgeGap, c0Value; if (!(lineStream >> widthA >> widthB >> edgeGap >> c0Value) || !(c0Value > 0)) return fail("expected: C0 <wA> <wB> <e> <fF/um>");
                parTable->c0ByWidths[{widthA, widthB}].push_back({edgeGap, c0Value});
            } else if (keyword == "PSI") {
                double edgeGap, gapA, gapB, psiValue; string direction, gapAText, gapBText;
                if (!(lineStream >> edgeGap >> direction >> gapAText >> gapBText >> psiValue)) return fail("expected: PSI <e> TOWARD|AWAY <gapA> <gapB> <psi>");
                if (!parseGapValue(gapAText, gapA) || !parseGapValue(gapBText, gapB)) return fail("bad gap in PSI line");
                if (direction == "TOWARD") psiTowardRows[edgeGap].push_back({gapCoordinate(gapA), gapCoordinate(gapB), psiValue});
                else if (direction == "AWAY") psiAwayRows[edgeGap].push_back({gapCoordinate(gapA), gapCoordinate(gapB), psiValue});
                else return fail("PSI direction must be TOWARD or AWAY");
            } else return fail("unknown keyword '" + keyword + "' in PTABLE");
        } else return fail("'" + keyword + "' outside an XTABLE / PTABLE block");
    }
    tables.loaded = true;
    return true;
}

// ---------------------------------------------------------------- arm file
inline bool loadInterlayerArm(const string& path, const vector<Layer>& layers, InterlayerTables& tables) {
    ifstream file(path);
    if (!file) { fprintf(stderr, "error: cannot open INTERLAYER_ARM_FILE '%s'\n", path.c_str()); return false; }
    auto layerIdxOf = [&](const string& name) { for (size_t idx = 0; idx < layers.size(); ++idx) if (layers[idx].name == name) return (int)idx; return -1; };
    auto envIndexOf = [](const string& envText) { return envText == "OPEN" ? 0 : envText == "FULL" ? 1 : envText == "CUT" ? 2 : -1; };
    string line; int lineNumber = 0;
    ArmFactorTable* armTable = nullptr;
    map<double, array<double, 2>> armRows[2][3];   // arm -> (one, sym)
    auto fail = [&](const string& message) { fprintf(stderr, "error: %s:%d: %s\n", path.c_str(), lineNumber, message.c_str()); return false; };
    int blockCount = 0;
    while (getline(file, line)) {
        ++lineNumber;
        size_t commentStart = line.find('#');
        if (commentStart != string::npos) line.erase(commentStart);
        istringstream lineStream(line);
        string keyword;
        if (!(lineStream >> keyword)) continue;
        if (keyword == "ARMTABLE") {
            string lowerName, upperName;
            if (!(lineStream >> lowerName >> upperName)) return fail("expected: ARMTABLE <lower> <upper>");
            int lowerIdx = layerIdxOf(lowerName), upperIdx = layerIdxOf(upperName);
            if (lowerIdx < 0 || upperIdx < 0 || upperIdx != lowerIdx + 1) return fail("ARMTABLE " + lowerName + " " + upperName + ": unknown or not adjacent layers");
            auto crossIt = tables.crossing.find({lowerIdx, upperIdx});
            if (crossIt == tables.crossing.end()) return fail("ARMTABLE " + lowerName + " " + upperName + ": no crossing table (XTABLE) for this pair");
            armTable = &crossIt->second.armTable;
            for (auto& wireRows : armRows) for (auto& envRows : wireRows) envRows.clear();
        } else if (keyword == "END") {
            if (!armTable) return fail("END without ARMTABLE");
            for (int wire = 0; wire < 2; ++wire)
                for (int env = 0; env < 3; ++env) {
                    ArmCurve& curve = armTable->curves[wire][env];
                    curve = ArmCurve();
                    for (auto& entry : armRows[wire][env]) {
                        if (std::isnan(entry.second[0]) || std::isnan(entry.second[1])) return fail("ONE and SYM must both be given for every arm");
                        curve.arms.push_back(entry.first); curve.oneArmShort.push_back(entry.second[0]); curve.bothArmsShort.push_back(entry.second[1]);
                    }
                    if (curve.arms.size() < 2) return fail("ARMTABLE needs ONE / SYM rows for A and B, OPEN, FULL and CUT");
                }
            armTable->loaded = true; armTable = nullptr; ++blockCount;
        } else if (!armTable) {
            return fail("'" + keyword + "' outside an ARMTABLE block");
        } else if (keyword == "HALF") {
            if (!(lineStream >> armTable->tableHalfLength) || armTable->tableHalfLength <= 0) return fail("expected: HALF <um>");
        } else if (keyword == "K") {
            string envName; double combineK0, combineK1;
            if (!(lineStream >> envName >> combineK0 >> combineK1) || envIndexOf(envName) < 0) return fail("expected: K OPEN|FULL|CUT <k0> <k1>");
            armTable->combineK0[envIndexOf(envName)] = combineK0; armTable->combineK1[envIndexOf(envName)] = combineK1;
        } else if (keyword == "ONE" || keyword == "SYM") {
            string wireName, envName; double armValue, alpha;
            if (!(lineStream >> wireName >> envName >> armValue >> alpha) || (wireName != "A" && wireName != "B") || envIndexOf(envName) < 0 || armValue < 0 || alpha <= 0)
                return fail("expected: " + keyword + " A|B OPEN|FULL|CUT <arm> <alpha>");
            auto& rowSlot = armRows[wireName == "B"][envIndexOf(envName)][armValue];
            if (rowSlot[0] == 0 && rowSlot[1] == 0) rowSlot = {NAN, NAN};
            rowSlot[keyword == "SYM"] = alpha;
        } else return fail("unknown keyword '" + keyword + "' in ARMTABLE");
    }
    if (armTable) return fail("ARMTABLE without END");
    if (!blockCount) return fail("no ARMTABLE blocks");
    return true;
}

// ---------------------------------------------------------------- lookups
// phi of one side: gap g (um, IL_OPEN = open), depth, wire width w
static double phiOfSide(const SidePhiTable& table, double gap, int depth, double width) {
    auto phiAtDepthRow = [&](size_t gapRow, double atDepth) {   // phi at a gap row and depth; depths outside the row: s-row ratio
        const auto& depthRow = table.phiByDepth[gapRow];
        if (atDepth >= depthRow.front().first && atDepth <= depthRow.back().first) return piecewiseInterp(depthRow, atDepth);
        double edgeDepth = atDepth < depthRow.front().first ? depthRow.front().first : depthRow.back().first;
        double edgeValue = piecewiseInterp(depthRow, edgeDepth);
        const auto& firstRow = table.phiByDepth[0];
        double ratio = piecewiseInterp(firstRow, atDepth) / piecewiseInterp(firstRow, edgeDepth);
        return edgeValue * ratio;
    };
    double phiAtDepth, phiAtDepth3;
    double gapX = gapCoordinate(gap);
    double widestGap = table.gaps.back();
    if (gapX >= IL_OPEN_GAP) { phiAtDepth = phiAtDepth3 = table.phiOpen; }
    else if (gapX > widestGap) {                       // between the widest finite gap and OPEN: interpolate, depth 3 only
        double value = linearInterp(gapX, widestGap, IL_OPEN_GAP, phiAtDepthRow(table.gaps.size() - 1, 3), table.phiOpen);
        phiAtDepth = phiAtDepth3 = value;
    } else {
        size_t idx = 0;
        while (idx + 1 < table.gaps.size() && gapX > table.gaps[idx + 1]) ++idx;
        size_t nextIdx = min(idx + 1, table.gaps.size() - 1);
        double fraction = (nextIdx == idx || gapX <= table.gaps[idx]) ? 0 : (gapX - table.gaps[idx]) / (table.gaps[nextIdx] - table.gaps[idx]);
        phiAtDepth = (1 - fraction) * phiAtDepthRow(idx, depth) + fraction * phiAtDepthRow(nextIdx, depth);
        phiAtDepth3 = (1 - fraction) * phiAtDepthRow(idx, 3) + fraction * phiAtDepthRow(nextIdx, 3);
    }
    if (table.widePhiByWidth.empty() || width <= table.minWidth * 1.0001) return phiAtDepth;
    // wide wire: PHIW(w, g) at depth 3, interpolated in log(width) from the minimum width (where PHIW = phi(g, 3))
    vector<pair<double, double>> byLogWidth{{log(table.minWidth), phiAtDepth3}};
    for (auto& entry : table.widePhiByWidth) {
        vector<pair<double, double>> points = entry.second;
        points.insert(points.begin(), {table.gaps.front(), 1.0});   // at the reference gap the factor is 1 by definition
        sort(points.begin(), points.end());
        byLogWidth.push_back({log(entry.first), piecewiseInterp(points, gapX)});
    }
    sort(byLogWidth.begin(), byLogWidth.end());
    double widePhi3 = piecewiseInterp(byLogWidth, log(width));
    return phiAtDepth3 > 0 ? widePhi3 * phiAtDepth / phiAtDepth3 : phiAtDepth;
}

static double crossingC0(const CrossingTable& table, double widthA, double widthB) {
    auto bracketLog = [](const vector<double>& grid, double width, size_t& idxOut, double& fractionOut) {
        double logWidth = log(max(width, 1e-6));
        if (grid.size() == 1 || logWidth <= log(grid.front())) { idxOut = 0; fractionOut = 0; return; }
        if (logWidth >= log(grid.back())) { idxOut = grid.size() - 2; fractionOut = 1; return; }
        idxOut = 0; while (idxOut + 2 < grid.size() && logWidth > log(grid[idxOut + 1])) ++idxOut;
        fractionOut = (logWidth - log(grid[idxOut])) / (log(grid[idxOut + 1]) - log(grid[idxOut]));
    };
    size_t idxA, idxB; double fracA, fracB;
    bracketLog(table.widthsA, widthA, idxA, fracA); bracketLog(table.widthsB, widthB, idxB, fracB);
    size_t nextA = min(idxA + 1, table.widthsA.size() - 1), nextB = min(idxB + 1, table.widthsB.size() - 1);
    double l00 = log(table.c0ByWidths[idxA][idxB]), l01 = log(table.c0ByWidths[idxA][nextB]), l10 = log(table.c0ByWidths[nextA][idxB]), l11 = log(table.c0ByWidths[nextA][nextB]);
    return exp((1 - fracA) * ((1 - fracB) * l00 + fracB * l01) + fracA * ((1 - fracB) * l10 + fracB * l11));
}

// Position coordinate for a parallel run: overlapping (e < 0) -> -(overlap fraction) in [-1, 0); side by side -> e.
static bool parallelWidthAtEdge = false;   // set from Tech::parallelWidthAtEdge (PARALLEL_WIDTH_AT_EDGE)

static double parallelPosition(double edgeGap, double widthA, double widthB) {
    if (edgeGap >= 0) return edgeGap;
    double fullOverlap = (widthA + widthB) / 2;
    return max(-1.0, edgeGap / fullOverlap);
}

// C0 per um at position coordinate x for the table width pair (wa, wb)
static double parallelC0AtTableWidths(const vector<pair<double, double>>& points, double widthA, double widthB, double position) {
    vector<pair<double, double>> byPosition;
    for (auto& point : points) byPosition.push_back({parallelPosition(point.first, widthA, widthB), log(point.second)});
    sort(byPosition.begin(), byPosition.end());
    return exp(piecewiseInterp(byPosition, position));
}

static double parallelC0(const ParallelTable& table, double widthA, double widthB, double position) {
    set<double> widthsASet, widthsBSet;
    for (auto& entry : table.c0ByWidths) { widthsASet.insert(entry.first.first); widthsBSet.insert(entry.first.second); }
    vector<double> widthsA(widthsASet.begin(), widthsASet.end()), widthsB(widthsBSet.begin(), widthsBSet.end());
    auto bracketLog = [](const vector<double>& grid, double width, size_t& idxOut, double& fractionOut) {
        double logWidth = log(max(width, 1e-6));
        if (grid.size() == 1 || logWidth <= log(grid.front())) { idxOut = 0; fractionOut = 0; return; }
        if (logWidth >= log(grid.back())) { idxOut = grid.size() - 2; fractionOut = 1; return; }
        idxOut = 0; while (idxOut + 2 < grid.size() && logWidth > log(grid[idxOut + 1])) ++idxOut;
        fractionOut = (logWidth - log(grid[idxOut])) / (log(grid[idxOut + 1]) - log(grid[idxOut]));
    };
    size_t idxA, idxB; double fracA, fracB;
    bracketLog(widthsA, widthA, idxA, fracA); bracketLog(widthsB, widthB, idxB, fracB);
    size_t nextA = min(idxA + 1, widthsA.size() - 1), nextB = min(idxB + 1, widthsB.size() - 1);
    auto logC0At = [&](size_t ia, size_t ib) { return log(parallelC0AtTableWidths(table.c0ByWidths.at({widthsA[ia], widthsB[ib]}), widthsA[ia], widthsB[ib], position)); };
    return exp((1 - fracA) * ((1 - fracB) * logC0At(idxA, idxB) + fracB * logC0At(idxA, nextB)) + fracA * ((1 - fracB) * logC0At(nextA, idxB) + fracB * logC0At(nextA, nextB)));
}

// side states of a parallel piece: gaps (um, IL_OPEN = open) on A's + / - side and B's + / - side,
// with "+" = the side facing towards B's centre (s = +1) for A, and the same direction for B.
struct ParallelSides { double gapAPlus, gapAMinus, gapBPlus, gapBMinus; };

// C per um of a parallel run.  e = lateral edge gap (negative = overlap).
static double parallelCouplingPerUm(const ParallelTable& table, double edgeGap, double widthA, double widthB, const ParallelSides& sides) {
    if (edgeGap > table.maxEdgeGap + 1e-9) return 0;
    double position = parallelPosition(edgeGap, widthA, widthB);
    // table positions (min widths) for psi / K
    vector<double> tableGaps; for (auto& entry : table.psiToward) tableGaps.push_back(entry.first);
    auto minWidths = table.c0ByWidths.begin()->first;    // smallest widths = the psi grids' widths
    double minWidthA = minWidths.first, minWidthB = minWidths.second;
    vector<pair<double, double>> logValues;        // (position coordinate, log(C0_min * combine))
    for (double tableGap : tableGaps) {
        double tablePosition = parallelPosition(tableGap, minWidthA, minWidthB);
        const PsiGrid& towardGrid = table.psiToward.at(tableGap);
        const PsiGrid& awayGrid = table.psiAway.count(tableGap) ? table.psiAway.at(tableGap) : towardGrid;
        double interaction = piecewiseInterp(table.interactionByGap, tableGap);
        double psiTowardValue, psiAwayValue;
        if (tableGap < 0) {   // full overlap grid: sides facing the same way go together
            psiTowardValue = towardGrid.valueAt(gapCoordinate(sides.gapAPlus), gapCoordinate(sides.gapBPlus));
            psiAwayValue = awayGrid.valueAt(gapCoordinate(sides.gapAMinus), gapCoordinate(sides.gapBMinus));
        } else {        // side by side: toward = A's side facing B with B's side facing A
            psiTowardValue = towardGrid.valueAt(gapCoordinate(sides.gapAPlus), gapCoordinate(sides.gapBMinus));
            psiAwayValue = awayGrid.valueAt(gapCoordinate(sides.gapAMinus), gapCoordinate(sides.gapBPlus));
        }
        double combined = max(1e-6, combineSideFactors(psiTowardValue, psiAwayValue, interaction));
        logValues.push_back({tablePosition, log(parallelC0(table, minWidthA, minWidthB, tablePosition) * combined)});
    }
    sort(logValues.begin(), logValues.end());
    double value = exp(piecewiseInterp(logValues, position));
    // width scaling: side by side (e > 0) the ratio is taken at e = 0 when PARALLEL_WIDTH_AT_EDGE is on (the table's
    // C0 at larger e is measured between crowded neighbours and is close to zero, so its width ratio is noise)
    double widthPosition = (parallelWidthAtEdge && position > 0) ? 0.0 : position;
    return value * parallelC0(table, widthA, widthB, widthPosition) / parallelC0(table, minWidthA, minWidthB, widthPosition);
}

// ---------------------------------------------------------------- neighbour search

struct SideState { double start, end, gap; int depth; };   // gap IL_OPEN = open

// Nearest gap and depth on one side of wire w (sign +1: towards larger across-coordinate), along [lo, hi].
// Returns pieces covering [lo, hi] in order, merged where the state does not change.
static vector<SideState> sideStatesAlong(const vector<Shape>& shapes, const ShapeFinder& findNearby, const Shape& wire,
                                        double minSpacing, double start, double end, int side) {
    bool isHorizontal = (wire.direction == 'H');
    double wireEdge = isHorizontal ? (side > 0 ? wire.box.yMax : wire.box.yMin) : (side > 0 ? wire.box.xMax : wire.box.xMin);
    double searchReach = IL_OPEN_GAP + 4.0;
    double bandLow = side > 0 ? wireEdge : wireEdge - searchReach, bandHigh = side > 0 ? wireEdge + searchReach : wireEdge;
    Rect searchBox = isHorizontal ? Rect{start, bandLow, end, bandHigh} : Rect{bandLow, start, bandHigh, end};
    struct Neighbour { double alongStart, alongEnd, nearGap, farGap; };
    vector<Neighbour> neighbours;
    findNearby(wire.layer, searchBox, [&](int shapeId) {
        if (shapeId == wire.id) return;
        const Rect& box = shapes[shapeId].box;
        double acrossLow = isHorizontal ? box.yMin : box.xMin, acrossHigh = isHorizontal ? box.yMax : box.xMax;           // across
        double alongLow = isHorizontal ? box.xMin : box.yMin, alongHigh = isHorizontal ? box.xMax : box.yMax;           // along
        double nearGap = side > 0 ? acrossLow - wireEdge : wireEdge - acrossHigh;
        double farGap = side > 0 ? acrossHigh - wireEdge : wireEdge - acrossLow;
        if (nearGap <= GEOM_EPS) return;                                // touching / overlapping w: not a neighbour
        double alongStart = max(alongLow, start), alongEnd = min(alongHigh, end);
        if (alongEnd - alongStart <= GEOM_EPS && end - start > GEOM_EPS) return;
        if (end - start <= GEOM_EPS && !(alongLow <= start + GEOM_EPS && alongHigh >= end - GEOM_EPS)) return;
        neighbours.push_back({alongStart, alongEnd, nearGap, farGap});
    });
    vector<double> cutPoints{start, end};
    for (auto& neighbour : neighbours) { cutPoints.push_back(neighbour.alongStart); cutPoints.push_back(neighbour.alongEnd); }
    sort(cutPoints.begin(), cutPoints.end());
    vector<double> points;
    for (double point : cutPoints)
        if (point >= start - GEOM_EPS && point <= end + GEOM_EPS && (points.empty() || point > points.back() + GEOM_EPS)) points.push_back(min(max(point, start), end));
    if (points.size() < 2) points = {start, end};
    vector<pair<double, double>> intervals;
    if (end - start <= GEOM_EPS) intervals.push_back({start, end});
    else for (size_t idx = 0; idx + 1 < points.size(); ++idx) intervals.push_back({points[idx], points[idx + 1]});
    vector<SideState> states;
    for (auto& interval : intervals) {
        double intervalStart = interval.first, intervalEnd = interval.second, mid = 0.5 * (intervalStart + intervalEnd);
        vector<const Neighbour*> covering;
        for (auto& neighbour : neighbours) if (neighbour.alongStart <= mid + GEOM_EPS && neighbour.alongEnd >= mid - GEOM_EPS) covering.push_back(&neighbour);
        sort(covering.begin(), covering.end(), [](const Neighbour* left, const Neighbour* right) { return left->nearGap < right->nearGap; });
        double nearestGap = IL_OPEN; int rowDepth = 0;
        if (!covering.empty() && covering[0]->nearGap < IL_OPEN_GAP) {
            nearestGap = covering[0]->nearGap; rowDepth = 1;
            double lastFarGap = covering[0]->farGap;
            for (size_t coverIdx = 1; coverIdx < covering.size() && rowDepth < IL_MAX_DEPTH; ++coverIdx) {
                if (covering[coverIdx]->nearGap <= lastFarGap + GEOM_EPS) { lastFarGap = max(lastFarGap, covering[coverIdx]->farGap); continue; }
                if (covering[coverIdx]->nearGap - lastFarGap <= IL_DEPTH_GAP_MULT * minSpacing + GEOM_EPS) { ++rowDepth; lastFarGap = covering[coverIdx]->farGap; }
                else break;
            }
        }
        if (!states.empty() && states.back().gap == nearestGap && states.back().depth == rowDepth) states.back().end = intervalEnd;
        else states.push_back({intervalStart, intervalEnd, nearestGap, rowDepth});
    }
    return states;
}

static double wireWidth(const Shape& shape) {
    if (shape.width > 0) return shape.width;
    return shape.direction == 'H' ? shape.box.height() : shape.box.width();
}

// ---------------------------------------------------------------- crossing arm factor
// value of an arm curve at arm x, with (ref, 1) appended: arms >= ref are the table's own geometry
static double armCurveAt(const ArmCurve& curve, const vector<double>& values, double refArm, double arm) {
    if (arm >= refArm) return 1.0;
    vector<pair<double, double>> points;
    for (size_t idx = 0; idx < curve.arms.size(); ++idx) if (curve.arms[idx] < refArm - 1e-9) points.push_back({curve.arms[idx], values[idx]});
    points.push_back({refArm, 1.0});
    return piecewiseInterp(points, max(0.0, arm));
}

// one wire's factor from its two arms (x <= y): exact where both arms are equal (SYM) and where one arm is at ref
// (ONE); between them, linear in the longer arm's loss h = 1 - ONE.  hx, hy: the two arms' losses (for s).
static double wireArmFactor(const ArmCurve& curve, double refArm, double shortArm, double longArm, double& lossShort, double& lossLong) {
    if (shortArm > longArm) swap(shortArm, longArm);
    double oneShort = armCurveAt(curve, curve.oneArmShort, refArm, shortArm), oneLong = armCurveAt(curve, curve.oneArmShort, refArm, longArm), symShort = armCurveAt(curve, curve.bothArmsShort, refArm, shortArm);
    lossShort = 1 - oneShort; lossLong = 1 - oneLong;
    if (lossShort <= 1e-12) return 1.0;
    return symShort + (oneShort - symShort) * (lossShort - lossLong) / lossShort;
}

// how far wire w's net runs on past `start` (along w, direction sign), following the net's shapes on w's layer
// along w's centre line; at most cap
static double armLength(const vector<Shape>& shapes, const ShapeFinder& findNearby, const Shape& wire, double start, int direction,
                       double maxLength) {
    bool isHorizontal = (wire.direction == 'H');
    double centreLine = isHorizontal ? 0.5 * (wire.box.yMin + wire.box.yMax) : 0.5 * (wire.box.xMin + wire.box.xMax);
    double reachedEnd = start;
    for (int step = 0; step < 1000 && fabs(reachedEnd - start) < maxLength; ++step) {
        double probe = reachedEnd + direction * 1e-4;
        double probeX = isHorizontal ? probe : centreLine, probeY = isHorizontal ? centreLine : probe;
        double furthest = reachedEnd; bool found = false;
        findNearby(wire.layer, Rect{probeX - 1e-6, probeY - 1e-6, probeX + 1e-6, probeY + 1e-6}, [&](int shapeId) {
            const Shape& shape = shapes[shapeId];
            if (shape.net != wire.net) return;
            const Rect& box = shape.box;
            if (!(box.xMin <= probeX + 1e-9 && box.xMax >= probeX - 1e-9 && box.yMin <= probeY + 1e-9 && box.yMax >= probeY - 1e-9)) return;
            double farEnd = isHorizontal ? (direction > 0 ? box.xMax : box.xMin) : (direction > 0 ? box.yMax : box.yMin);
            if (direction * (farEnd - furthest) > 0) { furthest = farEnd; found = true; }
        });
        if (!found || direction * (furthest - reachedEnd) <= 1e-9) break;
        reachedEnd = furthest;
    }
    return min(maxLength, max(0.0, direction * (reachedEnd - start)));
}

// How much a wire's neighbours END with it ("cut", 1) rather than run on past its end (0), over the stretch from the
// wire's end E to where the table's wire would end R.  A side counts as covered where a shape lies within the
// side's reach (1.5x its gap at the crossing, at least gap + min spacing; 3x min spacing if that side is open).
static double armCutFraction(const vector<Shape>& shapes, const ShapeFinder& findNearby, const Shape& wire, double minSpacing, double wireEnd,
                       double tableEnd, double gapPlus, double gapMinus) {
    double spanStart = min(wireEnd, tableEnd), spanEnd = max(wireEnd, tableEnd);
    if (spanEnd - spanStart <= GEOM_EPS) return 0.0;
    double coverage = 0;
    for (int side : {+1, -1}) {
        double gap = side > 0 ? gapPlus : gapMinus;
        double reachThreshold = gap >= IL_OPEN / 2 ? 3 * minSpacing : max(1.5 * gap, gap + minSpacing);
        double coveredLength = 0;
        for (auto& state : sideStatesAlong(shapes, findNearby, wire, minSpacing, spanStart, spanEnd, side))
            if (state.gap < IL_OPEN / 2 && state.gap <= reachThreshold + GEOM_EPS) coveredLength += state.end - state.start;
        coverage += 0.5 * min(1.0, coveredLength / (spanEnd - spanStart));
    }
    return 1.0 - coverage;
}

struct ArmStats { long crossings = 0, shortened = 0; double sumFactor = 0; };
static ArmStats armStats;

// The arm factor of a crossing.  For each wire: its two arms (from the crossing area's edges), how close its
// neighbours are (u: 0 = both sides open, 1 = minimum-spaced neighbours, from the wire's own side factor F as
// (F_open - F) / (F_open - 1)), and how much they end with the wire (cut).  The wire's factor blends the three
// solved settings:  alpha = (1-u)*OPEN + u*((1-cut)*FULL + cut*CUT).  The two wires combine with
// k = k0 + k1*sA*sB (k0, k1 blended the same way).  The u and cut blends are provisional (not solved directly).
static double crossingArmFactor(const CrossingTable& table, const vector<Shape>& shapes, const ShapeFinder& findNearby, const Shape& wireA,
                          const Shape& wireB, double widthA, double widthB, double spacingA, double spacingB, double sideFactorA, double sideFactorB,
                          const SideState& stateAPlus, const SideState& stateAMinus, const SideState& stateBPlus, const SideState& stateBMinus) {
    const ArmFactorTable& arms = table.armTable;
    struct WireArm { double factor, lossRatio, closeness, cutShare; };
    auto wireArm = [&](int side, const Shape& wire, const Shape& other, double ownWidth, double otherWidth, double minSpacing, double sideFactor,
                    const SideState& statePlus, const SideState& stateMinus) {
        double refArm = arms.tableHalfLength - otherWidth / 2;
        bool isHorizontal = (wire.direction == 'H');
        double crossStart = isHorizontal ? other.box.xMin : other.box.yMin, crossEnd = isHorizontal ? other.box.xMax : other.box.yMax;   // the crossing area along w
        double armMinus = armLength(shapes, findNearby, wire, crossStart, -1, refArm + 0.01), armPlus = armLength(shapes, findNearby, wire, crossEnd, +1, refArm + 0.01);
        // u from the side factor
        double phiOpen = phiOfSide(table.sidePhi[side], IL_OPEN, 3, ownWidth);
        double sideFactorOpen = combineSideFactors(phiOpen, phiOpen, table.sideInteraction);
        double closeness = sideFactorOpen > 1 + 1e-9 ? (sideFactorOpen - sideFactor) / (sideFactorOpen - 1) : 1.0;
        closeness = min(1.0, max(0.0, closeness));
        // cut, weighted by each arm's loss in the FULL setting
        double lossMinus = 1 - armCurveAt(arms.curves[side][1], arms.curves[side][1].oneArmShort, refArm, armMinus);
        double lossPlus = 1 - armCurveAt(arms.curves[side][1], arms.curves[side][1].oneArmShort, refArm, armPlus);
        double cutShare = 0;
        if (lossMinus + lossPlus > 1e-12) {
            double cutMinus = lossMinus > 1e-12 ? armCutFraction(shapes, findNearby, wire, minSpacing, crossStart - armMinus, crossStart - refArm, statePlus.gap, stateMinus.gap) : 0;
            double cutPlus = lossPlus > 1e-12 ? armCutFraction(shapes, findNearby, wire, minSpacing, crossEnd + armPlus, crossEnd + refArm, statePlus.gap, stateMinus.gap) : 0;
            cutShare = (lossMinus * cutMinus + lossPlus * cutPlus) / (lossMinus + lossPlus);
        }
        double envFactor[3], lossShortByEnv[3], lossLongByEnv[3];
        for (int env = 0; env < 3; ++env) envFactor[env] = wireArmFactor(arms.curves[side][env], refArm, armMinus, armPlus, lossShortByEnv[env], lossLongByEnv[env]);
        double weightOpen = 1 - closeness, weightFull = closeness * (1 - cutShare), weightCut = closeness * cutShare;
        double factor = weightOpen * envFactor[0] + weightFull * envFactor[1] + weightCut * envFactor[2];
        double lossShort = weightOpen * lossShortByEnv[0] + weightFull * lossShortByEnv[1] + weightCut * lossShortByEnv[2], lossLong = weightOpen * lossLongByEnv[0] + weightFull * lossLongByEnv[1] + weightCut * lossLongByEnv[2];
        double lossRatio = max(lossShort, lossLong) > 1e-12 ? min(lossShort, lossLong) / max(lossShort, lossLong) : 0.0;
        return WireArm{factor, lossRatio, closeness, cutShare};
    };
    WireArm armA = wireArm(0, wireA, wireB, widthA, widthB, spacingA, sideFactorA, stateAPlus, stateAMinus);
    WireArm armB = wireArm(1, wireB, wireA, widthB, widthA, spacingB, sideFactorB, stateBPlus, stateBMinus);
    double weightOpen = 0.5 * ((1 - armA.closeness) + (1 - armB.closeness)), weightCut = 0.5 * (armA.closeness * armA.cutShare + armB.closeness * armB.cutShare), weightFull = 1 - weightOpen - weightCut;
    double combineK0 = weightOpen * arms.combineK0[0] + weightFull * arms.combineK0[1] + weightCut * arms.combineK0[2];
    double combineK1 = weightOpen * arms.combineK1[0] + weightFull * arms.combineK1[1] + weightCut * arms.combineK1[2];
    double factor = combineSideFactors(armA.factor, armB.factor, combineK0 + combineK1 * armA.lossRatio * armB.lossRatio);
    factor = min(1.0, max(0.0, factor));
    ++armStats.crossings; armStats.sumFactor += factor; if (factor < 0.999) ++armStats.shortened;
    return factor;
}

// INTERLAYER_THIRD_FILE (Dec 31; Cap_Table_Generator/Crossings/Third_Layer_Env_Study.py --write):
//   RADIUS <um>                                   optional: the square around the crossing where density is measured
//   THIRD <lower layer> <upper layer> BELOW|ABOVE
//     KX <k>                                      share of the open crossing's fringe part (C - C0) that a plane there takes
//     SIDEA|SIDEB <gap> <share>                   rows: how much of that is left with same-layer neighbours <gap> minimum
//                                                 spacings away on both sides of the lower (A) / upper (B) wire; open = 1
//     ARMA|ARMB <um> <share>                      rows: ... with both arms of A / B only <um> long
//     E <density> <effect>                        rows: how much of the plane's effect metal of that density has
//   END
// taken = KX * (C_open - C0) * mean over A's two sides * mean over B's * mean over A's two arms * mean over B's * E(density)
// taken off the crossing's coupling after its arm factor.  Why: a crossing whose wires already have same-layer
// neighbours, or stop just past the crossing, has little far-reaching field left for the third layer to take.
inline bool loadInterlayerThird(const string& path, const vector<Layer>& layers, InterlayerTables& tables) {
    ifstream in(path);
    if (!in) { fprintf(stderr, "error: cannot open %s\n", path.c_str()); return false; }
    auto layerIndex = [&](const string& name) { for (size_t i = 0; i < layers.size(); ++i) if (layers[i].name == name) return (int)i; return -1; };
    InterlayerTables::ThirdSide* cur = nullptr;
    string line; int lineNo = 0;
    auto fail = [&](const string& why) { fprintf(stderr, "error: %s line %d: %s\n", path.c_str(), lineNo, why.c_str()); return false; };
    while (getline(in, line)) {
        ++lineNo;
        size_t hash = line.find('#'); if (hash != string::npos) line = line.substr(0, hash);
        istringstream ls(line); string kw;
        if (!(ls >> kw)) continue;
        if (kw == "RADIUS") { if (!(ls >> tables.thirdRadius) || tables.thirdRadius <= 0) return fail("expected: RADIUS <um>"); }
        else if (kw == "THIRD") {
            if (cur) return fail("THIRD inside a THIRD block (missing END)");
            string lo, hi, where;
            if (!(ls >> lo >> hi >> where) || (where != "BELOW" && where != "ABOVE")) return fail("expected: THIRD <lower> <upper> BELOW|ABOVE");
            int a = layerIndex(lo), b = layerIndex(hi);
            if (a < 0 || b < 0) return fail("unknown layer");
            cur = &tables.third[{a, b}][where == "ABOVE"]; *cur = InterlayerTables::ThirdSide(); cur->loaded = true;
        } else if (!cur) return fail("line outside a THIRD block");
        else if (kw == "END") {
            if (cur->effectByDensity.empty() || cur->bySideGap[0].empty() || cur->bySideGap[1].empty() || cur->byArm[0].empty() || cur->byArm[1].empty())
                return fail("a THIRD block needs SIDEA, SIDEB, ARMA, ARMB and E rows");
            cur = nullptr;
        } else if (kw == "KX") { if (!(ls >> cur->planeShare)) return fail("expected: KX <k>"); }
        else {
            vector<pair<double, double>>* rows = kw == "SIDEA" ? &cur->bySideGap[0] : kw == "SIDEB" ? &cur->bySideGap[1] : kw == "ARMA" ? &cur->byArm[0]
                                               : kw == "ARMB" ? &cur->byArm[1] : kw == "E" ? &cur->effectByDensity : nullptr;
            if (!rows) return fail("unknown keyword " + kw);
            double x, y;
            if (!(ls >> x >> y) || x <= 0) return fail("expected: " + kw + " <value above 0> <share>");
            rows->push_back({x, y});
        }
    }
    if (cur) { fprintf(stderr, "error: %s: missing END\n", path.c_str()); return false; }
    for (auto& entry : tables.third) for (auto& side : entry.second)
        for (auto* rows : {&side.bySideGap[0], &side.bySideGap[1], &side.byArm[0], &side.byArm[1], &side.effectByDensity}) sort(rows->begin(), rows->end());
    return true;
}

inline double unionAreaInside(const vector<Rect>& rects, const Rect& region);   // Pex_Test.cpp
struct ThirdStats { long crossings = 0, touched = 0; double sumFactor = 0; };
static ThirdStats thirdStats;

static double thirdRowsAt(const vector<pair<double, double>>& rows, double x) {   // linear, held past both ends
    if (x <= rows.front().first) return rows.front().second;
    for (size_t i = 0; i + 1 < rows.size(); ++i)
        if (x <= rows[i + 1].first) return linearInterp(x, rows[i].first, rows[i + 1].first, rows[i].second, rows[i + 1].second);
    return rows.back().second;
}
// one side of a wire: its neighbour g minimum spacings away, linear in 1/g (0 = open -> share 1)
static double thirdSideShare(const vector<pair<double, double>>& rows, double gap, double minSpacing) {
    if (gap >= IL_OPEN / 2) return 1.0;
    double g = gap / minSpacing;
    if (g <= rows.front().first) return rows.front().second;
    if (g >= rows.back().first) return linearInterp(1 / g, 0.0, 1 / rows.back().first, 1.0, rows.back().second);
    for (size_t i = 0; i + 1 < rows.size(); ++i)
        if (g <= rows[i + 1].first) return linearInterp(1 / g, 1 / rows[i + 1].first, 1 / rows[i].first, rows[i + 1].second, rows[i].second);
    return rows.back().second;
}
// one arm: linear in log(arm); full (1) from the study's own 8 um wires on; below the first row on towards 0 with the
// first two rows' slope in um
static double thirdArmShare(const vector<pair<double, double>>& rows, double arm, double refArm) {
    if (arm >= refArm) return 1.0;
    if (arm <= rows.front().first) {
        if (rows.size() < 2) return rows.front().second;
        double slope = (rows[1].second - rows[0].second) / (rows[1].first - rows[0].first);
        return max(0.0, rows[0].second - slope * (rows[0].first - arm));
    }
    for (size_t i = 0; i + 1 < rows.size(); ++i)
        if (arm <= rows[i + 1].first) return linearInterp(log(arm), log(rows[i].first), log(rows[i + 1].first), rows[i].second, rows[i + 1].second);
    return linearInterp(log(arm), log(rows.back().first), log(refArm), rows.back().second, 1.0);
}

// what is left of a crossing's coupling (after its arm factor) with the metal below A and above B
static double thirdLayerLeft(const InterlayerTables& tables, const vector<Layer>& layers, const vector<Shape>& shapes, const ShapeFinder& findNearby,
                             const Shape& lower, const Shape& upper, double coupling, double fringeOpen, double refHalfLength,
                             const SideState (&sidesA)[2], const SideState (&sidesB)[2]) {
    auto found = tables.third.find({lower.layer, upper.layer});
    if (found == tables.third.end() || coupling <= 0) return coupling;
    double r = tables.thirdRadius, before = coupling;
    Rect region{max(lower.box.xMin, upper.box.xMin) - r, max(lower.box.yMin, upper.box.yMin) - r,
                min(lower.box.xMax, upper.box.xMax) + r, min(lower.box.yMax, upper.box.yMax) + r};
    double area = (region.xMax - region.xMin) * (region.yMax - region.yMin);
    bool armsKnown = false; double arms[2][2] = {{0, 0}, {0, 0}}, refArm[2] = {0, 0};
    for (int side = 0; side < 2; ++side) {
        const auto& t = found->second[side];
        int layer = side == 0 ? lower.layer - 1 : upper.layer + 1;
        if (!t.loaded || layer < 0 || layer >= (int)layers.size() || area <= 0) continue;
        vector<Rect> rects;   // other nets' metal (the crossing's own nets' metal there is part of A or B)
        findNearby(layer, region, [&](int id) { if (shapes[id].net != lower.net && shapes[id].net != upper.net) rects.push_back(shapes[id].box); });
        if (rects.empty()) continue;
        double density = min(1.0, unionAreaInside(rects, region) / area);
        double effect = density < t.effectByDensity.front().first ? t.effectByDensity.front().second * density / t.effectByDensity.front().first
                                                                  : thirdRowsAt(t.effectByDensity, density);
        if (!armsKnown) {
            for (int wire = 0; wire < 2; ++wire) {
                const Shape& own = wire == 0 ? lower : upper; const Shape& other = wire == 0 ? upper : lower;
                bool isHorizontal = own.direction == 'H';
                double from = isHorizontal ? other.box.xMin : other.box.yMin, to = isHorizontal ? other.box.xMax : other.box.yMax;
                refArm[wire] = refHalfLength - (to - from) / 2;
                arms[wire][0] = armLength(shapes, findNearby, own, from, -1, refArm[wire] + 0.01);
                arms[wire][1] = armLength(shapes, findNearby, own, to, +1, refArm[wire] + 0.01);
            }
            armsKnown = true;
        }
        double share = 1;
        for (int wire = 0; wire < 2; ++wire) {
            const SideState (&sides)[2] = wire == 0 ? sidesA : sidesB;
            double spacing = layers[wire == 0 ? lower.layer : upper.layer].minSpacing;
            share *= 0.5 * (thirdSideShare(t.bySideGap[wire], sides[0].gap, spacing) + thirdSideShare(t.bySideGap[wire], sides[1].gap, spacing));
            share *= 0.5 * (thirdArmShare(t.byArm[wire], arms[wire][0], refArm[wire]) + thirdArmShare(t.byArm[wire], arms[wire][1], refArm[wire]));
        }
        double taken = t.planeShare * fringeOpen * share * effect;
        coupling *= 1 - min(0.8, taken / before);   // both sides: one after the other
    }
    ++thirdStats.crossings; if (coupling < before * 0.999) ++thirdStats.touched; thirdStats.sumFactor += coupling / before;
    return coupling;
}

// INTERLAYER_LONGARM_FILE (Dec 31; Cap_Table_Generator/Crossings/Long_Arm_Study.py):
//   REFLENGTH <um>                                  the crossing table's wire length (8)
//   LONGARM <lower> <upper>
//     ROW GAP <g> DEPTH <d> <L> <fA> <fB> <fBoth>   factor vs REFLENGTH when only A / only B / both are L long, with
//                                                   every side's nearest neighbour g minimum spacings away (0 = none)
//   END
inline bool loadInterlayerLongArm(const string& path, const vector<Layer>& layers, InterlayerTables& tables) {
    ifstream in(path);
    if (!in) { fprintf(stderr, "error: cannot open %s\n", path.c_str()); return false; }
    auto layerIndex = [&](const string& name) { for (size_t i = 0; i < layers.size(); ++i) if (layers[i].name == name) return (int)i; return -1; };
    InterlayerTables::LongArmTable* cur = nullptr;
    double refLength = 8;
    string line; int lineNo = 0;
    auto fail = [&](const string& why) { fprintf(stderr, "error: %s line %d: %s\n", path.c_str(), lineNo, why.c_str()); return false; };
    while (getline(in, line)) {
        ++lineNo;
        size_t hash = line.find('#'); if (hash != string::npos) line = line.substr(0, hash);
        istringstream ls(line); string kw;
        if (!(ls >> kw)) continue;
        if (kw == "REFLENGTH") { if (!(ls >> refLength) || refLength <= 0) return fail("expected: REFLENGTH <um>"); }
        else if (kw == "LONGARM") {
            string lo, hi; if (!(ls >> lo >> hi)) return fail("expected: LONGARM <lower> <upper>");
            int a = layerIndex(lo), b = layerIndex(hi); if (a < 0 || b < 0) return fail("unknown layer");
            cur = &tables.longArm[{a, b}]; cur->envs.clear(); cur->refLength = refLength;
        } else if (kw == "END") cur = nullptr;
        else if (kw == "ROW") {
            if (!cur) return fail("ROW outside a LONGARM block");
            string g, d; double gap, len, fa, fb, fboth; int depth;
            if (!(ls >> g >> gap >> d >> depth >> len >> fa >> fb >> fboth) || g != "GAP" || d != "DEPTH" || len <= refLength)
                return fail("expected: ROW GAP <g> DEPTH <d> <L > REFLENGTH> <fA> <fB> <fBoth>");
            InterlayerTables::LongArmEnv* env = nullptr;
            for (auto& e : cur->envs) if (e.gapMult == gap && e.depth == depth) env = &e;
            if (!env) { cur->envs.push_back({gap, depth, {}}); env = &cur->envs.back(); }
            env->rows.push_back({len, fa, fb, fboth});
        } else return fail("unknown keyword " + kw);
    }
    for (auto& entry : tables.longArm) for (auto& env : entry.second.envs) {
        sort(env.rows.begin(), env.rows.end());
        if (!env.rows.empty()) tables.longArmMaxLength = max(tables.longArmMaxLength, env.rows.back()[0]);
    }
    return true;
}

struct LongArmStats { long crossings = 0, longer = 0, extended = 0, held = 0; double sumFactor = 0, maxFactor = 1, maxLength = 0; };
static LongArmStats longArmStats;

// g(L) = column - 1 for one environment, in log2(L / ref): 0 at the reference length; past the last row extended
// with the slope of the last two rows (longArmExtend) or held at the last row's value
static double longArmColumnAt(const InterlayerTables::LongArmEnv& env, double ref, int column, double length, bool extend, bool& extended) {
    if (length <= ref) return 0.0;
    vector<pair<double, double>> pts{{0.0, 0.0}};
    for (auto& row : env.rows) pts.push_back({log2(row[0] / ref), row[column] - 1.0});
    double u = log2(length / ref);
    if (u <= pts.back().first) {
        for (size_t i = 0; i + 1 < pts.size(); ++i)
            if (u <= pts[i + 1].first) return linearInterp(u, pts[i].first, pts[i + 1].first, pts[i].second, pts[i + 1].second);
    }
    if (!extend || pts.size() < 2) return pts.back().second;
    extended = true;
    const auto& p1 = pts[pts.size() - 2]; const auto& p2 = pts.back();
    return p2.second + (p2.second - p1.second) / (p2.first - p1.first) * (u - p2.first);
}

// the same, between the table's environments: x = 1 / (nearest gap in minimum spacings), 0 = no neighbour;
// depth-1 rows along x, the DEPTH 3 row (C0) blended in at the minimum gap by depth
static double longArmAt(const InterlayerTables::LongArmTable& table, int column, double length, double gapMult, int depth, bool extend, bool& extended) {
    double x = (gapMult <= 0 || gapMult >= IL_OPEN / 2) ? 0.0 : min(1.0, 1.0 / max(gapMult, 1.0));
    vector<pair<double, double>> chain;   // (x, g) of the depth <= 1 rows
    double gC0 = NAN;
    for (auto& env : table.envs) {
        double g = longArmColumnAt(env, table.refLength, column, length, extend, extended);
        if (env.depth >= 3) gC0 = g;
        else chain.push_back({env.gapMult <= 0 ? 0.0 : 1.0 / env.gapMult, g});
    }
    if (chain.empty()) return 0.0;
    sort(chain.begin(), chain.end());
    double g = chain.front().second;
    if (x >= chain.back().first) g = chain.back().second;
    else for (size_t i = 0; i + 1 < chain.size(); ++i)
        if (x <= chain[i + 1].first) { g = linearInterp(x, chain[i].first, chain[i + 1].first, chain[i].second, chain[i + 1].second); break; }
    if (!std::isnan(gC0) && depth >= 2) {
        double w = (min(depth, 3) - 1) / 2.0 * x;
        g = (1 - w) * g + w * gC0;
    }
    return g;
}

// the long-wire factor of one crossing: 1 + gA + gB + cross term (both long)
static double longArmFactor(const InterlayerTables& tables, const vector<Layer>& layers, const Shape& lower, const Shape& upper, double widthA, double widthB,
                            const SideState& aPlus, const SideState& aMinus, const SideState& bPlus, const SideState& bMinus) {
    auto found = tables.longArm.find({lower.layer, upper.layer});
    if (found == tables.longArm.end()) return 1.0;
    const auto& table = found->second;
    double ref = table.refLength;
    double oxMin = max(lower.box.xMin, upper.box.xMin), oxMax = min(lower.box.xMax, upper.box.xMax);
    double oyMin = max(lower.box.yMin, upper.box.yMin), oyMax = min(lower.box.yMax, upper.box.yMax);
    auto arms = [&](const Shape& wire) {   // the wire's two arms past the crossing area
        return wire.direction == 'H' ? pair<double, double>{oxMin - wire.box.xMin, wire.box.xMax - oxMax}
                                     : pair<double, double>{oyMin - wire.box.yMin, wire.box.yMax - oyMax};
    };
    auto envOf = [&](const SideState& plus, const SideState& minus, double spacing) {   // nearest side: gap in spacings, depth
        const SideState& near = plus.gap <= minus.gap ? plus : minus;
        double g = near.gap >= IL_OPEN / 2 ? 0.0 : near.gap / spacing;
        return pair<double, int>{g, near.gap >= IL_OPEN / 2 ? 0 : near.depth};
    };
    auto [gapA, depthA] = envOf(aPlus, aMinus, layers[lower.layer].minSpacing);
    auto [gapB, depthB] = envOf(bPlus, bMinus, layers[upper.layer].minSpacing);
    bool extended = false;
    auto wireTerm = [&](const pair<double, double>& armPair, double otherWidth, int column, double gap, int depth, double& uMean, double& longest) {
        double g = 0; uMean = 0;
        for (double arm : {armPair.first, armPair.second}) {
            double len = 2 * max(0.0, arm) + otherWidth;      // the study's wires: symmetric, L = 2 arm + other width
            longest = max(longest, len);
            g += 0.5 * longArmAt(table, column, len, gap, depth, tables.longArmExtend, extended);
            uMean += 0.5 * log2(max(len, ref) / ref);
        }
        return g;
    };
    double uA, uB, longest = 0;
    double gA = wireTerm(arms(lower), widthB, 1, gapA, depthA, uA, longest);
    double gB = wireTerm(arms(upper), widthA, 2, gapB, depthB, uB, longest);
    double cross = 0;
    if (uA > 0 && uB > 0) {
        double lc = ref * pow(2.0, sqrt(uA * uB));
        auto crossAt = [&](double gap, int depth) {
            return longArmAt(table, 3, lc, gap, depth, tables.longArmExtend, extended) - longArmAt(table, 1, lc, gap, depth, tables.longArmExtend, extended)
                   - longArmAt(table, 2, lc, gap, depth, tables.longArmExtend, extended);
        };
        cross = 0.5 * (crossAt(gapA, depthA) + crossAt(gapB, depthB));
    }
    double factor = max(0.0, 1 + gA + gB + cross);
    ++longArmStats.crossings; longArmStats.sumFactor += factor;
    if (longest > ref) ++longArmStats.longer;
    if (!tables.longArmExtend && longest > tables.longArmMaxLength) { ++longArmStats.held; longArmStats.maxLength = max(longArmStats.maxLength, longest); }
    if (extended) { ++longArmStats.extended; longArmStats.maxFactor = max(longArmStats.maxFactor, factor); longArmStats.maxLength = max(longArmStats.maxLength, longest); }
    return factor;
}

// ---------------------------------------------------------------- near misses on the next layer (INTERLAYER_TIP, GROUND_NEAR; Jan 1)
// Two wires on adjacent layers that do not overlap in plan, lateral gap d.
//   INTERLAYER_TIP: a wire whose tip points at the side of a wire on the next layer couples to it (the tables only know crossings and
//   parallel runs).  Value: solved open pair (TIP rows), cut by the metal in the gap and around it (FIT, as Near_Miss_Study measured).
//   GROUND_NEAR: part of the coupling of a near miss (tip or parallel run beside) comes out of the two wires' ground (SHARE rows).
//   INTERLAYER_NEAR_FILE:  TIP <lower layer> UP|DOWN <d um> <fF>   the pointing wire is the upper (UP) / lower (DOWN) one
//                          FIT <six coefficients>     SHARE SIDE|TIP <d um> <share>
struct NearTables {
    map<pair<int, int>, vector<pair<double, double>>> tip;   // (lower layer, 1 = pointing wire on top) -> (d, fF)
    vector<double> fit;
    vector<pair<double, double>> shareSide, shareTip;
    bool tipOn = false, groundOn = false;
};
static NearTables nearTables;
inline double unionAreaInside(const vector<Rect>& rects, const Rect& region);   // Pex_Test.cpp

inline bool loadNearTables(const string& path, const vector<Layer>& layers, NearTables& t) {
    ifstream in(path);
    if (!in) { fprintf(stderr, "error: cannot open %s\n", path.c_str()); return false; }
    string line; int lineNo = 0;
    while (getline(in, line)) {
        ++lineNo;
        size_t hash = line.find('#'); if (hash != string::npos) line = line.substr(0, hash);
        istringstream ls(line); string kw, name, which; double d, v;
        if (!(ls >> kw)) continue;
        bool ok = false;
        if (kw == "TIP" && (ls >> name >> which >> d >> v) && (which == "UP" || which == "DOWN")) {
            for (size_t i = 0; i < layers.size(); ++i) if (layers[i].name == name) { t.tip[{(int)i, which == "UP"}].push_back({d, v}); ok = true; }
        } else if (kw == "FIT") { while (ls >> v) t.fit.push_back(v); ok = t.fit.size() == 6; }
        else if (kw == "SHARE" && (ls >> which >> d >> v)) { (which == "TIP" ? t.shareTip : t.shareSide).push_back({d, v}); ok = which == "TIP" || which == "SIDE"; }
        if (!ok) { fprintf(stderr, "error: %s line %d: not understood\n", path.c_str(), lineNo); return false; }
    }
    return true;
}
static double nearRow(const vector<pair<double, double>>& rows, double d, bool logs) {   // in log(d), held past both ends
    if (rows.empty()) return 0;
    if (d <= rows.front().first) return rows.front().second;
    for (size_t i = 0; i + 1 < rows.size(); ++i)
        if (d <= rows[i + 1].first) {
            double f = log(d / rows[i].first) / log(rows[i + 1].first / rows[i].first);
            return logs ? exp((1 - f) * log(rows[i].second) + f * log(rows[i + 1].second)) : (1 - f) * rows[i].second + f * rows[i + 1].second;
        }
    return rows.back().second;
}
// coupling of a tip: lower / upper run in different directions and do not overlap in plan
static double tipCoupling(const vector<Layer>& layers, const vector<Shape>& shapes, const ShapeFinder& findNearby, const Shape& lower, const Shape& upper,
                          double overlapX, double overlapY, double minWidthLower, double minWidthUpper, PairGeometry* geomOut) {
    bool alongX = overlapX <= GEOM_EPS;                       // the gap is along x
    double d = alongX ? -overlapX : -overlapY, across = alongX ? overlapY : overlapX;
    if (d < 0) d = 0;
    if (across <= GEOM_EPS) return 0;
    const Shape& pointer = (lower.direction == 'H') == alongX ? lower : upper; const Shape& target = &pointer == &lower ? upper : lower;
    double pointerMinWidth = &pointer == &lower ? minWidthLower : minWidthUpper;
    auto rows = nearTables.tip.find({lower.layer, &pointer == &upper});
    if (rows == nearTables.tip.end() || d > rows->second.back().first) return 0;
    const Rect& p = pointer.box; const Rect& q = target.box;
    bool high = alongX ? q.xMin >= p.xMax - GEOM_EPS : q.yMin >= p.yMax - GEOM_EPS;      // the target lies on the + side
    double tip = alongX ? (high ? p.xMax : p.xMin) : (high ? p.yMax : p.yMin), edge = alongX ? (high ? q.xMin : q.xMax) : (high ? q.yMin : q.yMax);
    double wLow = alongX ? p.yMin : p.xMin, wHigh = alongX ? p.yMax : p.xMax;
    // the pointing net's own metal goes on past the tip: not a tip
    double a = high ? tip : tip - 0.05, b = high ? tip + 0.05 : tip;
    Rect beyond = alongX ? Rect{a, wLow, b, wHigh} : Rect{wLow, a, wHigh, b};
    bool goesOn = false;
    findNearby(pointer.layer, beyond, [&](int id) {
        const Shape& s = shapes[id];
        if (s.net != pointer.net || s.id == pointer.id) return;
        double ox = min(s.box.xMax, beyond.xMax) - max(s.box.xMin, beyond.xMin), oy = min(s.box.yMax, beyond.yMax) - max(s.box.yMin, beyond.yMin);
        if ((alongX ? ox : oy) > 0.01 && (alongX ? oy : ox) > 0.5 * (wHigh - wLow)) goesOn = true;
    });
    if (goesOn) return 0;
    double lo = min(tip, edge), hi = max(tip, edge), pl = alongX ? p.yMin : p.xMin, ph = alongX ? p.yMax : p.xMax;
    double half = max(d, 0.3) + 0.5, tl = alongX ? q.yMin : q.xMin, th = alongX ? q.yMax : q.xMax;
    double targetShare = max(0.0, min(th, ph + half) - max(tl, pl - half)) / (ph - pl + 2 * half);
    double value = nearRow(rows->second, d, true) * sqrt(wireWidth(pointer) / pointerMinWidth) * min(1.0, pointer.lineLength()) * targetShare;
    Rect gap = alongX ? Rect{lo, pl - 0.25, hi, ph + 0.25} : Rect{pl - 0.25, lo, ph + 0.25, hi};
    Rect around = alongX ? Rect{lo - 1, pl - 2, hi + 1, ph + 2} : Rect{pl - 2, lo - 1, ph + 2, hi + 1};
    auto area = [](const Rect& r) { return max(0.0, r.xMax - r.xMin) * max(0.0, r.yMax - r.yMin); };
    // cheap first look: metal in the gap alone often kills it (small query); what is left below 0.002 fF is dropped
    const double smallest = 2e-3;
    if (value < smallest) return 0;
    if (nearTables.fit.size() == 6 && area(gap) > 1e-6) {
        double g = 0, ld = log(max(d, 0.15) / 0.15);
        for (int layer : {lower.layer, upper.layer}) {
            vector<Rect> rects;
            findNearby(layer, gap, [&](int id) { if (id != lower.id && id != upper.id) rects.push_back(shapes[id].box); });
            if (!rects.empty()) g = max(g, unionAreaInside(rects, gap) / area(gap));
        }
        if (value * exp(min(0.0, sqrt(g) * (nearTables.fit[0] + nearTables.fit[1] * ld))) < smallest) return 0;
    }
    double gapPair = 0, gapOuter = 0, ringPair = 0, ringOuter = 0; int outerCount = 0;
    for (int layer = max(0, lower.layer - 1); layer <= min((int)layers.size() - 1, upper.layer + 1); ++layer) {
        vector<Rect> rects;
        findNearby(layer, around, [&](int id) { if (id != lower.id && id != upper.id) rects.push_back(shapes[id].box); });
        double inGap = area(gap) > 1e-6 ? unionAreaInside(rects, gap) : 0, all = unionAreaInside(rects, around);
        double g = area(gap) > 1e-6 ? inGap / area(gap) : 0, ring = (all - inGap) / max(1e-6, area(around) - area(gap));
        if (layer == lower.layer || layer == upper.layer) { gapPair = max(gapPair, g); ringPair += ring / 2; }
        else { gapOuter = max(gapOuter, g); ringOuter += ring; ++outerCount; }
    }
    if (outerCount) ringOuter /= outerCount;
    if (nearTables.fit.size() == 6) {
        double ld = log(max(d, 0.15) / 0.15), g = sqrt(gapPair); const auto& c = nearTables.fit;
        value *= exp(min(0.0, c[0] * g + c[1] * g * ld + c[2] * ringPair + c[3] * ringPair * ld + c[4] * ringOuter + c[5] * sqrt(gapOuter)));
    }
    if (value < smallest) return 0;
    if (geomOut) {
        double mid = 1e-3;   // at least 2 nm wide, so that the RC network finds the spot
        geomOut->slabXMin = alongX ? lo - mid : max(p.xMin, q.xMin); geomOut->slabXMax = alongX ? hi + mid : min(p.xMax, q.xMax);
        geomOut->slabYMin = alongX ? max(p.yMin, q.yMin) : lo - mid; geomOut->slabYMax = alongX ? min(p.yMax, q.yMax) : hi + mid;
        geomOut->slabZMin = layers[lower.layer].zBottom + layers[lower.layer].thickness; geomOut->slabZMax = layers[upper.layer].zBottom;
        geomOut->gap = geomOut->slabZMax - geomOut->slabZMin; geomOut->runLengthOrArea = across; geomOut->facingAxis = 'z'; geomOut->interlayerKind = 'X';
    }
    return value;
}

struct InterlayerStats { long crossings = 0, parallelRuns = 0, oldFormula = 0; };
static InterlayerStats interlayerStats;

// Inter-layer coupling of two shapes on adjacent layers (fF), or < 0 if the table does not apply (caller falls back
// to the old formula).  g (optional) gets the region the RC network attaches the capacitor to.
inline double interlayerCoupling(const InterlayerTables& tables, const vector<Layer>& layers, const vector<Shape>& shapes, const ShapeFinder& findNearby,
                     const Shape& shape1, const Shape& shape2, PairGeometry* geomOut) {
    const Shape& lower = shape1.layer < shape2.layer ? shape1 : shape2;   // lower
    const Shape& upper = shape1.layer < shape2.layer ? shape2 : shape1;   // upper
    if (lower.isVia || upper.isVia || lower.direction == 'N' || upper.direction == 'N') return -1;
    pair<int, int> layerPair{lower.layer, upper.layer};
    double widthA = wireWidth(lower), widthB = wireWidth(upper);
    double spacingA = layers[lower.layer].minSpacing, spacingB = layers[upper.layer].minSpacing;
    double overlapX = min(lower.box.xMax, upper.box.xMax) - max(lower.box.xMin, upper.box.xMin);
    double overlapY = min(lower.box.yMax, upper.box.yMax) - max(lower.box.yMin, upper.box.yMin);
    if (lower.direction != upper.direction) {                                   // crossing
        auto found = tables.crossing.find(layerPair);
        if (found == tables.crossing.end()) return -1;
        if (overlapX <= GEOM_EPS || overlapY <= GEOM_EPS)
            return nearTables.tipOn ? tipCoupling(layers, shapes, findNearby, lower, upper, overlapX, overlapY, found->second.sidePhi[0].minWidth, found->second.sidePhi[1].minWidth, geomOut) : 0;
        const CrossingTable& crossTable = found->second;
        // A's sides at B's centreline, B's sides at A's centreline
        double posOnA = lower.direction == 'H' ? 0.5 * (upper.box.xMin + upper.box.xMax) : 0.5 * (upper.box.yMin + upper.box.yMax);
        double posOnB = upper.direction == 'H' ? 0.5 * (lower.box.xMin + lower.box.xMax) : 0.5 * (lower.box.yMin + lower.box.yMax);
        auto sideStateAt = [&](const Shape& wire, double minSpacing, double pos, int direction) {
            auto states = sideStatesAlong(shapes, findNearby, wire, minSpacing, pos, pos, direction);
            return states.empty() ? SideState{pos, pos, IL_OPEN, 0} : states[0];
        };
        SideState stateAPlus = sideStateAt(lower, spacingA, posOnA, +1), stateAMinus = sideStateAt(lower, spacingA, posOnA, -1), stateBPlus = sideStateAt(upper, spacingB, posOnB, +1), stateBMinus = sideStateAt(upper, spacingB, posOnB, -1);
        auto phiFor = [&](int side, const SideState& state, double width) {
            return phiOfSide(crossTable.sidePhi[side], state.gap, state.gap >= IL_OPEN / 2 ? 3 : state.depth, width);
        };
        double phiAPlus = phiFor(0, stateAPlus, widthA), phiAMinus = phiFor(0, stateAMinus, widthA);
        double phiBPlus = phiFor(1, stateBPlus, widthB), phiBMinus = phiFor(1, stateBMinus, widthB);
        double sideFactorA = combineSideFactors(phiAPlus, phiAMinus, crossTable.sideInteraction);
        double sideFactorB = combineSideFactors(phiBPlus, phiBMinus, crossTable.sideInteraction);
        double coupling;
        if (!crossTable.hasCorners) coupling = crossingC0(crossTable, widthA, widthB) * sideFactorA * sideFactorB;
        else {
            auto corner = [&](const SideState& a, const SideState& b, double phiFarA, double phiFarB) {
                return cornerExtraAt(crossTable.cornerGapsA, crossTable.cornerGapsB, crossTable.cornerExtra, a.gap, b.gap) *
                       (1 + crossTable.cornerEtaA * (phiFarA - 1)) * (1 + crossTable.cornerEtaB * (phiFarB - 1));
            };
            double extra = corner(stateAPlus, stateBPlus, phiAMinus, phiBMinus) + corner(stateAPlus, stateBMinus, phiAMinus, phiBPlus) +
                           corner(stateAMinus, stateBPlus, phiAPlus, phiBMinus) + corner(stateAMinus, stateBMinus, phiAPlus, phiBPlus);
            // the corner fringe does not grow with the wires' widths: extra is in units of C0 at minimum widths
            coupling = crossingC0(crossTable, widthA, widthB) * sideFactorA * sideFactorB +
                       crossingC0(crossTable, crossTable.sidePhi[0].minWidth, crossTable.sidePhi[1].minWidth) * extra;
        }
        if (tables.armOn && crossTable.armTable.loaded) coupling *= crossingArmFactor(crossTable, shapes, findNearby, lower, upper, widthA, widthB, spacingA, spacingB, sideFactorA, sideFactorB, stateAPlus, stateAMinus, stateBPlus, stateBMinus);
        if (tables.longArmOn) coupling *= longArmFactor(tables, layers, lower, upper, widthA, widthB, stateAPlus, stateAMinus, stateBPlus, stateBMinus);
        if (tables.thirdOn) {    // metal on the layer below A / above B (INTERLAYER_THIRD)
            double phiOpenA = phiOfSide(crossTable.sidePhi[0], IL_OPEN, 3, widthA), phiOpenB = phiOfSide(crossTable.sidePhi[1], IL_OPEN, 3, widthB);
            double c0 = crossingC0(crossTable, widthA, widthB);
            double open = c0 * combineSideFactors(phiOpenA, phiOpenA, crossTable.sideInteraction) * combineSideFactors(phiOpenB, phiOpenB, crossTable.sideInteraction);
            if (crossTable.hasCorners)   // all four corners open
                open += 4 * crossingC0(crossTable, crossTable.sidePhi[0].minWidth, crossTable.sidePhi[1].minWidth) *
                        cornerExtraAt(crossTable.cornerGapsA, crossTable.cornerGapsB, crossTable.cornerExtra, IL_OPEN, IL_OPEN) *
                        (1 + crossTable.cornerEtaA * (phiOpenA - 1)) * (1 + crossTable.cornerEtaB * (phiOpenB - 1));
            SideState sidesA[2] = {stateAPlus, stateAMinus}, sidesB[2] = {stateBPlus, stateBMinus};
            coupling = thirdLayerLeft(tables, layers, shapes, findNearby, lower, upper, coupling, open - c0, crossTable.armTable.tableHalfLength, sidesA, sidesB);
        }
        if (geomOut) {
            geomOut->slabXMin = max(lower.box.xMin, upper.box.xMin); geomOut->slabXMax = min(lower.box.xMax, upper.box.xMax);
            geomOut->slabYMin = max(lower.box.yMin, upper.box.yMin); geomOut->slabYMax = min(lower.box.yMax, upper.box.yMax);
            geomOut->slabZMin = layers[lower.layer].zBottom + layers[lower.layer].thickness; geomOut->slabZMax = layers[upper.layer].zBottom;
            geomOut->gap = geomOut->slabZMax - geomOut->slabZMin; geomOut->runLengthOrArea = overlapX * overlapY; geomOut->facingAxis = 'z'; geomOut->interlayerKind = 'X';
        }
        ++interlayerStats.crossings;
        return coupling;
    }
    // parallel run
    auto found = tables.parallel.find(layerPair);
    if (found == tables.parallel.end()) return -1;
    const ParallelTable& parTable = found->second;
    bool isHorizontal = (lower.direction == 'H');
    double runStart = isHorizontal ? max(lower.box.xMin, upper.box.xMin) : max(lower.box.yMin, upper.box.yMin);
    double runEnd = isHorizontal ? min(lower.box.xMax, upper.box.xMax) : min(lower.box.yMax, upper.box.yMax);
    if (runEnd - runStart <= GEOM_EPS) return 0;
    double centreA = isHorizontal ? 0.5 * (lower.box.yMin + lower.box.yMax) : 0.5 * (lower.box.xMin + lower.box.xMax);
    double centreB = isHorizontal ? 0.5 * (upper.box.yMin + upper.box.yMax) : 0.5 * (upper.box.xMin + upper.box.xMax);
    double edgeGap = fabs(centreB - centreA) - (widthA + widthB) / 2;
    if (edgeGap > parTable.maxEdgeGap + GEOM_EPS) return 0;
    int towardB = centreB >= centreA ? +1 : -1;                              // the direction from A towards B
    auto statesAPlus = sideStatesAlong(shapes, findNearby, lower, spacingA, runStart, runEnd, towardB), statesAMinus = sideStatesAlong(shapes, findNearby, lower, spacingA, runStart, runEnd, -towardB);
    auto statesBPlus = sideStatesAlong(shapes, findNearby, upper, spacingB, runStart, runEnd, towardB), statesBMinus = sideStatesAlong(shapes, findNearby, upper, spacingB, runStart, runEnd, -towardB);
    vector<double> cutPoints{runStart, runEnd};
    for (auto* stateList : {&statesAPlus, &statesAMinus, &statesBPlus, &statesBMinus}) for (auto& state : *stateList) { cutPoints.push_back(state.start); cutPoints.push_back(state.end); }
    sort(cutPoints.begin(), cutPoints.end());
    auto gapAt = [](const vector<SideState>& stateVec, double mid) {
        for (auto& state : stateVec) if (mid >= state.start - GEOM_EPS && mid <= state.end + GEOM_EPS) return state.gap;
        return IL_OPEN;
    };
    double coupling = 0, prevCut = runStart;
    for (double cut : cutPoints) {
        if (cut <= prevCut + GEOM_EPS) continue;
        double mid = 0.5 * (prevCut + cut);
        ParallelSides sides{gapAt(statesAPlus, mid), gapAt(statesAMinus, mid), gapAt(statesBPlus, mid), gapAt(statesBMinus, mid)};
        coupling += parallelCouplingPerUm(parTable, edgeGap, widthA, widthB, sides) * (cut - prevCut);
        prevCut = cut;
    }
    if (geomOut) {
        double acrossALow = isHorizontal ? lower.box.yMin : lower.box.xMin, acrossAHigh = isHorizontal ? lower.box.yMax : lower.box.xMax;
        double acrossBLow = isHorizontal ? upper.box.yMin : upper.box.xMin, acrossBHigh = isHorizontal ? upper.box.yMax : upper.box.xMax;
        double acrossLow = min(acrossALow, acrossBLow), acrossHigh = max(acrossAHigh, acrossBHigh);
        if (isHorizontal) { geomOut->slabXMin = runStart; geomOut->slabXMax = runEnd; geomOut->slabYMin = acrossLow; geomOut->slabYMax = acrossHigh; }
        else   { geomOut->slabYMin = runStart; geomOut->slabYMax = runEnd; geomOut->slabXMin = acrossLow; geomOut->slabXMax = acrossHigh; }
        geomOut->slabZMin = layers[lower.layer].zBottom + layers[lower.layer].thickness; geomOut->slabZMax = layers[upper.layer].zBottom;
        geomOut->gap = geomOut->slabZMax - geomOut->slabZMin; geomOut->runLengthOrArea = runEnd - runStart; geomOut->facingAxis = 'z'; geomOut->interlayerKind = 'P';
    }
    ++interlayerStats.parallelRuns;
    return coupling;
}
