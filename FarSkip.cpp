// FarSkip.cpp -- two terms for sparse layouts (Dec 26), both off unless switched on in the tech file:
//
//   FAR_ENV ON    A same-layer pair past the last plain row of the captable (its far rows, solved with nothing above
//                 or below) is scaled by the metal under and over the gap: at sample points of the gap's clear part,
//                 the nearest layer below (1..3 down) and above (1..2 up) with metal there.  Factor
//                     (1 - sum_d share_d(cover_d) * (1 - F_below(d, s))) * (1 - sum_d cover_d * (1 - F_above(d, s)))
//                 F = captable FARENV (per-um with a full plane d layers away / per-um with nothing), share =
//                 FARCOVER (how the effect grows with partial cover; linear where there is no row).  Between the last
//                 plain row and the first far row the factor is blended in from 1, as the short-run factor.
//
//   SKIPLAYER ON  Coupling between wires 2 or 3 layers apart (SKIPLAYER_FILE, Skip_Layer_Study.py): parallel runs
//                 (same direction, centre lines up to the table's last distance apart) per um of common run, and
//                 crossings per crossing; times the neighbour factor of each wire (SKIPPSI: its nearest same-layer
//                 metal beside it) and the share of the region between them with no metal on the layers between.
//                 Wires only (no via pads: the near-miss lesson -- isolated pads / tips overshoot).
#pragma once

// ---------------------------------------------------------------- shared helpers
// Linear interpolation in a sorted (x, y) table, clamped at both ends.
inline double tableAt(const vector<pair<double, double>>& rows, double x) {
    if (rows.empty()) return 1.0;
    if (x <= rows.front().first) return rows.front().second;
    if (x >= rows.back().first) return rows.back().second;
    size_t idx = 0;
    while (rows[idx + 1].first < x) ++idx;
    double weight = (x - rows[idx].first) / (rows[idx + 1].first - rows[idx].first);
    return rows[idx].second + weight * (rows[idx + 1].second - rows[idx].second);
}

// True if any shape of the layer covers the point (excluding the given shapes).
inline bool metalAt(const ShapeFinder& findNearby, const vector<Shape>& shapes, int layer, double x, double y, int skipA = -1, int skipB = -1) {
    bool found = false;
    findNearby(layer, Rect{x - 1e-6, y - 1e-6, x + 1e-6, y + 1e-6}, [&](int shapeId) {
        if (found || shapeId == skipA || shapeId == skipB) return;
        const Rect& box = shapes[shapeId].box;
        if (box.xMin <= x && x <= box.xMax && box.yMin <= y && y <= box.yMax) found = true;
    });
    return found;
}

// ---------------------------------------------------------------- FAR_ENV
struct FarEnvStats { long pairs = 0; double scaledFF = 0, beforeFF = 0; };
static FarEnvStats farEnvStats;

// The largest captable spacing of the layer below its first far (RUNFACTOR) row: up to there nothing changes.
inline double lastPlainRow(const Tech& tech, int layer) {
    if (layer >= (int)tech.runFactors.size() || tech.runFactors[layer].empty()) return 1e300;
    double firstFactor = 1e300;
    for (auto& width : tech.runFactors[layer]) if (!width.second.empty()) firstFactor = min(firstFactor, width.second.begin()->first);
    const LayerCapEnvTables& tables = tech.capEnvTables[layer];
    const CouplingCurve* curve = tables.curvesByWidth[ENV_NONE].empty() ? &tech.captableCurves[layer] : &tables.curvesByWidth[ENV_NONE].begin()->second;
    double plainLast = 0;
    for (double rowSpacing : curve->spacings) if (rowSpacing < firstFactor - 1e-9) plainLast = rowSpacing;
    return plainLast > 0 ? plainLast : firstFactor;
}

// F(depth, spacing) for one side: interpolated in log(spacing) over the FARENV rows; between the last plain row and
// the first row it is blended from 1.  No row for that depth: 1 (no effect).
inline double farEnvFactorAt(const map<int, vector<pair<double, double>>>& byDepth, int depth, double spacing, double plainLast) {
    auto found = byDepth.find(depth);
    if (found == byDepth.end() || found->second.empty()) return 1.0;
    const auto& rows = found->second;
    double first = rows.front().first;
    if (spacing <= plainLast) return 1.0;
    if (spacing < first) {
        double weight = log(spacing / plainLast) / log(first / plainLast);
        return 1.0 + weight * (rows.front().second - 1.0);
    }
    if (spacing >= rows.back().first) return rows.back().second;
    size_t idx = 0;
    while (rows[idx + 1].first < spacing) ++idx;
    double weight = log(spacing / rows[idx].first) / log(rows[idx + 1].first / rows[idx].first);
    return rows[idx].second + weight * (rows[idx + 1].second - rows[idx].second);
}

// The factor for one same-layer pair, from sample points over the clear part of its gap.
inline double farEnvFactor(const Tech& tech, const vector<Shape>& shapes, const ShapeFinder& findNearby, const Shape& shapeA,
                           const Shape& shapeB, const PairGeometry& geom) {
    int layer = shapeA.layer, layerCount = (int)tech.layers.size();
    if (layer >= (int)tech.farEnv.size()) return 1.0;
    double plainLast = lastPlainRow(tech, layer);
    double spacing = geom.gap;
    if (spacing <= plainLast) return 1.0;
    bool gapInX = (geom.facingAxis == 'x');
    // across: from one wire's far edge to the other's (as CAP_ENV): metal under the wires' inner edges counts too
    double acrossLow = gapInX ? min(shapeA.box.xMin, shapeB.box.xMin) : min(shapeA.box.yMin, shapeB.box.yMin);
    double acrossHigh = gapInX ? max(shapeA.box.xMax, shapeB.box.xMax) : max(shapeA.box.yMax, shapeB.box.yMax);
    if (acrossHigh <= acrossLow) return 1.0;
    double clearTotal = 0;
    for (auto& interval : geom.clearIntervals) clearTotal += interval.second - interval.first;
    if (clearTotal <= GEOM_EPS) return 1.0;
    const int ALONG = 12, ACROSS = 6, MAX_BELOW = 3, MAX_ABOVE = 2;
    int countBelow[MAX_BELOW + 1] = {0}, countAbove[MAX_ABOVE + 1] = {0}, samples = 0;
    for (int alongIdx = 0; alongIdx < ALONG; ++alongIdx) {
        // the sample's position along the clear intervals (as if laid end to end)
        double target = clearTotal * (alongIdx + 0.5) / ALONG, along = 0;
        for (auto& interval : geom.clearIntervals) {
            double length = interval.second - interval.first;
            if (target <= length) { along = interval.first + target; break; }
            target -= length;
        }
        for (int acrossIdx = 0; acrossIdx < ACROSS; ++acrossIdx) {
            double across = acrossLow + (acrossHigh - acrossLow) * (acrossIdx + 0.5) / ACROSS;
            double x = gapInX ? across : along, y = gapInX ? along : across;
            ++samples;
            for (int depth = 1; depth <= MAX_BELOW && layer - depth >= 0; ++depth)
                if (metalAt(findNearby, shapes, layer - depth, x, y)) { ++countBelow[depth]; break; }
            for (int depth = 1; depth <= MAX_ABOVE && layer + depth < layerCount; ++depth)
                if (metalAt(findNearby, shapes, layer + depth, x, y)) { ++countAbove[depth]; break; }
        }
    }
    double reductionBelow = 0, reductionAbove = 0;
    for (int depth = 1; depth <= MAX_BELOW; ++depth) {
        if (!countBelow[depth]) continue;
        double cover = (double)countBelow[depth] / samples;
        auto shareRows = tech.farCover[layer].find(depth);
        if (shareRows == tech.farCover[layer].end()) shareRows = tech.farCover[layer].find(2);   // depth 3: depth 2's curve
        double share = shareRows != tech.farCover[layer].end() ? tableAt(shareRows->second, cover) : cover;
        reductionBelow += share * (1.0 - farEnvFactorAt(tech.farEnv[layer][0], depth, spacing, plainLast));
    }
    for (int depth = 1; depth <= MAX_ABOVE; ++depth) {
        if (!countAbove[depth]) continue;
        double cover = (double)countAbove[depth] / samples;
        reductionAbove += cover * (1.0 - farEnvFactorAt(tech.farEnv[layer][1], depth, spacing, plainLast));
    }
    return max(0.0, 1.0 - reductionBelow) * max(0.0, 1.0 - reductionAbove);
}

// ---------------------------------------------------------------- SKIPLAYER tables
struct SkipLayerTables {
    bool loaded = false;
    double reach = 0;   // the largest centre-line distance of any SKIPPAR row (candidate search distance)
    map<pair<int, int>, map<pair<double, double>, vector<pair<double, double>>>> parallel;   // (lo, hi) -> (wA, wB) -> (D, fF/um)
    map<pair<int, int>, vector<array<double, 3>>> crossing;                                    // (lo, hi) -> (wA, wB, fF)
    map<tuple<int, int, int, int>, vector<array<double, 3>>> psi;   // (lo, hi, wire 0 lower / 1 upper, kind 0 par / 1 x) -> (gap, D, factor)
    bool hasPair(int lo, int hi) const { return parallel.count({lo, hi}) || crossing.count({lo, hi}); }
};
static SkipLayerTables skipLayerTables;
struct SkipLayerStats { long parallel = 0, crossings = 0; double parallelFF = 0, crossingFF = 0; };
static SkipLayerStats skipLayerStats;

inline bool loadSkipLayerTables(const string& path, const vector<Layer>& layers, SkipLayerTables& tables) {
    ifstream file(path);
    if (!file) { fprintf(stderr, "error: cannot open SKIPLAYER_FILE '%s'\n", path.c_str()); return false; }
    auto layerOf = [&](const string& name) { for (size_t idx = 0; idx < layers.size(); ++idx) if (layers[idx].name == name) return (int)idx; return -1; };
    string line;
    int lineNumber = 0;
    vector<pair<double, double>>* parRows = nullptr;
    vector<array<double, 3>>* tripleRows = nullptr;
    auto fail = [&](const string& message) { fprintf(stderr, "error: %s:%d: %s\n", path.c_str(), lineNumber, message.c_str()); return false; };
    while (getline(file, line)) {
        ++lineNumber;
        size_t hash = line.find('#');
        if (hash != string::npos) line.erase(hash);
        istringstream in(line);
        string keyword;
        if (!(in >> keyword)) continue;
        if (keyword == "SKIPPAR" || keyword == "SKIPX" || keyword == "SKIPPSI") {
            if (parRows || tripleRows) return fail(keyword + " before END");
            string loName, hiName;
            if (!(in >> loName >> hiName)) return fail("expected the two layer names");
            int lo = layerOf(loName), hi = layerOf(hiName);
            if (lo < 0 || hi < 0 || hi - lo < 2) return fail("unknown layers or not 2+ apart: " + loName + " " + hiName);
            if (keyword == "SKIPPAR") {
                string waKeyword, wbKeyword; double wa, wb;
                if (!(in >> waKeyword >> wa >> wbKeyword >> wb) || waKeyword != "WA" || wbKeyword != "WB") return fail("expected: SKIPPAR <lo> <hi> WA <w> WB <w>");
                parRows = &tables.parallel[{lo, hi}][{wa, wb}];
            } else if (keyword == "SKIPX") {
                tripleRows = &tables.crossing[{lo, hi}];
            } else {
                string wireKeyword, wire, kindKeyword, kind;
                if (!(in >> wireKeyword >> wire >> kindKeyword >> kind) || wireKeyword != "WIRE" || kindKeyword != "KIND")
                    return fail("expected: SKIPPSI <lo> <hi> WIRE LOWER|UPPER KIND PAR|X");
                tripleRows = &tables.psi[make_tuple(lo, hi, wire == "LOWER" ? 0 : 1, kind == "PAR" ? 0 : 1)];
            }
            continue;
        }
        if (keyword == "END") { parRows = nullptr; tripleRows = nullptr; continue; }
        istringstream row(line);
        if (parRows) {
            double distance, value;
            if (!(row >> distance >> value)) return fail("SKIPPAR row: <distance> <fF/um>");
            parRows->push_back({distance, value});
            tables.reach = max(tables.reach, distance);
        } else if (tripleRows) {
            array<double, 3> values;
            if (!(row >> values[0] >> values[1] >> values[2])) return fail("expected three numbers");
            tripleRows->push_back(values);
        } else return fail("row outside a block");
    }
    for (auto& pairTables : tables.parallel) for (auto& widthRows : pairTables.second) sort(widthRows.second.begin(), widthRows.second.end());
    tables.loaded = true;
    printf("Skip-layer table %s: %zu layer pairs with parallel runs, %zu with crossings; reach %.2f um\n",
           path.c_str(), tables.parallel.size(), tables.crossing.size(), tables.reach);
    return true;
}

// fF/um of a parallel run at centre distance D, interpolated in log(width) over the table's widths (nearest two of
// each wire), D linear; 0 past the last row.
inline double skipParallelPerUm(const SkipLayerTables& tables, int lo, int hi, double wa, double wb, double distance) {
    auto found = tables.parallel.find({lo, hi});
    if (found == tables.parallel.end()) return 0;
    double best = 0, bestWeight = 0;
    // inverse-distance weighting in log(width) over the table widths (4 points: a small, smooth blend)
    for (auto& entry : found->second) {
        const auto& rows = entry.second;
        if (rows.empty() || distance > rows.back().first + 1e-9) continue;
        double gap = fabs(log(wa / entry.first.first)) + fabs(log(wb / entry.first.second));
        double weight = 1.0 / (gap + 1e-6);
        weight *= weight;
        best += weight * tableAt(rows, distance);
        bestWeight += weight;
    }
    return bestWeight > 0 ? best / bestWeight : 0;
}

inline double skipCrossingFF(const SkipLayerTables& tables, int lo, int hi, double wa, double wb) {
    auto found = tables.crossing.find({lo, hi});
    if (found == tables.crossing.end() || found->second.empty()) return 0;
    double best = 0, bestWeight = 0;
    for (auto& row : found->second) {
        double gap = fabs(log(wa / row[0])) + fabs(log(wb / row[1]));
        double weight = 1.0 / (gap + 1e-6);
        weight *= weight;
        best += weight * row[2];
        bestWeight += weight;
    }
    return best / bestWeight;
}

// Neighbour factor: the table rows (gap, D, factor) at the nearest D, interpolated in gap; no neighbour within the
// last gap row x 2 -> 1; between the last row and twice it, blended to 1.
inline double skipPsi(const SkipLayerTables& tables, int lo, int hi, int wire, int kind, double gap, double distance) {
    auto found = tables.psi.find(make_tuple(lo, hi, wire, kind));
    if (found == tables.psi.end() || found->second.empty() || gap < 0) return 1.0;
    // rows at the D nearest the pair's
    double nearestD = 1e300;
    for (auto& row : found->second) if (fabs(row[1] - distance) < fabs(nearestD - distance)) nearestD = row[1];
    vector<pair<double, double>> rows;
    for (auto& row : found->second) if (fabs(row[1] - nearestD) < 1e-9) rows.push_back({row[0], row[2]});
    sort(rows.begin(), rows.end());
    double lastGap = rows.back().first;
    if (gap >= 2 * lastGap) return 1.0;
    if (gap > lastGap) return rows.back().second + (gap - lastGap) / lastGap * (1.0 - rows.back().second);
    return tableAt(rows, gap);
}

// The nearest same-layer metal beside a wire (across its direction), within [from, to] along it; -1 if none within reach.
inline double nearestBeside(const vector<Shape>& shapes, const ShapeFinder& findNearby, const Shape& wire, double from, double to, double reach, int skip = -1) {
    bool horizontal = wire.direction == 'H';
    Rect region = horizontal ? Rect{from, wire.box.yMin - reach, to, wire.box.yMax + reach} : Rect{wire.box.xMin - reach, from, wire.box.xMax + reach, to};
    double best = -1;
    findNearby(wire.layer, region, [&](int shapeId) {
        if (shapeId == wire.id || shapeId == skip) return;
        const Rect& box = shapes[shapeId].box;
        double gap = horizontal ? max(box.yMin - wire.box.yMax, wire.box.yMin - box.yMax) : max(box.xMin - wire.box.xMax, wire.box.xMin - box.xMax);
        if (gap < -GEOM_EPS) return;   // overlapping / same track (a continuation of the wire)
        gap = max(gap, 0.0);
        if (gap <= reach && (best < 0 || gap < best)) best = gap;
    });
    return best;
}

// Share of a region with no metal on the layers strictly between lo and hi (sampled on a small grid).
inline double emptyBetween(const vector<Shape>& shapes, const ShapeFinder& findNearby, int lo, int hi, const Rect& region) {
    const int NX = 8, NY = 4;
    bool horizontal = (region.xMax - region.xMin) >= (region.yMax - region.yMin);
    int nAlong = NX, nAcross = NY, empty = 0;
    for (int i = 0; i < nAlong; ++i)
        for (int j = 0; j < nAcross; ++j) {
            double u = (i + 0.5) / nAlong, v = (j + 0.5) / nAcross;
            double x = region.xMin + (horizontal ? u : v) * (region.xMax - region.xMin), y = region.yMin + (horizontal ? v : u) * (region.yMax - region.yMin);
            bool covered = false;
            for (int layer = lo + 1; layer < hi && !covered; ++layer) covered = metalAt(findNearby, shapes, layer, x, y);
            empty += !covered;
        }
    return (double)empty / (nAlong * nAcross);
}

// Coupling of a wire pair 2-3 layers apart; fills the geometry the RC network needs (slab = where the caps go).
inline double skipLayerCoupling(const Tech& tech, const vector<Shape>& shapes, const ShapeFinder& findNearby, const Shape& first,
                                const Shape& second, PairGeometry* geomOut) {
    const Shape& lower = first.layer < second.layer ? first : second;
    const Shape& upper = first.layer < second.layer ? second : first;
    int lo = lower.layer, hi = upper.layer;
    if (!skipLayerTables.hasPair(lo, hi)) return 0;
    if (lower.isVia || upper.isVia || lower.direction == 'N' || upper.direction == 'N') return 0;   // wires only
    if (lower.insideOwnWire || upper.insideOwnWire) return 0;
    PairGeometry geom;
    geom.facingAxis = 'z';
    geom.interlayerKind = 'S';
    geom.gap = tech.layers[hi].zBottom - (tech.layers[lo].zBottom + tech.layers[lo].thickness);
    double value = 0;
    const double NEIGHBOUR_REACH = 2.0;
    if (lower.direction == upper.direction) {
        bool horizontal = lower.direction == 'H';
        double runFrom = horizontal ? max(lower.box.xMin, upper.box.xMin) : max(lower.box.yMin, upper.box.yMin);
        double runTo = horizontal ? min(lower.box.xMax, upper.box.xMax) : min(lower.box.yMax, upper.box.yMax);
        if (runTo - runFrom <= GEOM_EPS) return 0;
        double wa = horizontal ? lower.box.yMax - lower.box.yMin : lower.box.xMax - lower.box.xMin;
        double wb = horizontal ? upper.box.yMax - upper.box.yMin : upper.box.xMax - upper.box.xMin;
        double centreA = horizontal ? 0.5 * (lower.box.yMin + lower.box.yMax) : 0.5 * (lower.box.xMin + lower.box.xMax);
        double centreB = horizontal ? 0.5 * (upper.box.yMin + upper.box.yMax) : 0.5 * (upper.box.xMin + upper.box.xMax);
        double distance = fabs(centreA - centreB);
        double perUm = skipParallelPerUm(skipLayerTables, lo, hi, wa, wb, distance);
        if (perUm <= 0) return 0;
        double acrossLow = min(centreA - wa / 2, centreB - wb / 2), acrossHigh = max(centreA + wa / 2, centreB + wb / 2);
        Rect region = horizontal ? Rect{runFrom, acrossLow, runTo, acrossHigh} : Rect{acrossLow, runFrom, acrossHigh, runTo};
        double empty = emptyBetween(shapes, findNearby, lo, hi, region);
        if (empty <= 0) return 0;
        double psiA = skipPsi(skipLayerTables, lo, hi, 0, 0, nearestBeside(shapes, findNearby, lower, runFrom, runTo, NEIGHBOUR_REACH), distance);
        double psiB = skipPsi(skipLayerTables, lo, hi, 1, 0, nearestBeside(shapes, findNearby, upper, runFrom, runTo, NEIGHBOUR_REACH), distance);
        value = perUm * (runTo - runFrom) * psiA * psiB * empty;
        geom.slabXMin = region.xMin; geom.slabXMax = region.xMax; geom.slabYMin = region.yMin; geom.slabYMax = region.yMax;
        geom.runLengthOrArea = runTo - runFrom;
        if (value > 0) { ++skipLayerStats.parallel; skipLayerStats.parallelFF += value; }
    } else {
        double x1 = max(lower.box.xMin, upper.box.xMin), x2 = min(lower.box.xMax, upper.box.xMax);
        double y1 = max(lower.box.yMin, upper.box.yMin), y2 = min(lower.box.yMax, upper.box.yMax);
        if (x2 - x1 <= GEOM_EPS || y2 - y1 <= GEOM_EPS) return 0;   // crossings only (no near misses)
        double wa = lower.direction == 'H' ? lower.box.yMax - lower.box.yMin : lower.box.xMax - lower.box.xMin;
        double wb = upper.direction == 'H' ? upper.box.yMax - upper.box.yMin : upper.box.xMax - upper.box.xMin;
        double grow = 0.5 * geom.gap;
        Rect region{x1 - grow, y1 - grow, x2 + grow, y2 + grow};
        double empty = emptyBetween(shapes, findNearby, lo, hi, region);
        if (empty <= 0) return 0;
        bool lowerH = lower.direction == 'H';
        double psiA = skipPsi(skipLayerTables, lo, hi, 0, 1, nearestBeside(shapes, findNearby, lower, lowerH ? x1 - grow : y1 - grow, lowerH ? x2 + grow : y2 + grow, NEIGHBOUR_REACH), 0);
        double psiB = skipPsi(skipLayerTables, lo, hi, 1, 1, nearestBeside(shapes, findNearby, upper, lowerH ? y1 - grow : x1 - grow, lowerH ? y2 + grow : x2 + grow, NEIGHBOUR_REACH), 0);
        value = skipCrossingFF(skipLayerTables, lo, hi, wa, wb) * psiA * psiB * empty;
        geom.slabXMin = x1; geom.slabXMax = x2; geom.slabYMin = y1; geom.slabYMax = y2;
        geom.runLengthOrArea = (x2 - x1) * (y2 - y1);
        if (value > 0) { ++skipLayerStats.crossings; skipLayerStats.crossingFF += value; }
    }
    if (geomOut) *geomOut = geom;
    return value;
}