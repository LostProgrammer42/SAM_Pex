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
//           the stopping wire's own net after a break; not the wire that goes on, unless SAMELAYER_END_FACING is ON
//           and its net's metal crosses in front of the stopping wire): D = distance / minimum spacing
//   far:    the stopping wire's neighbour on its FAR side (away from the other wire), next to the end
//           (along the run within one minimum spacing of it): G = gap / minimum spacing; both stop: the closer of
//           the two wires' far-side neighbours
// Only the STRONGER of the two counts (they take largely the same field; end_combo_study.py measured both together:
// stronger-only met1 median +2.4% / -3.7% of the total, stacking them -10%):
//   one wire goes on: end *= min(ratio_inline(D), ratio_far(G));   both stop: end += min(delta_inline(D), delta_far(G))
// Tables ENDINLINE / ENDFAR in the same file (written by end_combo_study.py --write).  Nothing found within twice
// the last table row -> neutral.  Metal planes above / below are NOT in v2 (planned with CAP_ENV ON).
#pragma once

struct EndTableBlock {
    double spacing = 0;
    vector<double> runLengths, overhangs;
    vector<vector<double>> values;   // v[o][r]
};
struct EndEnvTableBlock {             // ENDINLINE / ENDFAR: one layer, spacing and type
    double spacing = 0, minSpacing = 0;
    vector<double> runLengths, distances;          // K = D (inline distance) or G (far-side gap), in multiples of the min spacing
    vector<vector<double>> values;     // v[k][r]
};
struct StretchEndTables {
    bool loaded = false;
    vector<vector<EndTableBlock>> byLayer;   // per layer, sorted by spacing
    // v2 surroundings: [layer][0 = ON (ratio), 1 = STOP (delta)], sorted by spacing
    vector<array<vector<EndEnvTableBlock>, 2>> inlineByLayer, farByLayer;
    bool hasSurroundings = false;
    vector<double> minSpacingByLayer;               // per layer, from the ENDINLINE / ENDFAR blocks (0 = none)
};
StretchEndTables stretchEndTables;

struct StretchEndStats {
    long pairCount = 0, endsBothStop = 0, endsOneGoesOn = 0, skippedBothGoOn = 0, skippedBlocked = 0, clamped = 0;
    double addedFF = 0, removedFF = 0;
    long inlineFound = 0, farFound = 0;     // v2: ends with metal found past the end / on the far side
    double aloneFF = 0;                 // v2: what the ends would have added without the surroundings
};
StretchEndStats stretchEndStats;

inline bool loadStretchEndTable(const string& path, const vector<Layer>& layers, StretchEndTables& tables) {
    ifstream file(path);
    if (!file) { fprintf(stderr, "error: cannot open end table '%s'\n", path.c_str()); return false; }
    tables.byLayer.assign(layers.size(), {});
    tables.inlineByLayer.assign(layers.size(), {});
    tables.farByLayer.assign(layers.size(), {});
    tables.minSpacingByLayer.assign(layers.size(), 0.0);
    string line;
    int lineNumber = 0, layerIdx = -1;
    EndTableBlock block;
    bool blockOpen = false;
    EndEnvTableBlock envBlock;
    int envBlockKind = 0, envType = 0;           // eopen: 0 none, 1 ENDINLINE, 2 ENDFAR
    string rowTag;
    auto fail = [&](const string& reason) {
        fprintf(stderr, "error: %s:%d: %s\n", path.c_str(), lineNumber, reason.c_str());
        return false;
    };
    while (getline(file, line)) {
        ++lineNumber;
        size_t commentStart = line.find('#');
        if (commentStart != string::npos) line = line.substr(0, commentStart);
        istringstream lineStream(line);
        string keyword;
        if (!(lineStream >> keyword)) continue;
        if (keyword == "ENDINLINE" || keyword == "ENDFAR") {
            if (blockOpen || envBlockKind) return fail(keyword + " inside another block (missing END)");
            string layerName, spacingKeyword, minspKeyword, typeKeyword, typeValue;
            double spacingValue, minspValue;
            if (!(lineStream >> layerName >> spacingKeyword >> spacingValue >> minspKeyword >> minspValue >> typeKeyword >> typeValue) || spacingKeyword != "SPACING" || minspKeyword != "MINSP" || typeKeyword != "TYPE" ||
                (typeValue != "ON" && typeValue != "STOP"))
                return fail("expected: " + keyword + " <layer> SPACING <um> MINSP <um> TYPE ON|STOP");
            layerIdx = -1;
            for (size_t idx = 0; idx < layers.size(); ++idx) if (layers[idx].name == layerName) layerIdx = (int)idx;
            envBlock = EndEnvTableBlock();
            envBlock.spacing = spacingValue; envBlock.minSpacing = minspValue;
            envBlockKind = keyword == "ENDINLINE" ? 1 : 2;
            envType = typeValue == "ON" ? 0 : 1;
            rowTag = envBlockKind == 1 ? "D" : "G";
            continue;
        }
        if (envBlockKind) {
            if (keyword == "R") {
                double runLength;
                while (lineStream >> runLength) envBlock.runLengths.push_back(runLength);
                if (envBlock.runLengths.empty()) return fail("R row with no values");
            } else if (keyword == rowTag) {
                if (envBlock.runLengths.empty()) return fail(rowTag + " row before the R row");
                double distance, value;
                if (!(lineStream >> distance)) return fail(rowTag + " row without its value");
                if (!envBlock.distances.empty() && distance <= envBlock.distances.back()) return fail(rowTag + " rows must increase");
                vector<double> row;
                while (lineStream >> value) row.push_back(value);
                if (row.size() != envBlock.runLengths.size()) return fail(rowTag + " row has a different number of values than R");
                envBlock.distances.push_back(distance);
                envBlock.values.push_back(row);
            } else if (keyword == "END") {
                if (envBlock.distances.empty()) return fail("block without " + rowTag + " rows");
                if (layerIdx >= 0) {
                    (envBlockKind == 1 ? tables.inlineByLayer : tables.farByLayer)[layerIdx][envType].push_back(envBlock);
                    tables.minSpacingByLayer[layerIdx] = envBlock.minSpacing;
                    tables.hasSurroundings = true;
                }
                envBlockKind = 0;
            } else {
                return fail("unknown keyword '" + keyword + "' inside an ENDINLINE / ENDFAR block");
            }
            continue;
        }
        if (keyword == "ENDTABLE") {
            if (blockOpen) return fail("ENDTABLE inside an ENDTABLE (missing END)");
            string layerName, spacingKeyword;
            double spacingValue;
            if (!(lineStream >> layerName >> spacingKeyword >> spacingValue) || spacingKeyword != "SPACING") return fail("expected: ENDTABLE <layer> SPACING <um>");
            layerIdx = -1;
            for (size_t idx = 0; idx < layers.size(); ++idx) if (layers[idx].name == layerName) layerIdx = (int)idx;
            block = EndTableBlock();
            block.spacing = spacingValue;
            blockOpen = true;
        } else if (keyword == "R") {
            if (!blockOpen) return fail("R outside an ENDTABLE");
            double runLength;
            while (lineStream >> runLength) block.runLengths.push_back(runLength);
            if (block.runLengths.empty()) return fail("R row with no values");
            for (size_t idx = 1; idx < block.runLengths.size(); ++idx) if (block.runLengths[idx] <= block.runLengths[idx - 1]) return fail("R values must increase");
        } else if (keyword == "O") {
            if (!blockOpen || block.runLengths.empty()) return fail("O row before the R row");
            double overhang;
            if (!(lineStream >> overhang)) return fail("O row without its O value");
            if (!block.overhangs.empty() && overhang <= block.overhangs.back()) return fail("O rows must increase");
            vector<double> row;
            double value;
            while (lineStream >> value) row.push_back(value);
            if (row.size() != block.runLengths.size()) return fail("O row has a different number of values than R");
            block.overhangs.push_back(overhang);
            block.values.push_back(row);
        } else if (keyword == "END") {
            if (!blockOpen) return fail("END without ENDTABLE");
            if (block.overhangs.empty()) return fail("ENDTABLE without O rows");
            if (block.overhangs[0] != 0) return fail("the first O row must be O 0 (both wires stop)");
            if (layerIdx >= 0) tables.byLayer[layerIdx].push_back(block);   // layers not in the tech file are ignored
            blockOpen = false;
        } else {
            return fail("unknown keyword '" + keyword + "'");
        }
    }
    if (blockOpen || envBlockKind) return fail("missing END at the end of the file");
    for (auto& blocks : tables.byLayer)
        sort(blocks.begin(), blocks.end(), [](const EndTableBlock& left, const EndTableBlock& right) { return left.spacing < right.spacing; });
    auto bySpacing = [](const EndEnvTableBlock& left, const EndEnvTableBlock& right) { return left.spacing < right.spacing; };
    for (auto& layerBlocks : tables.inlineByLayer) for (auto& blocksOfType : layerBlocks) sort(blocksOfType.begin(), blocksOfType.end(), bySpacing);
    for (auto& layerBlocks : tables.farByLayer) for (auto& blocksOfType : layerBlocks) sort(blocksOfType.begin(), blocksOfType.end(), bySpacing);
    tables.loaded = true;
    return true;
}

// linear interpolation position of x in sorted xs: index i and weight w (value = (1-w)*v[i] + w*v[i+1]); clamped
inline void bracketIndex(const vector<double>& sortedValues, double value, size_t& idx, double& weight) {
    if (sortedValues.size() == 1 || value <= sortedValues.front()) { idx = 0; weight = 0; return; }
    if (value >= sortedValues.back()) { idx = sortedValues.size() - 2; weight = 1; return; }
    idx = 0;
    while (idx + 2 < sortedValues.size() && value > sortedValues[idx + 1]) ++idx;
    weight = (value - sortedValues[idx]) / (sortedValues[idx + 1] - sortedValues[idx]);
}

inline double endBlockValue(const EndTableBlock& block, double overhang, double runLength) {
    size_t overhangIdx, runIdx;
    double overhangWeight, runWeight;
    bracketIndex(block.overhangs, overhang, overhangIdx, overhangWeight);
    bracketIndex(block.runLengths, runLength, runIdx, runWeight);
    auto cell = [&](size_t oi, size_t ri) {
        return block.values[min(oi, block.overhangs.size() - 1)][min(ri, block.runLengths.size() - 1)];
    };
    double lowOverhangValue = (1 - runWeight) * cell(overhangIdx, runIdx) + runWeight * cell(overhangIdx, runIdx + 1);
    if (block.overhangs.size() == 1) return lowOverhangValue;
    double highOverhangValue = (1 - runWeight) * cell(overhangIdx + 1, runIdx) + runWeight * cell(overhangIdx + 1, runIdx + 1);
    return (1 - overhangWeight) * lowOverhangValue + overhangWeight * highOverhangValue;
}

// e in um of equivalent run; 0 if the layer has no table
inline double stretchEndLookup(const StretchEndTables& tables, int layer, double spacing, double overhang, double runLength) {
    if (layer < 0 || layer >= (int)tables.byLayer.size()) return 0;
    const vector<EndTableBlock>& blocks = tables.byLayer[layer];
    if (blocks.empty()) return 0;
    if (blocks.size() == 1 || spacing <= blocks.front().spacing) return endBlockValue(blocks.front(), overhang, runLength);
    if (spacing >= blocks.back().spacing) return endBlockValue(blocks.back(), overhang, runLength);
    size_t idx = 0;
    while (idx + 2 < blocks.size() && spacing > blocks[idx + 1].spacing) ++idx;
    double weight = (spacing - blocks[idx].spacing) / (blocks[idx + 1].spacing - blocks[idx].spacing);
    return (1 - weight) * endBlockValue(blocks[idx], overhang, runLength) + weight * endBlockValue(blocks[idx + 1], overhang, runLength);
}

// How far wire w's net goes on past `start` along the run axis (alongY: the run is along y), direction sign,
// following the net's shapes on w's layer along w's centre line (the line across the gap stays at w's centre).
inline double followNetPast(const vector<Shape>& shapes, const ShapeFinder& findNearby, const Shape& wire, bool runAlongY,
                        double start, int direction, double maxLength) {
    double centreLine = runAlongY ? 0.5 * (wire.box.xMin + wire.box.xMax) : 0.5 * (wire.box.yMin + wire.box.yMax);
    double reachedEnd = start;
    for (int step = 0; step < 1000 && fabs(reachedEnd - start) < maxLength; ++step) {
        double probe = reachedEnd + direction * 1e-4;
        double probeX = runAlongY ? centreLine : probe, probeY = runAlongY ? probe : centreLine;
        double furthest = reachedEnd;
        bool found = false;
        findNearby(wire.layer, Rect{probeX - 1e-6, probeY - 1e-6, probeX + 1e-6, probeY + 1e-6}, [&](int shapeId) {
            const Shape& shape = shapes[shapeId];
            if (shape.net != wire.net) return;
            const Rect& box = shape.box;
            if (!(box.xMin <= probeX + 1e-9 && box.xMax >= probeX - 1e-9 && box.yMin <= probeY + 1e-9 && box.yMax >= probeY - 1e-9)) return;
            double farEnd = runAlongY ? (direction > 0 ? box.yMax : box.yMin) : (direction > 0 ? box.xMax : box.xMin);
            if (direction * (farEnd - furthest) > 0) { furthest = farEnd; found = true; }
        });
        if (!found || direction * (furthest - reachedEnd) <= 1e-9) break;
        reachedEnd = furthest;
    }
    return min(maxLength, max(0.0, direction * (reachedEnd - start)));
}

// v2 factor at multiple k of the min spacing (stretch length r) for one block: linear in k and r; below the first
// row the first row; past the last row linearly to neutral at twice the last row, then neutral
inline double surroundingsBlockValue(const EndEnvTableBlock& block, double distance, double runLength, double neutral) {
    size_t runIdx; double runWeight;
    bracketIndex(block.runLengths, runLength, runIdx, runWeight);
    auto rowValue = [&](size_t rowIdx) {
        const vector<double>& row = block.values[rowIdx];
        return block.runLengths.size() == 1 ? row[0] : (1 - runWeight) * row[runIdx] + runWeight * row[min(runIdx + 1, row.size() - 1)];
    };
    double maxDistance = block.distances.back();
    if (distance >= maxDistance) {
        double fade = min(1.0, (distance - maxDistance) / maxDistance);
        return (1 - fade) * rowValue(block.distances.size() - 1) + fade * neutral;
    }
    size_t distIdx; double distWeight;
    bracketIndex(block.distances, distance, distIdx, distWeight);
    if (block.distances.size() == 1) return rowValue(0);
    return (1 - distWeight) * rowValue(distIdx) + distWeight * rowValue(distIdx + 1);
}
inline double surroundingsLookup(const vector<EndEnvTableBlock>& blocks, double spacing, double distance, double runLength, double neutral) {
    if (blocks.empty()) return neutral;
    if (blocks.size() == 1 || spacing <= blocks.front().spacing) return surroundingsBlockValue(blocks.front(), distance, runLength, neutral);
    if (spacing >= blocks.back().spacing) return surroundingsBlockValue(blocks.back(), distance, runLength, neutral);
    size_t idx = 0;
    while (idx + 2 < blocks.size() && spacing > blocks[idx + 1].spacing) ++idx;
    double weight = (spacing - blocks[idx].spacing) / (blocks[idx + 1].spacing - blocks[idx].spacing);
    return (1 - weight) * surroundingsBlockValue(blocks[idx], distance, runLength, neutral) + weight * surroundingsBlockValue(blocks[idx + 1], distance, runLength, neutral);
}

// v2: nearest same-layer metal past a stretch end (along the run, from `at`, direction sgn) inside the across-band
// [c1, c2]; skips the two shapes, and the continuing wire's own net inside its own band.  -1 = none within reach.
inline double inlineDistancePastEnd(const vector<Shape>& shapes, const ShapeFinder& findNearby, const Shape& shapeA, const Shape& shapeB,
                            bool runAlongY, double endAt, int direction, double bandLow, double bandHigh, double reach,
                            const Shape* wireGoingOn, bool facingOn = false) {
    const double tol = 1e-6;
    double searchStart = direction > 0 ? endAt : endAt - reach, searchEnd = direction > 0 ? endAt + reach : endAt;
    Rect searchBox = runAlongY ? Rect{bandLow + tol, searchStart, bandHigh - tol, searchEnd} : Rect{searchStart, bandLow + tol, searchEnd, bandHigh - tol};
    double nearest = -1;
    findNearby(shapeA.layer, searchBox, [&](int shapeId) {
        if (shapeId == shapeA.id || shapeId == shapeB.id) return;
        const Shape& other = shapes[shapeId];
        const Rect& box = other.box;
        double acrossLow = runAlongY ? box.xMin : box.yMin, acrossHigh = runAlongY ? box.xMax : box.yMax;      // across
        double alongLow = runAlongY ? box.yMin : box.xMin, alongHigh = runAlongY ? box.yMax : box.xMax;      // along the run
        if (acrossHigh <= bandLow + tol || acrossLow >= bandHigh - tol) return;
        if (direction > 0 ? (alongHigh <= endAt + tol || alongLow >= searchEnd) : (alongLow >= endAt - tol || alongHigh <= searchStart)) return;
        if (wireGoingOn && other.net == wireGoingOn->net) {
            double goingOnLow = runAlongY ? wireGoingOn->box.xMin : wireGoingOn->box.yMin, goingOnHigh = runAlongY ? wireGoingOn->box.xMax : wireGoingOn->box.yMax;
            if (acrossLow < goingOnHigh - tol && acrossHigh > goingOnLow + tol) {                                // the wire that goes on
                // SAMELAYER_END_FACING: its metal still counts when it also crosses in front of the wire that stops (the
                // trunk of a comb: the fingers' own net closes off the space past the other net's fingertips)
                const Shape& stops = wireGoingOn == &shapeA ? shapeB : shapeA;
                double stopsLow = runAlongY ? stops.box.xMin : stops.box.yMin, stopsHigh = runAlongY ? stops.box.xMax : stops.box.yMax;
                if (!facingOn || acrossLow >= stopsHigh - tol || acrossHigh <= stopsLow + tol) return;
            }
        }
        double distance = direction > 0 ? max(0.0, alongLow - endAt) : max(0.0, endAt - alongHigh);
        if (nearest < 0 || distance < nearest) nearest = distance;
    });
    return nearest;
}

// v2: gap from wire W's outer edge (the side away from `other`) to the nearest same-layer shape beside it near the
// end (along the run within +-win of `at`).  -1 = none within reach.
inline double farSideGap(const vector<Shape>& shapes, const ShapeFinder& findNearby, const Shape& wire, const Shape& other,
                        bool runAlongY, double endAt, double window, double reach) {
    const double tol = 1e-6;
    double wireLow = runAlongY ? wire.box.xMin : wire.box.yMin, wireHigh = runAlongY ? wire.box.xMax : wire.box.yMax;
    double otherLow = runAlongY ? other.box.xMin : other.box.yMin;
    bool farSideIsHigh = otherLow < wireLow;                                   // other wire on the low side -> far side is high
    double bandLow = farSideIsHigh ? wireHigh : wireLow - reach, bandHigh = farSideIsHigh ? wireHigh + reach : wireLow;
    Rect searchBox = runAlongY ? Rect{bandLow, endAt - window, bandHigh, endAt + window} : Rect{endAt - window, bandLow, endAt + window, bandHigh};
    double nearest = -1;
    findNearby(wire.layer, searchBox, [&](int shapeId) {
        if (shapeId == wire.id || shapeId == other.id) return;
        const Shape& shape = shapes[shapeId];
        if (shape.net == wire.net) return;
        const Rect& box = shape.box;
        double acrossLow = runAlongY ? box.xMin : box.yMin, acrossHigh = runAlongY ? box.xMax : box.yMax;
        double alongLow = runAlongY ? box.yMin : box.xMin, alongHigh = runAlongY ? box.yMax : box.xMax;
        if (alongHigh <= endAt - window + tol || alongLow >= endAt + window - tol) return;
        double gap = farSideIsHigh ? acrossLow - wireHigh : wireLow - acrossHigh;
        if (gap < -tol || gap > reach) return;
        gap = max(0.0, gap);
        if (nearest < 0 || gap < nearest) nearest = gap;
    });
    return nearest;
}

// The end amounts of one same-layer facing pair (after slab blocking).  Adds them to c.side and to the RC pieces
// at the two ends.  perUm: the pair's per-um value (raw side / run).
inline void addStretchEnds(const vector<Shape>& shapes, const ShapeFinder& findNearby, const Shape& shapeA, const Shape& shapeB,
                           PairGeometry& geom, Coupling& coupling, double perUm, bool surroundingsOn = false,
                           const double* perUmAtEnd = nullptr, bool facingOn = false, const double* planeFactorAtEnd = nullptr) {   // CAP_ENV ON: per-um value at each end
    if (!stretchEndTables.loaded || geom.clearIntervals.empty() || perUm <= 0) return;
    // past the end table's widest spacing (a far row, HALO <layer> beyond it): the far rows' RUNFACTOR covers the ends
    if (shapeA.layer < (int)stretchEndTables.byLayer.size() && !stretchEndTables.byLayer[shapeA.layer].empty() &&
        geom.gap > stretchEndTables.byLayer[shapeA.layer].back().spacing * (1 + 1e-9)) return;
    bool runAlongY = (geom.facingAxis == 'x');                         // gap in x -> the walls run along y
    double runStart = runAlongY ? geom.slabYMin : geom.slabXMin, runEnd = runAlongY ? geom.slabYMax : geom.slabXMax;
    const double MAX_FOLLOW = 4.0, GOES_ON_MIN = 1e-3;
    double goesOnA[2], goesOnB[2];
    for (int endIdx = 0; endIdx < 2; ++endIdx) {
        int direction = endIdx == 0 ? -1 : +1;
        double endAt = endIdx == 0 ? runStart : runEnd;
        goesOnA[endIdx] = followNetPast(shapes, findNearby, shapeA, runAlongY, endAt, direction, MAX_FOLLOW);
        goesOnB[endIdx] = followNetPast(shapes, findNearby, shapeB, runAlongY, endAt, direction, MAX_FOLLOW);
    }
    double runLength = runEnd - runStart;
    for (int endIdx = 0; endIdx < 2; ++endIdx)
        if (goesOnA[endIdx] > GOES_ON_MIN && goesOnB[endIdx] > GOES_ON_MIN) runLength += min(goesOnA[endIdx], goesOnB[endIdx]);
    ++stretchEndStats.pairCount;
    double added[2] = {0, 0};
    for (int endIdx = 0; endIdx < 2; ++endIdx) {
        bool endIsClear = endIdx == 0 ? geom.clearIntervals.front().first <= runStart + GEOM_EPS : geom.clearIntervals.back().second >= runEnd - GEOM_EPS;
        bool aGoesOn = goesOnA[endIdx] > GOES_ON_MIN, bGoesOn = goesOnB[endIdx] > GOES_ON_MIN;
        if (aGoesOn && bGoesOn) { ++stretchEndStats.skippedBothGoOn; continue; }
        if (!endIsClear) { ++stretchEndStats.skippedBlocked; continue; }
        double overhang = aGoesOn ? goesOnA[endIdx] : (bGoesOn ? goesOnB[endIdx] : 0.0);
        if (overhang > 0) ++stretchEndStats.endsOneGoesOn; else ++stretchEndStats.endsBothStop;
        double equivRun = stretchEndLookup(stretchEndTables, shapeA.layer, geom.gap, overhang, runLength);      // um equivalent, two wires alone
        if (surroundingsOn && stretchEndTables.hasSurroundings && stretchEndTables.minSpacingByLayer[shapeA.layer] > 0) {
            stretchEndStats.aloneFF += equivRun * perUm;
            double minSpacing = stretchEndTables.minSpacingByLayer[shapeA.layer];
            int endType = overhang > 0 ? 0 : 1;                             // 0 ON (ratio), 1 STOP (delta)
            double neutral = endType == 0 ? 1.0 : 0.0;
            double endAt = endIdx == 0 ? runStart : runEnd;
            int direction = endIdx == 0 ? -1 : +1;
            // across extents
            double acrossALow = runAlongY ? shapeA.box.xMin : shapeA.box.yMin, acrossAHigh = runAlongY ? shapeA.box.xMax : shapeA.box.yMax;
            double acrossBLow = runAlongY ? shapeB.box.xMin : shapeB.box.yMin, acrossBHigh = runAlongY ? shapeB.box.xMax : shapeB.box.yMax;
            double gapLow = min(acrossAHigh, acrossBHigh), gapHigh = max(acrossALow, acrossBLow);           // the gap between the walls
            const Shape* wireGoingOn = aGoesOn ? &shapeA : (bGoesOn ? &shapeB : nullptr);
            double bandLow, bandHigh;
            if (!wireGoingOn) { bandLow = min(acrossALow, acrossBLow); bandHigh = max(acrossAHigh, acrossBHigh); }
            else if (wireGoingOn == &shapeA) { bandLow = min(acrossBLow, gapLow); bandHigh = max(acrossBHigh, gapHigh); }
            else { bandLow = min(acrossALow, gapLow); bandHigh = max(acrossAHigh, gapHigh); }
            double maxInlineDist = 0, maxFarGap = 0;
            for (auto& block : stretchEndTables.inlineByLayer[shapeA.layer][endType]) maxInlineDist = max(maxInlineDist, block.distances.back());
            for (auto& block : stretchEndTables.farByLayer[shapeA.layer][endType]) maxFarGap = max(maxFarGap, block.distances.back());
            double inlineDist = inlineDistancePastEnd(shapes, findNearby, shapeA, shapeB, runAlongY, endAt, direction, bandLow, bandHigh, 2 * maxInlineDist * minSpacing, wireGoingOn, facingOn);
            double farGap = -1;
            if (wireGoingOn != &shapeB) farGap = farSideGap(shapes, findNearby, shapeB, shapeA, runAlongY, endAt, minSpacing, 2 * maxFarGap * minSpacing);
            if (wireGoingOn != &shapeA) {
                double farGapA = farSideGap(shapes, findNearby, shapeA, shapeB, runAlongY, endAt, minSpacing, 2 * maxFarGap * minSpacing);
                if (farGapA >= 0 && (farGap < 0 || farGapA < farGap)) farGap = farGapA;
            }
            double inlineFactor = inlineDist >= 0 ? surroundingsLookup(stretchEndTables.inlineByLayer[shapeA.layer][endType], geom.gap, inlineDist / minSpacing, runLength, neutral) : neutral;
            double farFactor = farGap >= 0 ? surroundingsLookup(stretchEndTables.farByLayer[shapeA.layer][endType], geom.gap, farGap / minSpacing, runLength, neutral) : neutral;
            if (inlineDist >= 0) ++stretchEndStats.inlineFound;
            if (farGap >= 0) ++stretchEndStats.farFound;
            equivRun = endType == 0 ? equivRun * min(min(inlineFactor, farFactor), planeFactorAtEnd && equivRun > 0 ? planeFactorAtEnd[endIdx] : 1.0) : equivRun + min(inlineFactor, farFactor);   // the stronger surroundings only
        }
        added[endIdx] = equivRun * (perUmAtEnd ? perUmAtEnd[endIdx] : perUm);
    }
    double totalAdded = added[0] + added[1];
    if (totalAdded < 0 && coupling.sidewallFF + totalAdded < 0.5 * coupling.sidewallFF) {          // never take away more than half of the stretch's value
        double scale = (-0.5 * coupling.sidewallFF) / totalAdded;
        added[0] *= scale; added[1] *= scale; totalAdded *= scale;
        ++stretchEndStats.clamped;
    }
    if (totalAdded == 0) return;
    coupling.sidewallFF += totalAdded;
    stretchEndStats.addedFF += max(0.0, added[0]) + max(0.0, added[1]);
    stretchEndStats.removedFF += min(0.0, added[0]) + min(0.0, added[1]);
    if (!geom.pieces.empty()) {
        // the RC network: an end that adds goes on the piece at that end; an end that takes away (both wires stop,
        // wide spacing) scales every piece down evenly, so no piece can go below zero
        auto firstPiece = min_element(geom.pieces.begin(), geom.pieces.end(), [](const SidewallPiece& left, const SidewallPiece& right) { return left.runStart < right.runStart; });
        auto lastPiece = max_element(geom.pieces.begin(), geom.pieces.end(), [](const SidewallPiece& left, const SidewallPiece& right) { return left.runEnd < right.runEnd; });
        if (added[0] > 0) firstPiece->capFF += added[0];
        if (added[1] > 0) lastPiece->capFF += added[1];
        double negative = min(0.0, added[0]) + min(0.0, added[1]);
        if (negative < 0) {
            double piecesSum = 0;
            for (auto& piece : geom.pieces) piecesSum += piece.capFF;
            double scale = piecesSum > 0 ? (piecesSum + negative) / piecesSum : 1.0;
            for (auto& piece : geom.pieces) piece.capFF *= scale;
        }
    }
}
