// Pex_Test.cpp -- the SAMPEX main program: reads a DEF and a tech file, extracts the coupling and ground
// capacitance, builds the RC network, checks everything against a brute-force run and writes the .sampex file.
// Unity build: compile ONLY this file.
//   g++ -O2 -std=c++17 Pex_Test.cpp -o pex
//   ./pex [design.def] [tech.cfg] [out.sampex] [options]
#include "Helpers.cpp"        // geometry, tech file, DEF parser
#include "Pair_Types.cpp"     // Coupling, PairGeometry, ShapePair, CouplingMap, ShapeFinder
#include "Quad_Trees.cpp"     // spatial index per layer
#include "Connectivity.cpp"   // which shapes of a net touch
#include "Merge.cpp"          // merge fragmented wires
#include "Interlayer.cpp"     // adjacent-layer coupling from the FastCap2 table
#include "GroundV3.cpp"       // ground (substrate) capacitance
#include "Ends.cpp"           // extra coupling at the ends of same-layer facing stretches
#include "Outer.cpp"          // same-layer pairs: metal on the wires' outer sides (SAMELAYER_OUTER)
#include "RCNet.cpp"          // resistor network with the coupling capacitors on it
#include "Spef.cpp"           // cell pins on the network, ground on the nodes, SPEF output

#include <chrono>
#include <functional>

// Coupling between two shapes. Symmetric. Zero for same-net pairs.
//  same layer     : C = eps * fringe * thickness * parallel_run / spacing   (spacing <= HALO)
//  adjacent layer : C = eps * overlap_area / vertical_gap
// Different-net shapes that touch/overlap on one layer (a short) are ignored.
inline Coupling basicPairCoupling(const Tech& tech, const Shape& shapeA, const Shape& shapeB, PairGeometry* geomOut = nullptr) {
    Coupling result;
    if (shapeA.net == shapeB.net) return result;
    if (shapeA.layer == shapeB.layer) {
        double gapX = max(shapeA.box.xMin, shapeB.box.xMin) - min(shapeA.box.xMax, shapeB.box.xMax);  // >0: gap in x, <0: overlap in x
        double gapY = max(shapeA.box.yMin, shapeB.box.yMin) - min(shapeA.box.yMax, shapeB.box.yMax);
        double spacing, parallelRun;
        bool gapInX;
        if (gapX > GEOM_EPS && gapY < -GEOM_EPS) {
            spacing = gapX;
            parallelRun = -gapY;
            gapInX = true;
        } else if (gapY > GEOM_EPS && gapX < -GEOM_EPS) {
            spacing = gapY;
            parallelRun = -gapX;
            gapInX = false;
        } else {
            return result;  // diagonal neighbours, touching, or overlapping
        }
        if (spacing > tech.haloFor(shapeA.layer)) return result;
        const Layer& layerInfo = tech.layers[shapeA.layer];
        double widthA = gapInX ? shapeA.box.xMax - shapeA.box.xMin : shapeA.box.yMax - shapeA.box.yMin;   // extent across the gap = width
        double widthB = gapInX ? shapeB.box.xMax - shapeB.box.xMin : shapeB.box.yMax - shapeB.box.yMin;
        if (tech.useCaptable)
            result.sidewallFF = parallelRun * sameLayerCouplingPerUm(tech, shapeA.layer, spacing, widthA, widthB)   // captable value is fF per um of run
                                * sameLayerRunFactor(tech, shapeA.layer, spacing, parallelRun, widthA, widthB);   // far rows: short-run factor (1 elsewhere)
        else
            result.sidewallFF = tech.permittivity() * tech.fringeFactor * layerInfo.thickness * parallelRun / spacing;
        if (geomOut) {
            if (gapInX) {  // slab spans the x gap, and the y overlap
                geomOut->slabXMin = min(shapeA.box.xMax, shapeB.box.xMax);
                geomOut->slabXMax = max(shapeA.box.xMin, shapeB.box.xMin);
                geomOut->slabYMin = max(shapeA.box.yMin, shapeB.box.yMin);
                geomOut->slabYMax = min(shapeA.box.yMax, shapeB.box.yMax);
            } else {
                geomOut->slabYMin = min(shapeA.box.yMax, shapeB.box.yMax);
                geomOut->slabYMax = max(shapeA.box.yMin, shapeB.box.yMin);
                geomOut->slabXMin = max(shapeA.box.xMin, shapeB.box.xMin);
                geomOut->slabXMax = min(shapeA.box.xMax, shapeB.box.xMax);
            }
            geomOut->slabZMin = layerInfo.zBottom;
            geomOut->slabZMax = layerInfo.zBottom + layerInfo.thickness;
            geomOut->gap = spacing;
            geomOut->runLengthOrArea = parallelRun;
            geomOut->facingAxis = gapInX ? 'x' : 'y';
            geomOut->widthA = widthA;
            geomOut->widthB = widthB;
        }
    } else if (abs(shapeA.layer - shapeB.layer) == 1) {
        double overlapX = min(shapeA.box.xMax, shapeB.box.xMax) - max(shapeA.box.xMin, shapeB.box.xMin);
        double overlapY = min(shapeA.box.yMax, shapeB.box.yMax) - max(shapeA.box.yMin, shapeB.box.yMin);
        if (overlapX > GEOM_EPS && overlapY > GEOM_EPS) {
            int lowerLayer = min(shapeA.layer, shapeB.layer);
            result.overlapFF = tech.permittivity() * overlapX * overlapY / tech.verticalGapAbove(lowerLayer);
            if (geomOut) {  // slab = overlap rectangle, between top of lower layer and bottom of upper layer
                geomOut->slabXMin = max(shapeA.box.xMin, shapeB.box.xMin);
                geomOut->slabXMax = min(shapeA.box.xMax, shapeB.box.xMax);
                geomOut->slabYMin = max(shapeA.box.yMin, shapeB.box.yMin);
                geomOut->slabYMax = min(shapeA.box.yMax, shapeB.box.yMax);
                geomOut->slabZMin = tech.layers[lowerLayer].zBottom + tech.layers[lowerLayer].thickness;
                geomOut->slabZMax = tech.layers[lowerLayer + 1].zBottom;
                geomOut->gap = tech.verticalGapAbove(lowerLayer);
                geomOut->runLengthOrArea = overlapX * overlapY;
                geomOut->facingAxis = 'z';
            }
        }
    }
    return result;
}

InterlayerTables interlayerTables;   // the inter-layer table (INTERLAYER ON)
GroundTables groundTables;    // the ground model (GROUND ON, GROUND_V3_FILE)
vector<double> groundPerNet;   // ground capacitance per net, fF (GROUND ON)

// Slab blocking. A same-layer shape sitting inside the slab between two facing walls (any net,
// including the plates' own nets) intercepts the field there. Its footprint along the run
// direction is removed from the parallel run, and C is scaled by the unblocked fraction.
// A fully covered run contributes nothing.
// blk (optional) receives, per blocker: {along lo, along hi, across lo, across hi}, clipped to the slab.
inline void applySlabBlocking(const vector<Shape>& shapes, const Shape& shapeA, const Shape& shapeB, PairGeometry& geom,
                           Coupling& coupling, vector<int>& blockerIds, const ShapeFinder& findNearby,
                           vector<array<double, 4>>* blockerBoxes = nullptr) {
    geom.clearRunLength = geom.runLengthOrArea;
    if (coupling.sidewallFF <= 0) return;  // only sidewall pairs: nothing sits between adjacent layers
    bool gapInX = (geom.facingAxis == 'x');
    double runStart = gapInX ? geom.slabYMin : geom.slabXMin, runEnd = gapInX ? geom.slabYMax : geom.slabXMax;  // run interval along the facing walls
    Rect slab{geom.slabXMin, geom.slabYMin, geom.slabXMax, geom.slabYMax};
    geom.clearIntervals.clear();
    vector<pair<double, double>> blockedIntervals;
    findNearby(shapeA.layer, slab, [&](int shapeId) {
        if (shapeId == shapeA.id || shapeId == shapeB.id) return;
        const Rect& box = shapes[shapeId].box;
        double overlapX = min(box.xMax, slab.xMax) - max(box.xMin, slab.xMin);
        double overlapY = min(box.yMax, slab.yMax) - max(box.yMin, slab.yMin);
        if (overlapX <= GEOM_EPS || overlapY <= GEOM_EPS) return;  // touching only, not inside the slab
        blockedIntervals.push_back(gapInX ? make_pair(max(box.yMin, runStart), min(box.yMax, runEnd)) : make_pair(max(box.xMin, runStart), min(box.xMax, runEnd)));
        if (blockerBoxes) {
            double acrossLow = gapInX ? max(box.xMin, slab.xMin) : max(box.yMin, slab.yMin), acrossHigh = gapInX ? min(box.xMax, slab.xMax) : min(box.yMax, slab.yMax);
            blockerBoxes->push_back({blockedIntervals.back().first, blockedIntervals.back().second, acrossLow, acrossHigh});
        }
        blockerIds.push_back(shapeId);
    });
    if (blockedIntervals.empty()) {
        geom.clearIntervals.push_back({runStart, runEnd});
        return;
    }
    sort(blockerIds.begin(), blockerIds.end());
    blockerIds.erase(unique(blockerIds.begin(), blockerIds.end()), blockerIds.end());
    sort(blockedIntervals.begin(), blockedIntervals.end());
    vector<pair<double, double>> mergedBlocked;  // union of blocker footprints
    for (auto& interval : blockedIntervals) {
        if (!mergedBlocked.empty() && interval.first <= mergedBlocked.back().second) mergedBlocked.back().second = max(mergedBlocked.back().second, interval.second);
        else mergedBlocked.push_back(interval);
    }
    double blockedLength = 0;
    for (auto& interval : mergedBlocked) blockedLength += interval.second - interval.first;
    double cursor = runStart;  // the clear intervals are what is left of [lo,hi]
    for (auto& interval : mergedBlocked) {
        if (interval.first > cursor + GEOM_EPS) geom.clearIntervals.push_back({cursor, interval.first});
        cursor = max(cursor, interval.second);
    }
    if (runEnd > cursor + GEOM_EPS) geom.clearIntervals.push_back({cursor, runEnd});
    double clearLength = (runEnd - runStart) - blockedLength;
    if (clearLength <= GEOM_EPS) {
        coupling.sidewallFF = 0;
        geom.clearRunLength = 0;
        geom.clearIntervals.clear();
    } else {
        coupling.sidewallFF *= clearLength / (runEnd - runStart);  // C is proportional to the run length
        geom.clearRunLength = clearLength;
    }
}

// Union area of rectangles clipped to `reg` (shapes on one layer can overlap: same-net fragments, repeated edges).
inline double unionAreaInside(const vector<Rect>& rects, const Rect& region) {
    vector<Rect> clipped;
    for (const Rect& rect : rects) {
        Rect clippedRect{max(rect.xMin, region.xMin), max(rect.yMin, region.yMin), min(rect.xMax, region.xMax), min(rect.yMax, region.yMax)};
        if (clippedRect.xMax - clippedRect.xMin > GEOM_EPS && clippedRect.yMax - clippedRect.yMin > GEOM_EPS) clipped.push_back(clippedRect);
    }
    if (clipped.empty()) return 0;
    vector<double> xEdges;
    for (const Rect& rect : clipped) { xEdges.push_back(rect.xMin); xEdges.push_back(rect.xMax); }
    sort(xEdges.begin(), xEdges.end());
    xEdges.erase(unique(xEdges.begin(), xEdges.end()), xEdges.end());
    double area = 0;
    for (size_t stripIdx = 0; stripIdx + 1 < xEdges.size(); ++stripIdx) {  // sweep: in each x strip, union of the y intervals
        double stripMidX = 0.5 * (xEdges[stripIdx] + xEdges[stripIdx + 1]);
        vector<pair<double, double>> yIntervals;
        for (const Rect& rect : clipped)
            if (rect.xMin <= stripMidX && stripMidX <= rect.xMax) yIntervals.push_back({rect.yMin, rect.yMax});
        sort(yIntervals.begin(), yIntervals.end());
        double coveredLength = 0, curLow = -1e300, curHigh = -1e300;
        for (auto& interval : yIntervals) {
            if (interval.first > curHigh) { if (curHigh > curLow) coveredLength += curHigh - curLow; curLow = interval.first; curHigh = interval.second; }
            else curHigh = max(curHigh, interval.second);
        }
        if (curHigh > curLow) coveredLength += curHigh - curLow;
        area += coveredLength * (xEdges[stripIdx + 1] - xEdges[stripIdx]);
    }
    return area;
}

// CAP_ENV ON: the sidewall C of a pair from the v1 captable (study_v1 rules).
//  1. split the run [lo, hi] wherever the set of blockers changes (blocker pieces)
//  2. split each piece into equal density windows no longer than DENSITY_WINDOW
//  3. per window: metal density of the nearest layer below / above over (window length) x (A's far edge .. B's far
//     edge) -> capEnvCouplingPerUm; if blocked: x capEnvBlockedFraction(span), span = blocker edge nearest A .. blocker edge
//     nearest B across the gap (PROVISIONAL "span rule": tested with two blockers 0.14 / 0.24 um apart only)
// Fills g.pieces (one per blocker piece) and returns the pair's total sidewall C.
inline double capEnvSidewall(const Tech& tech, const vector<Shape>& shapes, const Shape& shapeA, const Shape& shapeB, PairGeometry& geom,
                          const vector<array<double, 4>>& blockerBoxes, const ShapeFinder& findNearby) {
    bool gapInX = (geom.facingAxis == 'x');
    double runStart = gapInX ? geom.slabYMin : geom.slabXMin, runEnd = gapInX ? geom.slabYMax : geom.slabXMax;
    double acrossLow = gapInX ? min(shapeA.box.xMin, shapeB.box.xMin) : min(shapeA.box.yMin, shapeB.box.yMin);   // far edge of one wire
    double acrossHigh = gapInX ? max(shapeA.box.xMax, shapeB.box.xMax) : max(shapeA.box.yMax, shapeB.box.yMax);   // far edge of the other
    vector<double> cutPoints{runStart, runEnd};
    for (auto& blocker : blockerBoxes) { cutPoints.push_back(blocker[0]); cutPoints.push_back(blocker[1]); }
    sort(cutPoints.begin(), cutPoints.end());
    vector<double> points;
    for (double point : cutPoints)
        if (point >= runStart - GEOM_EPS && point <= runEnd + GEOM_EPS && (points.empty() || point > points.back() + GEOM_EPS)) points.push_back(min(max(point, runStart), runEnd));
    // elementary intervals -> pieces with a constant blocker set
    struct BlockerPiece { double start, end; vector<int> blockerSet; };
    vector<BlockerPiece> blockerPieces;
    for (size_t pointIdx = 0; pointIdx + 1 < points.size(); ++pointIdx) {
        double mid = 0.5 * (points[pointIdx] + points[pointIdx + 1]);
        vector<int> activeBlockers;
        for (size_t blockerIdx = 0; blockerIdx < blockerBoxes.size(); ++blockerIdx)
            if (blockerBoxes[blockerIdx][0] <= mid && mid <= blockerBoxes[blockerIdx][1]) activeBlockers.push_back((int)blockerIdx);
        if (!blockerPieces.empty() && blockerPieces.back().blockerSet == activeBlockers) blockerPieces.back().end = points[pointIdx + 1];
        else blockerPieces.push_back({points[pointIdx], points[pointIdx + 1], activeBlockers});
    }
    int layerIdx = shapeA.layer, layerCount = (int)tech.layers.size();
    auto metalDensity = [&](int otherLayer, double windowStart, double windowEnd) {
        if (otherLayer < 0 || otherLayer >= layerCount) return 0.0;
        Rect region = gapInX ? Rect{acrossLow, windowStart, acrossHigh, windowEnd} : Rect{windowStart, acrossLow, windowEnd, acrossHigh};
        vector<Rect> rects;
        findNearby(otherLayer, region, [&](int shapeId) { rects.push_back(shapes[shapeId].box); });
        double regionArea = (region.xMax - region.xMin) * (region.yMax - region.yMin);
        return regionArea > 0 ? min(1.0, unionAreaInside(rects, region) / regionArea) : 0.0;
    };
    geom.pieces.clear();
    double total = 0, maxWindow = tech.densityWindow > 0 ? tech.densityWindow : 1e300;
    for (const BlockerPiece& blockerPiece : blockerPieces) {
        double pieceLength = blockerPiece.end - blockerPiece.start;
        if (pieceLength <= GEOM_EPS) continue;
        double blockerSpan = 0;
        if (!blockerPiece.blockerSet.empty()) {
            double spanLow = 1e300, spanHigh = -1e300;
            for (int blockerIdx : blockerPiece.blockerSet) { spanLow = min(spanLow, blockerBoxes[blockerIdx][2]); spanHigh = max(spanHigh, blockerBoxes[blockerIdx][3]); }
            blockerSpan = spanHigh - spanLow;
        }
        int windowCount = max(1, (int)ceil(pieceLength / maxWindow - 1e-9));
        SidewallPiece piece;
        piece.runStart = blockerPiece.start; piece.runEnd = blockerPiece.end; piece.blockerWidth = blockerSpan;
        for (int windowIdx = 0; windowIdx < windowCount; ++windowIdx) {
            double windowStart = blockerPiece.start + pieceLength * windowIdx / windowCount, windowEnd = blockerPiece.start + pieceLength * (windowIdx + 1) / windowCount;
            double densityBelow = metalDensity(layerIdx - 1, windowStart, windowEnd), densityAbove = metalDensity(layerIdx + 1, windowStart, windowEnd);
            double couplingPerUm = capEnvCouplingPerUm(tech, layerIdx, geom.gap, densityBelow, densityAbove, geom.widthA, geom.widthB);
            if (blockerSpan > 0) couplingPerUm *= capEnvBlockedFraction(tech, layerIdx, geom.gap, blockerSpan, densityBelow, densityAbove);
            piece.capFF += couplingPerUm * (windowEnd - windowStart);
            piece.densityBelow += densityBelow * (windowEnd - windowStart) / pieceLength;
            piece.densityAbove += densityAbove * (windowEnd - windowStart) / pieceLength;
        }
        total += piece.capFF;
        geom.pieces.push_back(piece);
    }
    return total;
}

// SAMELAYER_END_PLANES: how much more than the plain run the field past a wire's tip loses to metal on the next layers.
// The plain run keeps c = C(densities) / C(none); the end extra keeps c x c^p (fsv, Jan 1: p about 2.1 at minimum spacing, 1.4 at
// 2x, 1.0 at 3x, 0.8 at 5x; same on li1, met1, met2).  Where metal past the tip or a far-side neighbour already cuts the extra
// by more, nothing is added (addStretchEnds takes the strongest).  Density: +- END_PLANE_REACH um around the tip.
constexpr double END_PLANE_POWER = 2.1, END_PLANE_GAP_POWER = -0.6, END_PLANE_REACH = 0.5;
static void endPlaneFactors(const Tech& tech, const vector<Shape>& shapes, const Shape& shapeA, const Shape& shapeB, const PairGeometry& geom,
                            const ShapeFinder& findNearby, double (&factor)[2]) {
    bool gapInX = geom.facingAxis == 'x';
    double low = gapInX ? min(shapeA.box.xMin, shapeB.box.xMin) : min(shapeA.box.yMin, shapeB.box.yMin), high = gapInX ? max(shapeA.box.xMax, shapeB.box.xMax) : max(shapeA.box.yMax, shapeB.box.yMax);
    double ends[2] = {gapInX ? geom.slabYMin : geom.slabXMin, gapInX ? geom.slabYMax : geom.slabXMax};
    double open = capEnvCouplingPerUm(tech, shapeA.layer, geom.gap, 0, 0, geom.widthA, geom.widthB);
    if (open <= 0) return;
    for (int e = 0; e < 2; ++e) {
        Rect region = gapInX ? Rect{low, ends[e] - END_PLANE_REACH, high, ends[e] + END_PLANE_REACH} : Rect{ends[e] - END_PLANE_REACH, low, ends[e] + END_PLANE_REACH, high};
        double density[2] = {0, 0};
        for (int side = 0; side < 2; ++side) {
            int layer = shapeA.layer + (side ? 1 : -1);
            if (layer < 0 || layer >= (int)tech.layers.size()) continue;
            vector<Rect> rects;
            findNearby(layer, region, [&](int id) { rects.push_back(shapes[id].box); });
            density[side] = min(1.0, unionAreaInside(rects, region) / ((region.xMax - region.xMin) * (region.yMax - region.yMin)));
        }
        double kept = capEnvCouplingPerUm(tech, shapeA.layer, geom.gap, density[0], density[1], geom.widthA, geom.widthB) / open;
        factor[e] = pow(min(1.0, max(0.01, kept)), END_PLANE_POWER * pow(max(1.0, geom.gap / tech.layers[shapeA.layer].minSpacing), END_PLANE_GAP_POWER));
    }
}

// SAMELAYER_FAR (Jan 1; values from fsv on met1 tracks and openings): same-layer wires that do not face each other directly.
//  - an opening between two blocking wires: the field needs about half of FAR_EDGE_LOSS minimum spacings at each blocked edge,
//    so W um of opening count as W x W / (W + loss);
//  - the outer neighbours (SAMELAYER_OUTER, solved on direct neighbours) take more from a pair that is far apart, and about the
//    third power from a wire hidden behind another one.
// The plain outer factor itself is applied by the caller.
constexpr double FAR_EDGE_LOSS = 2.6, FAR_EDGE_GAP_POWER = 0.3, FAR_HIDDEN_OUTER_POWER = 3.0, FAR_CLEAR_OUTER_SLOPE = 0.36;
static void farWireFactors(const Tech& tech, int layer, double outer, PairGeometry& geom, Coupling& coupling) {
    double spacing = tech.layers[layer].minSpacing, gapRatio = geom.gap / (4 * spacing), before = 0, after = 0;
    if (gapRatio < 0.5) return;                                  // direct neighbours: as solved
    double loss = FAR_EDGE_LOSS * spacing * pow(gapRatio, FAR_EDGE_GAP_POWER);
    double clearPower = 1 + FAR_CLEAR_OUTER_SLOPE * max(0.0, log2(gapRatio));
    vector<size_t> order(geom.pieces.size());
    for (size_t i = 0; i < order.size(); ++i) order[i] = i;
    sort(order.begin(), order.end(), [&](size_t p, size_t q) { return geom.pieces[p].runStart < geom.pieces[q].runStart; });
    for (size_t i = 0; i < order.size(); ++i) {
        SidewallPiece& piece = geom.pieces[order[i]];
        double factor;
        if (piece.blockerWidth > 0) factor = pow(outer, FAR_HIDDEN_OUTER_POWER - 1);
        else {
            int blockedEdges = (i > 0) + (i + 1 < order.size());   // pieces change only where the blockers change
            double length = piece.runEnd - piece.runStart;
            factor = pow(outer, clearPower - 1) * (blockedEdges ? length / (length + 0.5 * blockedEdges * loss) : 1.0);
        }
        before += piece.capFF; piece.capFF *= factor; after += piece.capFF;
    }
    if (before > 0) coupling.sidewallFF *= after / before;
}

// Evaluates one candidate pair and adds it to the map. If sink is non-null, every facing pair is
// also recorded (including fully blocked ones, with C = 0) so the visualizer can show them.
inline void evaluateShapePair(CouplingMap& couplings, const Tech& tech, const vector<Shape>& shapes, int idxA, int idxB,
                       const ShapeFinder& findNearby, vector<ShapePair>* records = nullptr) {
    if (shapes[idxA].net == shapes[idxB].net) return;   // a net does not couple to itself (the table path below must not either)
    if (shapes[idxA].insideOwnWire || shapes[idxB].insideOwnWire) return;   // a pad inside its own wire: its metal is the wire's
    PairGeometry geom;
    Coupling beforeBlocking = basicPairCoupling(tech, shapes[idxA], shapes[idxB], &geom);
    if (tech.interlayerOn && interlayerTables.loaded && abs(shapes[idxA].layer - shapes[idxB].layer) == 1) {
        PairGeometry tableGeom;
        double tableValue = interlayerCoupling(interlayerTables, tech.layers, shapes, findNearby, shapes[idxA], shapes[idxB], &tableGeom);
        if (tableValue >= 0) { beforeBlocking.overlapFF = tableValue; geom = tableGeom; }   // table applies (crossing / parallel run); else the old formula
        else if (beforeBlocking.overlapFF > 0) ++interlayerStats.oldFormula;
    }
    if (beforeBlocking.totalFF() == 0) return;
    Coupling coupling = beforeBlocking;
    vector<int> blockerIds;
    vector<array<double, 4>> blockerBoxes;
    applySlabBlocking(shapes, shapes[idxA], shapes[idxB], geom, coupling, blockerIds, findNearby, &blockerBoxes);
    if (beforeBlocking.sidewallFF > 0) {
        if (tech.capEnvOn) {
            coupling.sidewallFF = capEnvSidewall(tech, shapes, shapes[idxA], shapes[idxB], geom, blockerBoxes, findNearby);
            if (tech.stretchEndsOn && coupling.sidewallFF > 0 && geom.runLengthOrArea > 0 && !geom.pieces.empty()) {   // ends with CAP_ENV (first test)
                double perUmAtEnds[2] = {beforeBlocking.sidewallFF / geom.runLengthOrArea, beforeBlocking.sidewallFF / geom.runLengthOrArea};
                if (tech.stretchEndUsesLocalCapEnv) {
                    auto firstPiece = min_element(geom.pieces.begin(), geom.pieces.end(), [](const SidewallPiece& left, const SidewallPiece& right) { return left.runStart < right.runStart; });
                    auto lastPiece = max_element(geom.pieces.begin(), geom.pieces.end(), [](const SidewallPiece& left, const SidewallPiece& right) { return left.runEnd < right.runEnd; });
                    perUmAtEnds[0] = firstPiece->runEnd > firstPiece->runStart ? firstPiece->capFF / (firstPiece->runEnd - firstPiece->runStart) : 0;
                    perUmAtEnds[1] = lastPiece->runEnd > lastPiece->runStart ? lastPiece->capFF / (lastPiece->runEnd - lastPiece->runStart) : 0;
                }
                double planeFactorAtEnds[2] = {1, 1};
                if (tech.stretchEndPlanesOn) endPlaneFactors(tech, shapes, shapes[idxA], shapes[idxB], geom, findNearby, planeFactorAtEnds);
                addStretchEnds(shapes, findNearby, shapes[idxA], shapes[idxB], geom, coupling, beforeBlocking.sidewallFF / geom.runLengthOrArea, tech.stretchEndEnvOn, perUmAtEnds, tech.stretchEndFacingOn, tech.stretchEndPlanesOn ? planeFactorAtEnds : nullptr);
            }
        } else {   // today's model: C spread evenly over the clear intervals
            double clearTotal = 0;
            for (auto& interval : geom.clearIntervals) clearTotal += interval.second - interval.first;
            for (auto& interval : geom.clearIntervals) {
                SidewallPiece piece;
                piece.runStart = interval.first; piece.runEnd = interval.second;
                piece.capFF = clearTotal > 0 ? coupling.sidewallFF * (interval.second - interval.first) / clearTotal : 0;
                geom.pieces.push_back(piece);
            }
            if (tech.stretchEndsOn && coupling.sidewallFF > 0 && geom.runLengthOrArea > 0)   // ends of the facing stretch (SAMELAYER_END)
                addStretchEnds(shapes, findNearby, shapes[idxA], shapes[idxB], geom, coupling, beforeBlocking.sidewallFF / geom.runLengthOrArea, tech.stretchEndEnvOn, nullptr, tech.stretchEndFacingOn);
        }
    }
    if (tech.samelayerOuterOn && coupling.sidewallFF > 0) {     // metal on the wires' outer sides (Outer.cpp)
        double outer = outerPairFactor(shapes, findNearby, tech, shapes[idxA], shapes[idxB]);
        if (tech.samelayerFarOn && tech.capEnvOn && !geom.pieces.empty()) farWireFactors(tech, shapes[idxA].layer, outer, geom, coupling);
        coupling.sidewallFF *= outer;
        for (auto& piece : geom.pieces) piece.capFF *= outer;
    }
    if (coupling.totalFF() > 0) {
        NetPair netPair(min(shapes[idxA].net, shapes[idxB].net), max(shapes[idxA].net, shapes[idxB].net));
        Coupling& netPairSum = couplings[netPair];
        netPairSum.sidewallFF += coupling.sidewallFF;
        netPairSum.overlapFF += coupling.overlapFF;
    }
    if (records) {
        ShapePair record;
        record.shapeA = idxA;
        record.shapeB = idxB;
        record.beforeBlocking = beforeBlocking;
        record.coupling = coupling;
        record.geom = geom;
        record.blockerIds = blockerIds;
        records->push_back(record);
    }
}

// ---------------------------------------------------------------- duplicate crossings (INTERLAYER_DEDUP)
// One physical crossing can show up as several crossing shape pairs of the same two nets: a via landing pad on the
// end of a wire crosses the same upper wire as the wire itself, and thin slivers next to a shape cross it too.
// Each would get a full crossing value.  Rule: crossing records ('X', from the inter-layer table) of the same net
// pair and layer pair whose crossing areas overlap or touch form one spot; only the largest value in a spot is kept
// (ties: the lowest shape ids, so the tree and brute-force runs pick the same one), the others get c.overlap = 0
// and dup = true.  The coupling map is then rebuilt from the records.
struct DuplicateCrossingStats { long spotCount = 0, removedCount = 0; double removedFF = 0; };
DuplicateCrossingStats duplicateStats;

inline CouplingMap removeDuplicateCrossings(vector<ShapePair>& records, const vector<Shape>& shapes, DuplicateCrossingStats* stats) {
    map<tuple<int, int, int>, vector<int>> crossingsBySpot;   // (net lo, net hi, lower layer) -> crossing record indices
    for (size_t recordIdx = 0; recordIdx < records.size(); ++recordIdx) {
        const ShapePair& record = records[recordIdx];
        if (record.geom.interlayerKind != 'X' || record.coupling.overlapFF <= 0) continue;
        const Shape& shapeA = shapes[record.shapeA]; const Shape& shapeB = shapes[record.shapeB];
        crossingsBySpot[make_tuple(min(shapeA.net, shapeB.net), max(shapeA.net, shapeB.net), min(shapeA.layer, shapeB.layer))].push_back((int)recordIdx);
    }
    for (auto& group : crossingsBySpot) {
        vector<int>& recordIds = group.second;
        if (recordIds.size() < 2) continue;
        int count = (int)recordIds.size();
        vector<int> parent(count);
        for (int idxQ = 0; idxQ < count; ++idxQ) parent[idxQ] = idxQ;
        function<int(int)> findRoot = [&](int item) { while (parent[item] != item) item = parent[item] = parent[parent[item]]; return item; };
        vector<int> byX(count);   // sorted by the left edge: only records whose x ranges meet are compared (same groups, no n^2)
        for (int i = 0; i < count; ++i) byX[i] = i;
        sort(byX.begin(), byX.end(), [&](int p, int q) { return records[recordIds[p]].geom.slabXMin < records[recordIds[q]].geom.slabXMin; });
        for (int posP = 0; posP < count; ++posP)
            for (int posQ = posP + 1; posQ < count; ++posQ) {
                int idxP = byX[posP], idxQ = byX[posQ];
                if (records[recordIds[idxQ]].geom.slabXMin > records[recordIds[idxP]].geom.slabXMax + 2e-6) break;
                const PairGeometry& geomP = records[recordIds[idxP]].geom; const PairGeometry& geomQ = records[recordIds[idxQ]].geom;
                double overlapX = min(geomP.slabXMax, geomQ.slabXMax) - max(geomP.slabXMin, geomQ.slabXMin), overlapY = min(geomP.slabYMax, geomQ.slabYMax) - max(geomP.slabYMin, geomQ.slabYMin);
                if (overlapX >= -1e-6 && overlapY >= -1e-6) parent[findRoot(idxP)] = findRoot(idxQ);
            }
        map<int, vector<int>> spotMembers;
        for (int idxQ = 0; idxQ < count; ++idxQ) spotMembers[findRoot(idxQ)].push_back(recordIds[idxQ]);
        for (auto& spot : spotMembers) {
            if (spot.second.size() < 2) continue;
            auto shouldKeep = [&](int candidate, int current) {   // true if record x should be kept over y
                double valueCandidate = records[candidate].coupling.overlapFF, valueCurrent = records[current].coupling.overlapFF;
                if (fabs(valueCandidate - valueCurrent) > 1e-12 * max(valueCandidate, valueCurrent)) return valueCandidate > valueCurrent;
                int lowIdCandidate = min(records[candidate].shapeA, records[candidate].shapeB), lowIdCurrent = min(records[current].shapeA, records[current].shapeB);
                if (lowIdCandidate != lowIdCurrent) return lowIdCandidate < lowIdCurrent;
                return max(records[candidate].shapeA, records[candidate].shapeB) < max(records[current].shapeA, records[current].shapeB);
            };
            int keptRecord = spot.second[0];
            for (int member : spot.second) if (shouldKeep(member, keptRecord)) keptRecord = member;
            if (stats) ++stats->spotCount;
            for (int member : spot.second) {
                if (member == keptRecord) continue;
                if (stats) { ++stats->removedCount; stats->removedFF += records[member].coupling.overlapFF; }
                records[member].coupling.overlapFF = 0;
                records[member].isDuplicate = true;
            }
        }
    }
    CouplingMap result;
    for (const ShapePair& record : records) {
        if (record.coupling.totalFF() <= 0) continue;
        const Shape& shapeA = shapes[record.shapeA]; const Shape& shapeB = shapes[record.shapeB];
        Coupling& netPairSum = result[NetPair(min(shapeA.net, shapeB.net), max(shapeA.net, shapeB.net))];
        netPairSum.sidewallFF += record.coupling.sidewallFF;
        netPairSum.overlapFF += record.coupling.overlapFF;
    }
    return result;
}

// ---------------------------------------------------------------- extraction
long treeCandidateCount = 0, bruteCandidateCount = 0;

CouplingMap extractWithQuadTrees(const Tech& tech, const vector<Shape>& shapes, vector<QuadTree>& trees,
                             vector<ShapePair>* records = nullptr) {
    CouplingMap couplings;
    vector<ShapePair> localRecords;
    vector<ShapePair>* pairRecords = records ? records : &localRecords;   // the duplicate check needs every pair record
    int layerCount = (int)trees.size();
    ShapeFinder findNearby = [&](int layer, const Rect& region, const function<void(int)>& visit) {   // a pad inside its own wire is not there for capacitance
        trees[layer].query(region, [&](int shapeId) { if (!shapes[shapeId].insideOwnWire) visit(shapeId); });
    };
    vector<int> candidates;
    for (const Shape& shape : shapes) {
        int shapeId = shape.id;
        candidates.clear();
        // same layer: neighbours within the halo; count each pair once (j > i)
        trees[shape.layer].query(shape.box.expanded(tech.haloFor(shape.layer) + GEOM_EPS), [&](int otherId) {
            if (otherId > shapeId) candidates.push_back(otherId);
        });
        // layer above: shapes overlapping this box (each cross-layer pair seen once, from the lower shape)
        if (shape.layer + 1 < layerCount) {   // INTERLAYER ON: also side-by-side parallel runs, up to 1 um apart sideways
            double interlayerReach = (tech.interlayerOn && interlayerTables.loaded) ? (nearTables.tipOn ? 2.4 : 1.0) + 2 * GEOM_EPS : 0.0;
            trees[shape.layer + 1].query(interlayerReach > 0 ? shape.box.expanded(interlayerReach) : shape.box, [&](int otherId) { candidates.push_back(otherId); });
        }
        // Evaluate only after the queries above have finished: slab blocking runs its own tree
        // queries, and a tree's visit stamps are not reentrant.
        for (int otherId : candidates) {
            ++treeCandidateCount;
            evaluateShapePair(couplings, tech, shapes, shapeId, otherId, findNearby, pairRecords);
        }
    }
    if (tech.crossingDedupOn) couplings = removeDuplicateCrossings(*pairRecords, shapes, &duplicateStats);
    return couplings;
}

CouplingMap extractBruteForce(const Tech& tech, const vector<Shape>& shapes) {
    CouplingMap couplings;
    vector<ShapePair> pairRecords;
    ShapeFinder findNearby = [&](int layer, const Rect& region, const function<void(int)>& visit) {
        for (const Shape& shape : shapes)
            if (shape.layer == layer && !shape.insideOwnWire && rectsTouch(shape.box, region)) visit(shape.id);
    };
    for (size_t idxA = 0; idxA < shapes.size(); ++idxA)
        for (size_t idxB = idxA + 1; idxB < shapes.size(); ++idxB) {
            if (abs(shapes[idxA].layer - shapes[idxB].layer) > 1) continue;
            ++bruteCandidateCount;
            evaluateShapePair(couplings, tech, shapes, (int)idxA, (int)idxB, findNearby, &pairRecords);
        }
    if (tech.crossingDedupOn) couplings = removeDuplicateCrossings(pairRecords, shapes, nullptr);
    return couplings;
}

bool sameCouplings(const CouplingMap& first, const CouplingMap& second) {
    if (first.size() != second.size()) return false;
    auto itA = first.begin();
    auto itB = second.begin();
    for (; itA != first.end(); ++itA, ++itB) {
        if (itA->first != itB->first) return false;
        double sideA = itA->second.sidewallFF, sideB = itB->second.sidewallFF;
        double overlapA = itA->second.overlapFF, overlapB = itB->second.overlapFF;
        if (fabs(sideA - sideB) > 1e-9 * max(1.0, fabs(sideA))) return false;
        if (fabs(overlapA - overlapB) > 1e-9 * max(1.0, fabs(overlapA))) return false;
    }
    return true;
}

// ---------------------------------------------------------------- export
static string jsonEscape(const string& text) {
    string escaped;
    for (char ch : text) {
        if (ch == '"' || ch == '\\') escaped += '\\';
        escaped += ch;
    }
    return escaped;
}

bool writeSampex(const string& path, const Design& design, const Tech& tech, const vector<QuadTree>& trees,
                 const CouplingMap& couplings, const vector<ShapePair>& pairs, const Connectivity& conn, const RCNetwork& network) {
    FILE* out = fopen(path.c_str(), "w");
    if (!out) {
        fprintf(stderr, "error: cannot write '%s'\n", path.c_str());
        return false;
    }
    fprintf(out, "{\n\"design\":\"%s\",\n", jsonEscape(design.name).c_str());
    fprintf(out, "\"die\":[%.6f,%.6f,%.6f,%.6f],\n", design.dieArea.xMin, design.dieArea.yMin, design.dieArea.xMax, design.dieArea.yMax);
    fprintf(out, "\"layers\":[");
    for (size_t idx = 0; idx < tech.layers.size(); ++idx)
        fprintf(out, "%s\"%s\"", idx ? "," : "", jsonEscape(tech.layers[idx].name).c_str());
    fprintf(out, "],\n\"layer_z\":[");  // [z_bottom, thickness] per layer, same order as "layers"
    for (size_t idx = 0; idx < tech.layers.size(); ++idx)
        fprintf(out, "%s[%.6f,%.6f]", idx ? "," : "", tech.layers[idx].zBottom, tech.layers[idx].thickness);
    fprintf(out, "],\n\"halo\":%.6f,\n\"coupling_model\":\"%s\",\n", tech.halo, tech.useCaptable ? "table" : "analytic");
    // CAP_ENV: sidewall C from the v1 captable; the multi-blocker span rule is provisional (see capEnvSidewall)
    fprintf(out, "\"cap_env\":%s,\n\"density_window\":%.6f,\n\"nets\":[", tech.capEnvOn ? "true" : "false", tech.densityWindow);
    for (size_t idx = 0; idx < design.netNames.size(); ++idx)
        if (tech.groundOn && idx < groundPerNet.size())
            fprintf(out, "%s{\"name\":\"%s\",\"supply\":%s,\"ground_fF\":%.9g}", idx ? "," : "",
                    jsonEscape(design.netNames[idx]).c_str(), design.netIsSupply[idx] ? "true" : "false", groundPerNet[idx]);
        else
            fprintf(out, "%s{\"name\":\"%s\",\"supply\":%s}", idx ? "," : "", jsonEscape(design.netNames[idx]).c_str(),
                    design.netIsSupply[idx] ? "true" : "false");
    fprintf(out, "],\n\"segments\":[\n");
    for (size_t idx = 0; idx < design.shapes.size(); ++idx) {
        const Shape& shape = design.shapes[idx];
        fprintf(out, "%s{\"id\":%d,\"net\":%d,\"layer\":%d,\"via\":%s,\"llx\":%.6f,\"lly\":%.6f,\"wx\":%.6f,\"wy\":%.6f,"
                   "\"dir\":\"%c\",\"cx1\":%.6f,\"cy1\":%.6f,\"cx2\":%.6f,\"cy2\":%.6f,\"width\":%.6f,"
                   "\"via_inst\":%d,\"piece\":%d}",
                idx ? ",\n" : "", shape.id, shape.net, shape.layer, shape.isVia ? "true" : "false", shape.box.xMin, shape.box.yMin,
                shape.box.width(), shape.box.height(), shape.direction, shape.lineStartX, shape.lineStartY, shape.lineEndX, shape.lineEndY, shape.width, shape.viaIndex, conn.pieceOfShape[idx]);
    }
    fprintf(out, "\n],\n\"layer_rsheet\":[");
    for (size_t idx = 0; idx < tech.layers.size(); ++idx) fprintf(out, "%s%.9g", idx ? "," : "", tech.layers[idx].sheetResistance);
    fprintf(out, "],\n\"vias\":[");
    for (size_t idx = 0; idx < design.vias.size(); ++idx) {
        const Via& via = design.vias[idx];
        double viaOhms = (via.cutCount > 0 && tech.viaCutResistance.count(via.cutLayer)) ? tech.viaCutResistance.at(via.cutLayer) / via.cutCount : 0;
        fprintf(out, "%s{\"id\":%d,\"name\":\"%s\",\"net\":%d,\"x\":%.6f,\"y\":%.6f,\"ncuts\":%d,\"r_ohm\":%.9g,\"pads\":[",
                idx ? "," : "", via.id, jsonEscape(via.name).c_str(), via.net, via.centerX, via.centerY, via.cutCount, viaOhms);
        for (size_t subIdx = 0; subIdx < via.padShapeIds.size(); ++subIdx) fprintf(out, "%s%d", subIdx ? "," : "", via.padShapeIds[subIdx]);
        fprintf(out, "]}");
    }
    fprintf(out, "],\n\"connectivity\":{\"n_pieces\":%d,\"piece_net\":[", conn.pieceCount);
    for (int pieceIdx = 0; pieceIdx < conn.pieceCount; ++pieceIdx) fprintf(out, "%s%d", pieceIdx ? "," : "", conn.netOfPiece[pieceIdx]);
    fprintf(out, "],\"shorts\":[");
    for (size_t idx = 0; idx < conn.shorts.size(); ++idx) fprintf(out, "%s[%d,%d]", idx ? "," : "", conn.shorts[idx].shapeA, conn.shorts[idx].shapeB);
    fprintf(out, "]},\n\"rc\":{\"nodes\":[");
    for (size_t idx = 0; idx < network.nodes.size(); ++idx) {
        const RCNode& node = network.nodes[idx];
        fprintf(out, "%s{\"id\":%d,\"x\":%.6f,\"y\":%.6f,\"layer\":%d,\"net\":%d,\"piece\":%d}", idx ? "," : "", node.id, node.x, node.y, node.layer, node.net, node.pieceId);
    }
    fprintf(out, "],\"res\":[");
    for (size_t idx = 0; idx < network.resistors.size(); ++idx) {
        const Resistor& resistor = network.resistors[idx];
        fprintf(out, "%s{\"a\":%d,\"b\":%d,\"ohm\":%.9g,\"seg\":%d,\"via\":%d,\"x1\":%.6f,\"y1\":%.6f,\"x2\":%.6f,\"y2\":%.6f,\"len\":%.6f,\"width\":%.6f,\"layer\":%d}",
                idx ? "," : "", resistor.nodeA, resistor.nodeB, resistor.ohms, resistor.wireShapeId, resistor.viaIndex, resistor.startX, resistor.startY, resistor.endX, resistor.endY, resistor.length, resistor.width, resistor.layer);
    }
    fprintf(out, "],\"caps\":[");
    for (size_t idx = 0; idx < network.capacitors.size(); ++idx) {
        const Capacitor& cap = network.capacitors[idx];
        fprintf(out, "%s{\"a\":%d,\"b\":%d,\"fF\":%.9g,\"pair\":%d,\"kind\":\"%s\"}", idx ? "," : "", cap.nodeA, cap.nodeB, cap.capFF,
                cap.pairIndex, cap.kind == 's' ? "side" : "overlap");
    }
    fprintf(out, "]},\n\"trees\":[\n");
    for (size_t idx = 0; idx < trees.size(); ++idx) {
        fprintf(out, "%s{\"layer\":%zu,\"nodes\":", idx ? ",\n" : "", idx);
        trees[idx].writeNodesJson(out);
        fprintf(out, "}");
    }
    fprintf(out, "\n],\n\"coupling\":[");
    bool first = true;
    for (auto& entry : couplings) {
        fprintf(out, "%s{\"a\":%d,\"b\":%d,\"side_fF\":%.9g,\"overlap_fF\":%.9g}", first ? "" : ",",
                entry.first.first, entry.first.second, entry.second.sidewallFF, entry.second.overlapFF);
        first = false;
    }
    // One entry per contributing shape pair: which two shapes, what kind, and the slab between them
    fprintf(out, "],\n\"pairs\":[\n");
    for (size_t idx = 0; idx < pairs.size(); ++idx) {
        const ShapePair& record = pairs[idx];
        bool isSidewall = record.beforeBlocking.sidewallFF > 0;  // classify from the raw value: a fully blocked pair has final C = 0
        fprintf(out,
                "%s{\"a\":%d,\"b\":%d,\"type\":\"%s\",\"fF\":%.9g,\"raw_fF\":%.9g,\"gap\":%.6f,\"extent\":%.6f,"
                "\"clear\":%.6f,\"axis\":\"%c\",\"box\":[%.6f,%.6f,%.6f,%.6f,%.6f,%.6f],\"blockers\":[",
                idx ? ",\n" : "", record.shapeA, record.shapeB, isSidewall ? "side" : "overlap", record.coupling.totalFF(), record.beforeBlocking.totalFF(), record.geom.gap,
                record.geom.runLengthOrArea, record.geom.clearRunLength, record.geom.facingAxis, record.geom.slabXMin, record.geom.slabYMin, record.geom.slabZMin, record.geom.slabXMax, record.geom.slabYMax, record.geom.slabZMax);
        for (size_t subIdx = 0; subIdx < record.blockerIds.size(); ++subIdx) fprintf(out, "%s%d", subIdx ? "," : "", record.blockerIds[subIdx]);
        fprintf(out, "],\"clear_iv\":[");  // unblocked stretches of the run, along the facing walls
        for (size_t subIdx = 0; subIdx < record.geom.clearIntervals.size(); ++subIdx)
            fprintf(out, "%s[%.6f,%.6f]", subIdx ? "," : "", record.geom.clearIntervals[subIdx].first, record.geom.clearIntervals[subIdx].second);
        // pieces the RC network puts caps on: [lo, hi, density below, density above, blocker span, fF]
        fprintf(out, "],\"pieces\":[");
        for (size_t subIdx = 0; subIdx < record.geom.pieces.size(); ++subIdx) {
            const SidewallPiece& piece = record.geom.pieces[subIdx];
            fprintf(out, "%s[%.6f,%.6f,%.6f,%.6f,%.6f,%.9g]", subIdx ? "," : "", piece.runStart, piece.runEnd, piece.densityBelow, piece.densityAbove, piece.blockerWidth, piece.capFF);
        }
        fprintf(out, "]}");
    }
    fprintf(out, "\n]\n}\n");
    fclose(out);
    return true;
}

// ---------------------------------------------------------------- command line
// Every option overrides the matching tech-file line for this run only.
static const char* USAGE =
    "usage: pex [design.def] [tech.cfg] [out.sampex] [--model=analytic|table] [--merge=on|off] [--min-run=um] "
    "[--cap-env=on|off] [--interlayer=on|off] [--arm=on|off] [--dedup=on|off] [--ground=on|off] [--ground-mirror=on|off] [--ground-uncounted=on|off] "
    "[--end-capenv=local|none] [--halo=um] [--ground-section=um] [--ground-lone=on|off] [--tip=on|off] [--ground-near=on|off] [--ends=on|off] [--end-env=on|off] [--end-facing=on|off] [--far=on|off] [--end-planes=on|off] [--third-layer=on|off] [--pins=file.pins] [--spef=out.spef] [--check=on|off]\n";

// The on/off options and the Tech switch each one sets.
struct OnOffOption {
    const char* name;
    bool Tech::*flag;
};
static const OnOffOption ON_OFF_OPTIONS[] = {
    {"merge", &Tech::mergeFragmentsOn},     {"cap-env", &Tech::capEnvOn},        {"interlayer", &Tech::interlayerOn},
    {"arm", &Tech::crossingArmOn},          {"dedup", &Tech::crossingDedupOn},   {"ground", &Tech::groundOn},
    {"ground-mirror", &Tech::groundMirror}, {"ground-uncounted", &Tech::groundUncounted}, {"parallel-width-at-edge", &Tech::parallelWidthAtEdge}, {"samelayer-outer", &Tech::samelayerOuterOn}, {"third-layer", &Tech::thirdLayerOn}, {"ground-lone", &Tech::groundLoneOn}, {"tip", &Tech::tipOn}, {"ground-near", &Tech::groundNearOn}, {"long-arm", &Tech::longArmOn}, {"long-arm-extend", &Tech::longArmExtend}, {"ends", &Tech::stretchEndsOn},      {"end-env", &Tech::stretchEndEnvOn}, {"end-facing", &Tech::stretchEndFacingOn}, {"far", &Tech::samelayerFarOn}, {"end-planes", &Tech::stretchEndPlanesOn},
    {"check", &Tech::bruteCheckOn},
};
// The options that take another kind of value.
static const char* VALUE_OPTIONS[] = {"model", "min-run", "halo", "end-capenv", "pins", "spef", "ground-section"};

struct CommandLine {
    string defPath = "test.def", techPath = "tech.cfg", outPath = "out.sampex";
    map<string, string> options;   // option name (without "--") -> value; the last one given wins
};

// Splits the arguments into the three file names and the --name=value options.
static bool parseCommandLine(int argc, char** argv, CommandLine& cmd) {
    vector<string> positionalArgs;
    for (int argIdx = 1; argIdx < argc; ++argIdx) {
        string arg = argv[argIdx];
        if (arg.rfind("--", 0) != 0) {
            positionalArgs.push_back(arg);
            continue;
        }
        size_t eq = arg.find('=');
        string name = eq == string::npos ? "" : arg.substr(2, eq - 2);
        if (name == "ground-model") {
            fprintf(stderr, "error: --ground-model was removed (ground model v1 is shelved; v3 is the only model)\n");
            return false;
        }
        bool known = false;
        for (const OnOffOption& opt : ON_OFF_OPTIONS) known = known || name == opt.name;
        for (const char* opt : VALUE_OPTIONS) known = known || name == opt;
        if (!known) {
            fprintf(stderr, "error: unknown option '%s'\n%s", arg.c_str(), USAGE);
            return false;
        }
        cmd.options[name] = arg.substr(eq + 1);
    }
    if (positionalArgs.size() > 0) cmd.defPath = positionalArgs[0];
    if (positionalArgs.size() > 1) cmd.techPath = positionalArgs[1];
    if (positionalArgs.size() > 2) cmd.outPath = positionalArgs[2];
    return true;
}

// A length in um from an option value; strictly positive if positiveOnly, else >= 0.
static bool parseLengthOption(const string& name, const string& text, bool positiveOnly, double& value) {
    char* parseEnd = nullptr;
    double parsed = strtod(text.c_str(), &parseEnd);
    if (*parseEnd != 0 || !(positiveOnly ? parsed > 0 : parsed >= 0)) {
        fprintf(stderr, "error: --%s must be a length in um %s, got '%s'\n", name.c_str(), positiveOnly ? "> 0" : ">= 0",
                text.c_str());
        return false;
    }
    value = parsed;
    return true;
}

// Applies the command-line options to the tech settings read from the tech file.
static bool applyCommandLineOptions(const CommandLine& cmd, Tech& tech) {
    auto given = [&](const char* name) { return cmd.options.count(name) > 0; };
    for (const OnOffOption& opt : ON_OFF_OPTIONS) {
        if (!given(opt.name)) continue;
        const string& value = cmd.options.at(opt.name);
        if (value != "on" && value != "off") {
            fprintf(stderr, "error: --%s must be on or off, got '%s'\n", opt.name, value.c_str());
            return false;
        }
        tech.*opt.flag = value == "on";
    }
    if (given("model")) {
        const string& value = cmd.options.at("model");
        if (value != "table" && value != "analytic") {
            fprintf(stderr, "error: --model must be analytic or table, got '%s'\n", value.c_str());
            return false;
        }
        tech.useCaptable = value == "table";
    }
    if (given("end-capenv")) {
        const string& value = cmd.options.at("end-capenv");
        if (value != "local" && value != "none") {
            fprintf(stderr, "error: --end-capenv must be local or none, got '%s'\n", value.c_str());
            return false;
        }
        tech.stretchEndUsesLocalCapEnv = value == "local";
    }
    if (given("min-run") && !parseLengthOption("min-run", cmd.options.at("min-run"), false, tech.minRunLength)) return false;
    if (given("ground-section") && !parseLengthOption("ground-section", cmd.options.at("ground-section"), false, tech.groundSection)) return false;
    if (given("halo") && !parseLengthOption("halo", cmd.options.at("halo"), true, tech.halo)) return false;
    if (given("halo")) tech.haloOfLayer.clear();   // --halo sets every layer's reach
    // a new model or HALO: check the captable again (notes a table that ends below the new HALO)
    if ((given("model") || given("halo")) && !checkCaptableCoversLayers(tech)) return false;
    return true;
}

// Loads the tables of every model that is on, and checks that the settings fit together.
static bool loadModelTables(Tech& tech) {
    if (!tech.interlayerOn) tech.crossingDedupOn = false;   // only table crossings are checked for duplicates
    if (tech.interlayerOn) {
        if (tech.interlayerPath.empty()) {
            fprintf(stderr, "error: INTERLAYER ON needs an INTERLAYER_FILE line in the tech file\n");
            return false;
        }
        if (!loadInterlayer(tech.interlayerPath, tech.layers, interlayerTables)) return false;
    }
    if (tech.groundOn) {
        if (tech.groundV3Path.empty()) {
            fprintf(stderr, "error: GROUND ON needs a GROUND_V3_FILE line in the tech file\n");
            return false;
        }
        if (!loadGroundModel(tech.groundV3Path, tech.layers, groundTables)) return false;
    }
    if (tech.stretchEndsOn) {
        if (tech.stretchEndPath.empty()) {
            fprintf(stderr, "error: SAMELAYER_END ON needs a SAMELAYER_END_FILE line in the tech file\n");
            return false;
        }
        if (!loadStretchEndTable(tech.stretchEndPath, tech.layers, stretchEndTables)) return false;
        if (tech.stretchEndEnvOn && !stretchEndTables.hasSurroundings) {
            fprintf(stderr, "error: SAMELAYER_END_ENV ON but %s has no ENDINLINE / ENDFAR blocks "
                            "(write it with end_combo_study.py --write)\n", tech.stretchEndFile.c_str());
            return false;
        }
    }
    if (!tech.stretchEndsOn) tech.stretchEndEnvOn = false;
    if (tech.samelayerOuterOn) {
        if (tech.samelayerOuterPath.empty()) {
            fprintf(stderr, "error: SAMELAYER_OUTER ON needs a SAMELAYER_OUTER_FILE line in the tech file\n");
            return false;
        }
        if (!loadOuterTable(tech.samelayerOuterPath, tech.layers, outerTables)) return false;
        printf("Same-layer outer sides (SAMELAYER_OUTER): ON (%s)\n", tech.samelayerOuterFile.c_str());
    if (interlayerTables.longArmOn)
        printf("Crossings of long wires (INTERLAYER_LONGARM): ON (%s, %zu layer pairs); past the table's longest wire: %s\n",
               tech.longArmFile.c_str(), interlayerTables.longArm.size(),
               interlayerTables.longArmExtend ? "extended in log(length) (INTERLAYER_LONGARM_EXTEND ON)" : "held at the longest row (INTERLAYER_LONGARM_EXTEND OFF, default)");
    if (interlayerTables.thirdOn)
        printf("Crossings over / under third-layer metal (INTERLAYER_THIRD): ON (%s, %zu layer pairs, density within %g um)\n",
               tech.thirdLayerFile.c_str(), interlayerTables.third.size(), interlayerTables.thirdRadius);
    }
    if (tech.interlayerOn && tech.crossingArmOn) {
        if (tech.crossingArmPath.empty()) {
            fprintf(stderr, "error: INTERLAYER_ARM ON needs an INTERLAYER_ARM_FILE line in the tech file\n");
            return false;
        }
        if (!loadInterlayerArm(tech.crossingArmPath, tech.layers, interlayerTables)) return false;
        interlayerTables.armOn = true;
    }
    if (tech.interlayerOn && tech.longArmOn) {
        if (tech.longArmPath.empty()) {
            fprintf(stderr, "error: INTERLAYER_LONGARM ON needs an INTERLAYER_LONGARM_FILE line in the tech file\n");
            return false;
        }
        if (!loadInterlayerLongArm(tech.longArmPath, tech.layers, interlayerTables)) return false;
        interlayerTables.longArmOn = true;
        interlayerTables.longArmExtend = tech.longArmExtend;
    }
    if (tech.interlayerOn && tech.thirdLayerOn) {
        if (tech.thirdLayerPath.empty()) {
            fprintf(stderr, "error: INTERLAYER_THIRD ON needs an INTERLAYER_THIRD_FILE line in the tech file\n");
            return false;
        }
        if (!loadInterlayerThird(tech.thirdLayerPath, tech.layers, interlayerTables)) return false;
        interlayerTables.thirdOn = true;
    }
    if (tech.capEnvOn && !tech.useCaptable) {
        fprintf(stderr, "error: CAP_ENV ON needs COUPLING_MODEL TABLE (the v1 captable)\n");
        return false;
    }
    return true;
}

// One line per model: what is on, and from which table.
static void printModelSettings(const Tech& tech) {
    printf("Coupling model: %s", tech.useCaptable ? "TABLE" : "ANALYTIC (parallel-plate formula)");
    if (tech.useCaptable) printf("  (%s)", tech.captableFile.c_str());
    if (tech.capEnvOn) printf("  CAP_ENV ON (density window %g um; multi-blocker span rule is PROVISIONAL)", tech.densityWindow);
    printf("\n");
    if (tech.interlayerOn)
        printf("Inter-layer coupling: TABLE (%s): %zu crossing and %zu parallel layer pairs; other adjacent pairs and via pads: eps*area/gap\n",
               tech.interlayerFile.c_str(), interlayerTables.crossing.size(), interlayerTables.parallel.size());
    if (tech.interlayerOn)
        printf("Crossing arm factors: %s\n", interlayerTables.armOn ? ("ON (" + tech.crossingArmFile + ")").c_str() : "OFF");
    if (tech.interlayerOn) printf("Duplicate crossings (INTERLAYER_DEDUP): %s\n", tech.crossingDedupOn ? "ON" : "OFF");
    printf("Same-layer stretch ends (SAMELAYER_END): %s%s\n", tech.stretchEndsOn ? ("ON (" + tech.stretchEndFile + ")").c_str() : "OFF",
           tech.stretchEndsOn ? (tech.stretchEndEnvOn ? (tech.stretchEndFacingOn ? ", surroundings (SAMELAYER_END_ENV) ON, facing metal (SAMELAYER_END_FACING) ON" : ", surroundings (SAMELAYER_END_ENV) ON") : ", surroundings OFF (v1)") : "");
    if (tech.stretchEndsOn && tech.capEnvOn)
        printf("  with CAP_ENV ON: per-um value at the ends = %s (SAMELAYER_END_CAPENV; first test, ends not studied under planes)\n",
               tech.stretchEndUsesLocalCapEnv ? "CAP_ENV's at each end (LOCAL)" : "unshielded (NONE)");
    groundOnlyCounted = tech.groundUncounted;
    groundSectionSize = tech.groundSection;
    groundLoneOn = tech.groundLoneOn;
    if (tech.tipOn || tech.groundNearOn) {
        if (tech.nearPath.empty()) { fprintf(stderr, "error: INTERLAYER_TIP / GROUND_NEAR need INTERLAYER_NEAR_FILE in the tech file\n"); exit(1); }
        if (!loadNearTables(tech.nearPath, tech.layers, nearTables)) exit(1);
        nearTables.tipOn = tech.tipOn; nearTables.groundOn = tech.groundNearOn;
        printf("Near misses on the next layer: tips %s, taken out of the ground %s (%s)\n", tech.tipOn ? "ON" : "OFF", tech.groundNearOn ? "ON" : "OFF", tech.nearPath.c_str());
    }
    parallelWidthAtEdge = tech.parallelWidthAtEdge;
    if (tech.interlayerOn && tech.parallelWidthAtEdge) printf("Side-by-side inter-layer runs: width ratio at e = 0 (PARALLEL_WIDTH_AT_EDGE ON)\n");
    if (tech.groundOn)
        printf("Ground (substrate) capacitance: ON, model v3 (%s), mirror %s%s\n", tech.groundV3File.c_str(),
               tech.groundMirror ? "ON" : "OFF", tech.groundUncounted ? ", GROUND_UNCOUNTED ON (only metal pex couples to shields it)" : "");
    if (tech.groundOn && tech.groundLoneOn) {
        size_t rows = 0; for (const auto& m : groundTables.byLayer) for (const auto& entry : m.loneWires) rows += entry.second.size();
        printf("  GROUND_LONE: isolated ground corrected from %zu solved lone wires%s\n", rows, rows ? "" : " (no LONE rows in the ground file: nothing changes)");
    }
    if (tech.groundOn && tech.groundSection > 0)
        printf("  GROUND_SECTION %g um: pieces longer than %g um get their shielding from %g um sections of themselves\n", tech.groundSection, 1.5 * tech.groundSection, tech.groundSection);
    if (!tech.groundOn)
        printf("Ground (substrate) capacitance: OFF\n");
    if (!tech.interlayerOn)
        printf("Inter-layer coupling: eps*area/gap (INTERLAYER OFF)\n");
}

// Reads the DEF; merges fragmented wires if MERGE_FRAGMENTS is on.
static bool readDesign(const string& defPath, const Tech& tech, Design& design) {
    DefParser parser(tech, design);
    if (!parser.parseFile(defPath)) return false;
    if (design.shapes.empty()) {
        fprintf(stderr, "error: no routing shapes found on tech layers\n");
        return false;
    }
    if (tech.mergeFragmentsOn) {
        MergeStats mergeStats = mergeFragments(design);
        printf("Fragment merge: ON  -> %d wires became %d (%d fragmented cluster%s rebuilt)\n", mergeStats.wiresBefore,
               mergeStats.wiresAfter, mergeStats.clustersMerged, mergeStats.clustersMerged == 1 ? "" : "s");
    } else {
        printf("Fragment merge: OFF (wires used exactly as in the DEF)\n");
    }
    return true;
}

// One quad tree per layer over the die area united with every shape (shapes may stick out of the die).
static vector<QuadTree> buildQuadTrees(const Design& design, const Tech& tech) {
    // Tree bounds: die area united with every shape (shapes may stick out of the die)
    Rect bounds = design.dieArea;
    for (const Shape& shape : design.shapes) {
        bounds.xMin = min(bounds.xMin, shape.box.xMin);
        bounds.yMin = min(bounds.yMin, shape.box.yMin);
        bounds.xMax = max(bounds.xMax, shape.box.xMax);
        bounds.yMax = max(bounds.yMax, shape.box.yMax);
    }
    bounds = bounds.expanded(0.01);

    printf("Design %s: %zu nets, %zu shapes, %zu layers, dbu=%g\n", design.name.c_str(), design.netNames.size(),
           design.shapes.size(), tech.layers.size(), design.dbuPerMicron);

    vector<QuadTree> trees;
    for (size_t layerIdx = 0; layerIdx < tech.layers.size(); ++layerIdx) trees.emplace_back(bounds, &design.shapes, 8, 10);
    for (const Shape& shape : design.shapes) trees[shape.layer].insert(shape.id);

    printf("\nQuad tree stats (capacity 8, max depth 10):\n");
    for (size_t layerIdx = 0; layerIdx < trees.size(); ++layerIdx) {
        auto treeStats = trees[layerIdx].stats();
        printf("  %-6s nodes=%d leaves=%d maxDepth=%d avg/leaf=%.2f max/leaf=%d dupFactor=%.2f\n",
               tech.layers[layerIdx].name.c_str(), treeStats.nodeCount, treeStats.leafCount, treeStats.maxDepth, treeStats.avgShapesPerLeaf, treeStats.maxShapesPerLeaf,
               treeStats.duplicationFactor);
    }
    return trees;
}

// The brute-force check of the ground model: the same model with a linear-scan shape finder must give the same
// value per net.  Prints the ground summary line.
static bool checkGroundAgainstBruteForce(const Tech& tech, const Design& design) {
    bool groundMatches = true;
    if (tech.groundOn && !tech.bruteCheckOn) {
        double totalGround = 0;
        for (double value : groundPerNet) totalGround += value;
        printf("\nGround (v3): %ld pieces, %.4f fF in total (isolated value %.4f fF: surroundings keep %.0f%%); brute-force check skipped\n",
               groundStats.pieceCount, totalGround, groundStats.isolatedFF,
               groundStats.isolatedFF > 0 ? 100 * totalGround / groundStats.isolatedFF : 0.0);
    } else if (tech.groundOn) {
        ShapeFinder findBrute = [&](int layer, const Rect& region, const function<void(int)>& visit) {
            for (const Shape& shape : design.shapes)
                if (shape.layer == layer && !shape.insideOwnWire && rectsTouch(shape.box, region)) visit(shape.id);
        };
        vector<double> groundBrute =
            computeGround(groundTables, tech.layers, design.shapes, findBrute, design.dieArea, tech.groundMirror, (int)design.netNames.size(), false);
        groundMatches = groundBrute.size() == groundPerNet.size();
        for (size_t idx = 0; groundMatches && idx < groundBrute.size(); ++idx)
            if (fabs(groundBrute[idx] - groundPerNet[idx]) > 1e-9 * max(1.0, fabs(groundBrute[idx]))) groundMatches = false;
        double totalGround = 0;
        for (double value : groundPerNet) totalGround += value;
        printf("\nGround (v3): %ld pieces, %.4f fF in total (isolated value %.4f fF: surroundings keep %.0f%%)"
               "; tree vs brute force: %s\n", groundStats.pieceCount, totalGround, groundStats.isolatedFF,
               groundStats.isolatedFF > 0 ? 100 * totalGround / groundStats.isolatedFF : 0.0, groundMatches ? "PASS" : "FAIL");
    }
    return groundMatches;
}

// What each model did on this design (counts from both the tree and the brute-force run).
static void printModelStats(const Tech& tech) {
    if (tech.interlayerOn)
        printf("\nInter-layer table: %ld crossings, %ld parallel runs evaluated (tree + brute), %ld overlaps by the old formula\n",
               interlayerStats.crossings, interlayerStats.parallelRuns, interlayerStats.oldFormula);
    if (tech.crossingDedupOn)
        printf("Duplicate crossings: %ld spots with more than one crossing shape pair, %ld shape pairs set to 0 "
               "(%.4f fF removed)\n", duplicateStats.spotCount, duplicateStats.removedCount, duplicateStats.removedFF);
    if (interlayerTables.armOn && armStats.crossings)
        printf("Crossing arm factors: %ld crossings, %ld shortened, mean factor %.3f (tree + brute)\n",
               armStats.crossings, armStats.shortened, armStats.sumFactor / armStats.crossings);
    if (tech.stretchEndsOn)
        printf("Same-layer stretch ends: %ld facing pairs, %ld ends where both stop, %ld where one wire goes on; "
               "skipped %ld (both go on) and %ld (blocked); %+.4f fF added, %+.4f fF taken (%ld clamped) (tree + brute)\n",
               stretchEndStats.pairCount, stretchEndStats.endsBothStop, stretchEndStats.endsOneGoesOn, stretchEndStats.skippedBothGoOn, stretchEndStats.skippedBlocked, stretchEndStats.addedFF,
               stretchEndStats.removedFF, stretchEndStats.clamped);
    if (tech.stretchEndsOn && tech.stretchEndEnvOn)
        printf("  surroundings: metal past the end at %ld ends, far-side neighbour at %ld; the ends alone would add "
               "%+.4f fF (tree + brute)\n", stretchEndStats.inlineFound, stretchEndStats.farFound, stretchEndStats.aloneFF);
}

// The coupling per net pair, largest first, and what slab blocking (or CAP_ENV) changed.
static void printCouplingTables(const Tech& tech, const Design& design, const CouplingMap& couplings,
                                const vector<ShapePair>& pairRecords) {
    // Table, largest first
    vector<pair<NetPair, Coupling>> sortedPairs(couplings.begin(), couplings.end());
    sort(sortedPairs.begin(), sortedPairs.end(), [](auto& left, auto& right) { return left.second.totalFF() > right.second.totalFF(); });
    printf("\nCoupling capacitance per net pair (fF)   [* = involves a supply net]\n");
    printf("  %-8s %-8s %12s %12s %12s\n", "netA", "netB", "sidewall", "overlap", "total");
    for (auto& row : sortedPairs) {
        bool involvesSupply = design.netIsSupply[row.first.first] || design.netIsSupply[row.first.second];
        printf("  %-8s %-8s %12.6f %12.6f %12.6f %s\n", design.netNames[row.first.first].c_str(),
               design.netNames[row.first.second].c_str(), row.second.sidewallFF, row.second.overlapFF, row.second.totalFF(),
               involvesSupply ? "*" : "");
    }

    // What slab blocking changed: raw = every facing pair counted (the old behaviour)
    map<NetPair, double> rawByNetPair;
    int fullyBlocked = 0, partlyBlocked = 0;
    for (const ShapePair& record : pairRecords) {
        rawByNetPair[NetPair(min(design.shapes[record.shapeA].net, design.shapes[record.shapeB].net),
                       max(design.shapes[record.shapeA].net, design.shapes[record.shapeB].net))] += record.beforeBlocking.totalFF();
        if (record.isDuplicate) continue;   // counted in the duplicate-crossing line instead
        if (record.beforeBlocking.totalFF() > 0 && record.coupling.totalFF() == 0) ++fullyBlocked;
        else if (record.coupling.totalFF() < record.beforeBlocking.totalFF() * (1 - 1e-12)) ++partlyBlocked;
    }
    if (tech.capEnvOn) {  // nothing is removed: blocked pieces keep a fraction, and density below/above changes c too
        printf("\nCAP_ENV effect (raw = no layers below/above and no blocking; final = with CAP_ENV):\n");
        printf("  %-8s %-8s %12s %12s %9s\n", "netA", "netB", "raw", "final", "change");
    } else {
        printf("\nSlab blocking (raw = every facing pair counted; final = blocked runs removed):\n");
        printf("  %-8s %-8s %12s %12s %9s\n", "netA", "netB", "raw", "final", "removed");
    }
    for (auto& row : sortedPairs) {
        double rawTotal = rawByNetPair[row.first];
        printf("  %-8s %-8s %12.6f %12.6f %8.1f%%\n", design.netNames[row.first.first].c_str(),
               design.netNames[row.first.second].c_str(), rawTotal, row.second.totalFF(),
               rawTotal > 0 ? 100.0 * (rawTotal - row.second.totalFF()) / rawTotal : 0.0);
    }
    if (tech.capEnvOn) {
        int pairsWithBlockedPiece = 0, pairsChangedByDensityOnly = 0;  // pairs with a blocked piece; pairs changed by density alone
        for (const ShapePair& record : pairRecords) {
            bool hasBlockedPiece = false;
            for (const SidewallPiece& piece : record.geom.pieces) hasBlockedPiece = hasBlockedPiece || piece.blockerWidth > 0;
            if (hasBlockedPiece) ++pairsWithBlockedPiece;
            else if (fabs(record.coupling.totalFF() - record.beforeBlocking.totalFF()) > 1e-12 * record.beforeBlocking.totalFF()) ++pairsChangedByDensityOnly;
        }
        printf("  pairs with a blocked piece: %d, changed by density only: %d, total facing pairs: %zu\n", pairsWithBlockedPiece,
               pairsChangedByDensityOnly, pairRecords.size());
    } else {
        printf("  pairs fully blocked: %d, partly blocked: %d, total facing pairs: %zu\n", fullyBlocked, partlyBlocked,
               pairRecords.size());
    }
}

// GROUND_NEAR: what a near miss on the next layer takes out of the two wires' ground: share(d) x C x sqrt(S), S = the piece's own
// shielding factor (a shielded wire has already given up part of it).  Gaps below the layers' vertical gap are left alone:
// there the ground model already counts that metal as shielding.
static double takeNearGround(const Tech& tech, const vector<Shape>& shapes, const vector<ShapePair>& records, vector<double>& groundOfNet) {
    vector<double> taken(groundPieces.size(), 0.0);
    for (const ShapePair& r : records) {
        if (!r.geom.interlayerKind || r.coupling.overlapFF <= 0) continue;
        const Shape& a = shapes[r.shapeA]; const Shape& b = shapes[r.shapeB];
        double gx = max(a.box.xMin, b.box.xMin) - min(a.box.xMax, b.box.xMax), gy = max(a.box.yMin, b.box.yMin) - min(a.box.yMax, b.box.yMax), d = max(gx, gy);
        if (d <= GEOM_EPS) continue;
        const Shape& lower = a.layer < b.layer ? a : b; const Shape& upper = a.layer < b.layer ? b : a;
        if (d < tech.layers[upper.layer].zBottom - tech.layers[lower.layer].zBottom - tech.layers[lower.layer].thickness) continue;
        double share = nearRow(r.geom.interlayerKind == 'P' ? nearTables.shareSide : nearTables.shareTip, d, false);
        for (int id : {r.shapeA, r.shapeB}) {
            int piece = id < (int)groundPieceOfShape.size() ? groundPieceOfShape[id] : -1;
            if (piece >= 0) taken[piece] += share * r.coupling.overlapFF * sqrt(max(0.0, groundPieces[piece].shield));
        }
    }
    double total = 0;
    for (size_t i = 0; i < taken.size(); ++i) {
        double t = min(taken[i], 0.7 * groundPieces[i].ff); int net = groundPieces[i].net;
        if (net >= 0 && net < (int)groundOfNet.size()) { groundOfNet[net] -= t; total += t; }
    }
    return total;
}

// ---------------------------------------------------------------- main
int main(int argc, char** argv) {
    CommandLine cmd;
    if (!parseCommandLine(argc, argv, cmd)) return 1;
    Tech tech;
    if (!loadTech(cmd.techPath, tech)) return 1;
    if (!applyCommandLineOptions(cmd, tech)) return 1;
    if (!loadModelTables(tech)) return 1;
    printModelSettings(tech);

    Design design;
    if (!readDesign(cmd.defPath, tech, design)) return 1;
    // pins file (SPEF): read now, so that its SUPPLY nets can skip their own ground value
    vector<PinSpot> pins;
    set<string> localNets, supplyNets;
    if (cmd.options.count("pins") && !cmd.options.count("spef")) fprintf(stderr, "warning: --pins is only used with --spef\n");
    else if (cmd.options.count("pins")) {
        if (!readPinsFile(cmd.options.at("pins"), tech, pins, localNets, &supplyNets)) return 1;
        groundSkipNet.assign(design.netNames.size(), 0);
        int skipped = 0;
        for (const string& name : supplyNets) {
            auto found = design.netIdByName.find(name);
            if (found != design.netIdByName.end()) { groundSkipNet[found->second] = 1; ++skipped; }
        }
        if (skipped) printf("Supply nets from the pins file (no ground value of their own; not in the SPEF): %d\n", skipped);
    }
    vector<QuadTree> trees = buildQuadTrees(design, tech);
    int padsInsideWires = markPadsInsideWires(design, trees);
    if (padsInsideWires > 0) printf("Via pads inside a wire of their own net (contacts; no capacitance of their own): %d\n", padsInsideWires);

    // extraction
    auto startTime = chrono::steady_clock::now();
    Connectivity conn = buildConnectivity(design, trees);
    printConnectivity(design, tech, conn);
    if (tech.bruteCheckOn) printf("  validation vs brute force: %s\n", sameConnectivity(conn, buildConnectivityBruteForce(design)) ? "PASS" : "FAIL");
    else printf("  validation vs brute force: skipped (--check=off)\n");

    vector<ShapePair> pairRecords;
    CouplingMap couplings = extractWithQuadTrees(tech, design.shapes, trees, &pairRecords);
    if (tech.groundOn) {
        ShapeFinder findNearby = [&](int layer, const Rect& region, const function<void(int)>& visit) {
            trees[layer].query(region, [&](int shapeId) { if (!design.shapes[shapeId].insideOwnWire) visit(shapeId); });
        };
        groundPerNet = computeGround(groundTables, tech.layers, design.shapes, findNearby, design.dieArea, tech.groundMirror,
                                     (int)design.netNames.size(), true);
        if (nearTables.groundOn) printf("GROUND_NEAR: %.4f fF moved out of the ground by near misses on the next layer\n", takeNearGround(tech, design.shapes, pairRecords, groundPerNet));
    }
    RCNetwork network = buildRCNetwork(design, tech, conn, pairRecords);
    printRCNetwork(design, tech, network);
    printf("  graph check (one resistor component per piece): %s\n", checkOneComponentPerPiece(design, conn, network) ? "PASS" : "FAIL");
    double worstCapDiff = 0;
    bool capsOk = checkCapsMatchCoupling(design, network, couplings, &worstCapDiff);
    printf("  cap check (caps in the network add up to the extracted coupling, per net pair): %s  (worst rel diff %.1e)\n",
           capsOk ? "PASS" : "FAIL", worstCapDiff);
    auto treeDoneTime = chrono::steady_clock::now();

    // the same extraction by brute force must give identical results
    CouplingMap bruteCouplings;
    if (tech.bruteCheckOn) bruteCouplings = extractBruteForce(tech, design.shapes);
    auto bruteDoneTime = chrono::steady_clock::now();
    bool allChecksPass = !tech.bruteCheckOn || sameCouplings(couplings, bruteCouplings);
    allChecksPass = checkGroundAgainstBruteForce(tech, design) && allChecksPass;
    printModelStats(tech);
    if (interlayerTables.longArmOn && longArmStats.crossings) {
        printf("Long-wire factor at crossings: %ld crossings, %ld with a wire past the table's %g um, mean factor %.3f (tree + brute)\n",
               longArmStats.crossings, longArmStats.longer, interlayerTables.longArm.begin()->second.refLength, longArmStats.sumFactor / longArmStats.crossings);
        if (longArmStats.extended)
            fprintf(stderr, "warning: %ld crossings have wires longer than the long-wire table's longest (%g um, the FastCap2 study): "
                    "their factor was extended in log(length) past the study, which is not solved there (longest wire %.1f um, "
                    "largest factor %.3f).  INTERLAYER_LONGARM_EXTEND OFF (or --long-arm-extend=off) holds the longest row instead.\n",
                    longArmStats.extended, interlayerTables.longArmMaxLength, longArmStats.maxLength, longArmStats.maxFactor);
        if (longArmStats.held)
            printf("  %ld crossings have wires longer than the table's longest (%g um, longest %.1f um): held at that row "
                   "(INTERLAYER_LONGARM_EXTEND ON extends in log(length) instead)\n",
                   longArmStats.held, interlayerTables.longArmMaxLength, longArmStats.maxLength);
    }
    if (interlayerTables.thirdOn && thirdStats.crossings)
        printf("Third-layer metal at crossings: %ld crossings, %ld reduced, mean factor %.3f (tree + brute)\n",
               thirdStats.crossings, thirdStats.touched, thirdStats.sumFactor / thirdStats.crossings);
    if (tech.bruteCheckOn) printf("\nValidation vs brute force: %s\n", allChecksPass ? "PASS (identical)" : "FAIL (mismatch!)");
    else printf("\nValidation vs brute force: skipped (--check=off)\n");
    printf("  candidate pairs evaluated: tree=%ld  brute=%ld\n", treeCandidateCount, bruteCandidateCount);
    printf("  time: tree=%.3f ms  brute=%.3f ms\n", chrono::duration<double, milli>(treeDoneTime - startTime).count(),
           chrono::duration<double, milli>(bruteDoneTime - treeDoneTime).count());

    printCouplingTables(tech, design, couplings, pairRecords);
    printf("\nContributing shape pairs recorded: %zu\n", pairRecords.size());
    if (cmd.options.count("spef") && !writeSpef(cmd.options.at("spef"), design, tech, network, groundPerNet, pins, localNets)) return 1;
    if (writeSampex(cmd.outPath, design, tech, trees, couplings, pairRecords, conn, network))
        printf("\nWrote %s\n", cmd.outPath.c_str());
    return allChecksPass ? 0 : 2;
}
