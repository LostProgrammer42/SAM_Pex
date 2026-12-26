#include <unordered_map>
// Merge.cpp -- merge fragmented wires of the same net into proper rectangles.
// Included by Pex_Test.cpp (unity build) after Connectivity.cpp; runs right after the DEF is parsed.
//
// Why: a DEF often draws one physical wire as several stripes (a 0.29 um rail as 0.04 + 0.22 + 0.03 wide
// stripes, or one wire cut into end-to-end pieces). Treated as separate wires they give parallel resistors
// tied at one point, and double-counted shapes.
//
// What: within one net and layer, wires that touch form a cluster. If the cluster holds two touching wires of
// the SAME direction (side by side, end to end, or overlapping), the cluster is one fragmented shape: its union
// is cut into non-overlapping rectangles by a slab sweep (once with horizontal slabs, once with vertical ones,
// keeping the one with fewer rectangles, ties -> the one with the biggest single rectangle, then horizontal).
// Every resulting rectangle becomes one wire: its long side is the direction, its short side the width.
// Clusters with only perpendicular touches (plain L / T turns) are left exactly as they were.
// Via pads are never touched.
//
// Switch off with  MERGE_FRAGMENTS OFF  in the tech file or  --merge=off  on the command line.
#pragma once

struct MergeStats {
    int wiresBefore = 0, wiresAfter = 0;
    int clustersMerged = 0;
};

namespace mergedetail {
inline long long snapToGrid(double value) { return llround(value * 1e6); }  // snap to 1e-6 um so comparisons are exact

struct GridRect { long long xMin, yMin, xMax, yMax; };

// Cut the union of `in` into rectangles using slabs along y (horizontal slabs) and then fuse slabs that have
// the same x-interval. `transpose` swaps x and y first (and back at the end) to get vertical slabs.
inline vector<GridRect> decomposeIntoSlabs(const vector<GridRect>& rects, bool transpose) {
    vector<GridRect> work = rects;
    if (transpose) for (auto& rect : work) { swap(rect.xMin, rect.yMin); swap(rect.xMax, rect.yMax); }
    vector<long long> slabEdges;
    for (auto& rect : work) { slabEdges.push_back(rect.yMin); slabEdges.push_back(rect.yMax); }
    sort(slabEdges.begin(), slabEdges.end());
    slabEdges.erase(unique(slabEdges.begin(), slabEdges.end()), slabEdges.end());
    vector<GridRect> result;
    vector<GridRect> growing;  // rectangles still growing upward
    for (size_t slabIdx = 0; slabIdx + 1 < slabEdges.size(); ++slabIdx) {
        long long slabBottom = slabEdges[slabIdx], slabTop = slabEdges[slabIdx + 1];
        vector<pair<long long, long long>> covered;  // covered x-intervals in this slab
        for (auto& rect : work) if (rect.yMin <= slabBottom && rect.yMax >= slabTop) covered.push_back({rect.xMin, rect.xMax});
        sort(covered.begin(), covered.end());
        vector<pair<long long, long long>> merged;
        for (auto& interval : covered) {
            if (!merged.empty() && interval.first <= merged.back().second) merged.back().second = max(merged.back().second, interval.second);
            else merged.push_back(interval);
        }
        vector<GridRect> stillGrowing;
        for (auto& interval : merged) {
            bool fused = false;
            for (auto candidate = growing.begin(); candidate != growing.end(); ++candidate)
                if (candidate->xMin == interval.first && candidate->xMax == interval.second && candidate->yMax == slabBottom) {
                    candidate->yMax = slabTop;
                    stillGrowing.push_back(*candidate);
                    growing.erase(candidate);
                    fused = true;
                    break;
                }
            if (!fused) stillGrowing.push_back({interval.first, slabBottom, interval.second, slabTop});
        }
        for (auto& finished : growing) result.push_back(finished);  // not continued: finished
        growing = stillGrowing;
    }
    for (auto& finished : growing) result.push_back(finished);
    if (transpose) for (auto& rect : result) { swap(rect.xMin, rect.yMin); swap(rect.xMax, rect.yMax); }
    return result;
}

inline double largestArea(const vector<GridRect>& rects) {
    double largest = 0;
    for (auto& rect : rects) largest = max(largest, (double)(rect.xMax - rect.xMin) * (double)(rect.yMax - rect.yMin));
    return largest;
}
}  // namespace mergedetail

inline MergeStats mergeFragments(Design& design) {
    using namespace mergedetail;
    MergeStats stats;
    int shapeCount = (int)design.shapes.size();
    for (auto& shape : design.shapes) if (!shape.isVia && shape.direction != 'N') ++stats.wiresBefore;

    // 1. clusters of touching wires per (net, layer)
    UnionFind unionFind(shapeCount);
    map<pair<int, int>, vector<int>> wiresByNetLayer;
    for (auto& shape : design.shapes) if (!shape.isVia && shape.direction != 'N') wiresByNetLayer[{shape.net, shape.layer}].push_back(shape.id);
    vector<char> touchesSameDirection(shapeCount, 0);  // marks a wire that touches another wire of the same direction
    // Touching pairs inside each (net, layer) group, found through a grid of 2 um cells (the same pairs as testing
    // every pair, without the n^2 cost: a supply net of a whole chip has millions of wires on one layer).
    const double cellSize = 2.0;
    vector<int> lastSeenBy(shapeCount, -1);
    for (auto& group : wiresByNetLayer) {
        unordered_map<long long, vector<int>> cells;
        auto cellRange = [&](const Rect& box, long long& xLo, long long& yLo, long long& xHi, long long& yHi) {
            xLo = (long long)floor((box.xMin - GEOM_EPS) / cellSize); xHi = (long long)floor((box.xMax + GEOM_EPS) / cellSize);
            yLo = (long long)floor((box.yMin - GEOM_EPS) / cellSize); yHi = (long long)floor((box.yMax + GEOM_EPS) / cellSize);
        };
        auto cellKey = [](long long cx, long long cy) { return cx * 4000003LL + cy; };
        for (int shapeId : group.second) {
            long long xLo, yLo, xHi, yHi;
            cellRange(design.shapes[shapeId].box, xLo, yLo, xHi, yHi);
            for (long long cx = xLo; cx <= xHi; ++cx)
                for (long long cy = yLo; cy <= yHi; ++cy) cells[cellKey(cx, cy)].push_back(shapeId);
        }
        for (int idA : group.second) {
            const Shape& wireA = design.shapes[idA];
            long long xLo, yLo, xHi, yHi;
            cellRange(wireA.box, xLo, yLo, xHi, yHi);
            for (long long cx = xLo; cx <= xHi; ++cx)
                for (long long cy = yLo; cy <= yHi; ++cy) {
                    auto found = cells.find(cellKey(cx, cy));
                    if (found == cells.end()) continue;
                    for (int idB : found->second) {
                        if (idB <= idA || lastSeenBy[idB] == idA) continue;   // each pair once
                        lastSeenBy[idB] = idA;
                        const Shape& wireB = design.shapes[idB];
                        if (!rectsShareAreaOrEdge(wireA.box, wireB.box)) continue;
                        unionFind.unite(wireA.id, wireB.id);
                        if (wireA.direction == wireB.direction) touchesSameDirection[wireA.id] = touchesSameDirection[wireB.id] = 1;
                    }
                }
        }
    }
    map<int, vector<int>> clusters;
    for (auto& group : wiresByNetLayer) for (int shapeId : group.second) clusters[unionFind.findRoot(shapeId)].push_back(shapeId);

    // 2. decide per cluster
    map<int, vector<GridRect>> replacementRects;  // first member id -> new rectangles
    set<int> replacedIds;                     // ids replaced by a merge
    for (auto& cluster : clusters) {
        const vector<int>& memberIds = cluster.second;
        if (memberIds.size() < 2) continue;
        bool isFragmented = false;
        for (int shapeId : memberIds) if (touchesSameDirection[shapeId]) isFragmented = true;
        if (!isFragmented) continue;  // only perpendicular touches: a plain turn, leave it
        vector<GridRect> originalRects;
        for (int shapeId : memberIds) {
            const Rect& box = design.shapes[shapeId].box;
            originalRects.push_back({snapToGrid(box.xMin), snapToGrid(box.yMin), snapToGrid(box.xMax), snapToGrid(box.yMax)});
        }
        auto horizontalSlabs = decomposeIntoSlabs(originalRects, false), verticalSlabs = decomposeIntoSlabs(originalRects, true);
        const vector<GridRect>& chosen = (verticalSlabs.size() < horizontalSlabs.size() || (verticalSlabs.size() == horizontalSlabs.size() && largestArea(verticalSlabs) > largestArea(horizontalSlabs))) ? verticalSlabs : horizontalSlabs;
        {   // already clean? (same rectangles as before) then leave the wires, ids and all, untouched
            auto sortedCopy = [](vector<GridRect> rects) {
                sort(rects.begin(), rects.end(), [](const GridRect& left, const GridRect& right) {
                    return tie(left.xMin, left.yMin, left.xMax, left.yMax) < tie(right.xMin, right.yMin, right.xMax, right.yMax);
                });
                return rects;
            };
            auto sortedOriginal = sortedCopy(originalRects), sortedChosen = sortedCopy(chosen);
            bool unchanged = sortedOriginal.size() == sortedChosen.size();
            for (size_t idx = 0; unchanged && idx < sortedOriginal.size(); ++idx)
                unchanged = sortedOriginal[idx].xMin == sortedChosen[idx].xMin && sortedOriginal[idx].yMin == sortedChosen[idx].yMin && sortedOriginal[idx].xMax == sortedChosen[idx].xMax && sortedOriginal[idx].yMax == sortedChosen[idx].yMax;
            if (unchanged) continue;
        }
        int firstMemberId = *min_element(memberIds.begin(), memberIds.end());
        replacementRects[firstMemberId] = chosen;
        for (int shapeId : memberIds) replacedIds.insert(shapeId);
        ++stats.clustersMerged;
    }

    // 3. rebuild the segment list (ids are renumbered; via pads follow)
    vector<Shape> newShapes;
    vector<int> newIdOfOld(shapeCount, -1);
    for (int oldId = 0; oldId < shapeCount; ++oldId) {
        const Shape& shape = design.shapes[oldId];
        auto replacementIt = replacementRects.find(oldId);
        if (replacementIt != replacementRects.end()) {
            for (const GridRect& rect : replacementIt->second) {
                Shape newShape;
                newShape.id = (int)newShapes.size();
                newShape.net = shape.net;
                newShape.layer = shape.layer;
                newShape.isVia = false;
                newShape.box = Rect{rect.xMin * 1e-6, rect.yMin * 1e-6, rect.xMax * 1e-6, rect.yMax * 1e-6};
                double boxWidth = newShape.box.xMax - newShape.box.xMin, boxHeight = newShape.box.yMax - newShape.box.yMin;
                if (boxWidth >= boxHeight) {
                    newShape.direction = 'H'; newShape.width = boxHeight;
                    newShape.lineStartX = newShape.box.xMin; newShape.lineEndX = newShape.box.xMax; newShape.lineStartY = newShape.lineEndY = 0.5 * (newShape.box.yMin + newShape.box.yMax);
                } else {
                    newShape.direction = 'V'; newShape.width = boxWidth;
                    newShape.lineStartY = newShape.box.yMin; newShape.lineEndY = newShape.box.yMax; newShape.lineStartX = newShape.lineEndX = 0.5 * (newShape.box.xMin + newShape.box.xMax);
                }
                newShapes.push_back(newShape);
            }
        } else if (replacedIds.count(oldId)) {
            // absorbed into the replacement emitted at its cluster's first member
        } else {
            Shape newShape = shape;
            newShape.id = (int)newShapes.size();
            newIdOfOld[oldId] = newShape.id;
            newShapes.push_back(newShape);
        }
    }
    for (auto& via : design.vias) for (int& padId : via.padShapeIds) padId = newIdOfOld[padId];
    design.shapes = newShapes;
    for (auto& shape : design.shapes) if (!shape.isVia && shape.direction != 'N') ++stats.wiresAfter;
    return stats;
}