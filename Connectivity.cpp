// Connectivity.cpp -- which shapes of a net are electrically one piece?
// Included by Pex_Test.cpp (unity build, after Helpers.cpp and Quad_Trees.cpp).
//
// Rules
//   * same layer, same net, rectangles overlap or share an edge of positive length -> connected
//   * corner-only touch (shared edge length 0) -> NOT connected
//   * different layers connect only through a via instance (its pads are all joined)
//   * same layer, different net, overlap or edge contact -> reported as a SHORT
#pragma once
#include <algorithm>
#include <functional>

struct UnionFind {
    vector<int> parent;
    explicit UnionFind(int count) : parent(count) { for (int idx = 0; idx < count; ++idx) parent[idx] = idx; }
    int findRoot(int item) { while (parent[item] != item) { parent[item] = parent[parent[item]]; item = parent[item]; } return item; }
    void unite(int itemA, int itemB) { itemA = findRoot(itemA); itemB = findRoot(itemB); if (itemA != itemB) parent[max(itemA, itemB)] = min(itemA, itemB); }
};

// true if the rectangles share area, or share an edge segment of length > 0
inline bool rectsShareAreaOrEdge(const Rect& first, const Rect& second) {
    double overlapX = min(first.xMax, second.xMax) - max(first.xMin, second.xMin);  // overlap extent along x (negative = gap)
    double overlapY = min(first.yMax, second.yMax) - max(first.yMin, second.yMin);
    if (overlapX < -GEOM_EPS || overlapY < -GEOM_EPS) return false;  // gap
    return overlapX > GEOM_EPS || overlapY > GEOM_EPS;               // both ~0 = corner touch only
}

struct ShortCircuit { int shapeA, shapeB; };

struct Connectivity {
    vector<int> pieceOfShape;               // per segment: piece id (global, 0..nPieces-1)
    int pieceCount = 0;
    vector<vector<int>> shapesOfPiece;   // piece id -> segment ids
    vector<int> netOfPiece;            // piece id -> net
    vector<ShortCircuit> shorts;            // touching shapes of different nets (same layer)
};

// pairs are found through the per-layer quad trees (trees[layer].query)
inline Connectivity buildConnectivity(const Design& design, vector<QuadTree>& trees) {
    int shapeCount = (int)design.shapes.size();
    UnionFind unionFind(shapeCount);
    Connectivity result;
    vector<pair<int, int>> candidatePairs;
    for (const Shape& shape : design.shapes) {
        trees[shape.layer].query(shape.box.expanded(GEOM_EPS), [&](int otherId) {
            if (otherId > shape.id) candidatePairs.push_back({shape.id, otherId});
        });
    }
    // evaluate after the queries finish (the trees are not re-entrant)
    for (auto& candidate : candidatePairs) {
        const Shape& shapeA = design.shapes[candidate.first];
        const Shape& shapeB = design.shapes[candidate.second];
        if (!rectsShareAreaOrEdge(shapeA.box, shapeB.box)) continue;
        if (shapeA.net == shapeB.net) unionFind.unite(shapeA.id, shapeB.id);
        else result.shorts.push_back({shapeA.id, shapeB.id});
    }
    for (const Via& via : design.vias)
        for (size_t padIdx = 1; padIdx < via.padShapeIds.size(); ++padIdx) unionFind.unite(via.padShapeIds[0], via.padShapeIds[padIdx]);

    vector<int> rootToPiece(shapeCount, -1);
    result.pieceOfShape.assign(shapeCount, -1);
    for (int shapeIdx = 0; shapeIdx < shapeCount; ++shapeIdx) {
        int root = unionFind.findRoot(shapeIdx);
        if (rootToPiece[root] < 0) {
            rootToPiece[root] = result.pieceCount++;
            result.shapesOfPiece.emplace_back();
            result.netOfPiece.push_back(design.shapes[shapeIdx].net);
        }
        result.pieceOfShape[shapeIdx] = rootToPiece[root];
        result.shapesOfPiece[result.pieceOfShape[shapeIdx]].push_back(shapeIdx);
    }
    return result;
}

// O(n^2) reference used to validate the tree-based version
inline Connectivity buildConnectivityBruteForce(const Design& design) {
    int shapeCount = (int)design.shapes.size();
    UnionFind unionFind(shapeCount);
    Connectivity result;
    for (int shapeIdx = 0; shapeIdx < shapeCount; ++shapeIdx)
        for (int otherIdx = shapeIdx + 1; otherIdx < shapeCount; ++otherIdx) {
            const Shape& shapeA = design.shapes[shapeIdx];
            const Shape& shapeB = design.shapes[otherIdx];
            if (shapeA.layer != shapeB.layer || !rectsShareAreaOrEdge(shapeA.box, shapeB.box)) continue;
            if (shapeA.net == shapeB.net) unionFind.unite(shapeIdx, otherIdx);
            else result.shorts.push_back({shapeIdx, otherIdx});
        }
    for (const Via& via : design.vias)
        for (size_t padIdx = 1; padIdx < via.padShapeIds.size(); ++padIdx) unionFind.unite(via.padShapeIds[0], via.padShapeIds[padIdx]);
    vector<int> rootToPiece(shapeCount, -1);
    result.pieceOfShape.assign(shapeCount, -1);
    for (int shapeIdx = 0; shapeIdx < shapeCount; ++shapeIdx) {
        int root = unionFind.findRoot(shapeIdx);
        if (rootToPiece[root] < 0) {
            rootToPiece[root] = result.pieceCount++;
            result.shapesOfPiece.emplace_back();
            result.netOfPiece.push_back(design.shapes[shapeIdx].net);
        }
        result.pieceOfShape[shapeIdx] = rootToPiece[root];
        result.shapesOfPiece[result.pieceOfShape[shapeIdx]].push_back(shapeIdx);
    }
    return result;
}

inline bool sameConnectivity(const Connectivity& first, const Connectivity& second) {
    if (first.pieceCount != second.pieceCount || first.pieceOfShape != second.pieceOfShape) return false;
    auto normalized = [](vector<ShortCircuit> shorts) {
        for (auto& shortCircuit : shorts) if (shortCircuit.shapeA > shortCircuit.shapeB) swap(shortCircuit.shapeA, shortCircuit.shapeB);
        sort(shorts.begin(), shorts.end(), [](const ShortCircuit& left, const ShortCircuit& right) { return left.shapeA != right.shapeA ? left.shapeA < right.shapeA : left.shapeB < right.shapeB; });
        return shorts;
    };
    auto shortsA = normalized(first.shorts), shortsB = normalized(second.shorts);
    if (shortsA.size() != shortsB.size()) return false;
    for (size_t idx = 0; idx < shortsA.size(); ++idx) if (shortsA[idx].shapeA != shortsB[idx].shapeA || shortsA[idx].shapeB != shortsB[idx].shapeB) return false;
    return true;
}

inline void printConnectivity(const Design& design, const Tech& tech, const Connectivity& conn) {
    printf("\nConnectivity: %d shapes, %d vias -> %d connected pieces, %zu shorts\n",
           (int)design.shapes.size(), (int)design.vias.size(), conn.pieceCount, conn.shorts.size());
    for (size_t netId = 0; netId < design.netNames.size(); ++netId) {
        vector<int> netPieces;
        int shapeCount = 0;
        for (int pieceId = 0; pieceId < conn.pieceCount; ++pieceId)
            if (conn.netOfPiece[pieceId] == (int)netId) { netPieces.push_back(pieceId); shapeCount += (int)conn.shapesOfPiece[pieceId].size(); }
        if (netPieces.empty()) continue;
        printf("  net %-8s %2d shapes  %d piece%s%s\n", design.netNames[netId].c_str(), shapeCount, (int)netPieces.size(),
               netPieces.size() == 1 ? "" : "s", netPieces.size() > 1 ? "   <-- not fully connected (open or fragmented)" : "");
        for (int pieceId : netPieces) {
            printf("    piece %-3d:", pieceId);
            for (int shapeId : conn.shapesOfPiece[pieceId]) {
                const Shape& shape = design.shapes[shapeId];
                printf(" %s%d(%s)", shape.isVia ? "v" : "w", shapeId, tech.layers[shape.layer].name.c_str());
            }
            printf("\n");
        }
    }
    for (const ShortCircuit& shortCircuit : conn.shorts)
        printf("  SHORT: shape %d (net %s) touches shape %d (net %s) on %s\n", shortCircuit.shapeA, design.netNames[design.shapes[shortCircuit.shapeA].net].c_str(),
               shortCircuit.shapeB, design.netNames[design.shapes[shortCircuit.shapeB].net].c_str(), tech.layers[design.shapes[shortCircuit.shapeA].layer].name.c_str());
    for (const Via& via : design.vias)
        if (via.cutCount > 0)
            printf("  via %-18s net %-6s at (%.3f, %.3f)  %s x%d  R = %.3f ohm\n", via.name.c_str(),
                   design.netNames[via.net].c_str(), via.centerX, via.centerY, via.cutLayer.c_str(), via.cutCount,
                   tech.viaCutResistance.at(via.cutLayer) / via.cutCount);
}