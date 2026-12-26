// Quad_Trees.cpp -- region quadtree over segment bounding boxes.
// Included directly by Pex_Test.cpp (unity build). Do NOT compile this file on its own.
#pragma once

#include "Helpers.cpp"

// One tree indexes the segments of ONE layer. The tree stores only segment IDs; geometry
// is looked up in the shared segment vector. A segment is stored in every leaf its box
// overlaps (so long wires are duplicated); queries de-duplicate with a visit stamp.
class QuadTree {
public:
    struct Node {
        Rect bounds;
        int depth = 0;
        int children[4] = {-1, -1, -1, -1};  // 0=SW 1=SE 2=NW 3=NE
        vector<int> shapeIds;
        bool isLeaf() const { return children[0] < 0; }
    };

    struct TreeStats {
        int nodeCount = 0, leafCount = 0, maxDepth = 0, maxShapesPerLeaf = 0;
        long storedEntries = 0;       // total ids stored across leaves
        double avgShapesPerLeaf = 0;  // entries / leaves
        double duplicationFactor = 0;   // entries / distinct segments inserted
    };

    QuadTree(const Rect& bounds, const vector<Shape>* allShapesIn, int leafCapacityIn = 8, int maxDepthIn = 10)
        : allShapes(allShapesIn), leafCapacity(leafCapacityIn), maxDepth(maxDepthIn) {
        Node rootNode;
        rootNode.bounds = bounds;
        nodes.push_back(rootNode);
        visitStamp.assign(allShapesIn->size(), 0);
    }

    void insert(int shapeId) {
        ++insertedCount;
        insertAt(0, shapeId);
    }

    // Calls cb(id) once for every stored segment whose box overlaps r (closed overlap).
    template <class F>
    void query(const Rect& region, F&& visit) {
        ++currentStamp;
        queryAt(0, region, visit);
    }

    TreeStats stats() const {
        TreeStats result;
        result.nodeCount = (int)nodes.size();
        for (const Node& node : nodes) {
            result.maxDepth = max(result.maxDepth, node.depth);
            if (node.isLeaf()) {
                ++result.leafCount;
                result.storedEntries += (long)node.shapeIds.size();
                result.maxShapesPerLeaf = max(result.maxShapesPerLeaf, (int)node.shapeIds.size());
            }
        }
        result.avgShapesPerLeaf = result.leafCount ? (double)result.storedEntries / result.leafCount : 0;
        result.duplicationFactor = insertedCount ? (double)result.storedEntries / insertedCount : 0;
        return result;
    }

    // Writes a JSON array of nodes: [{"llx":..,"lly":..,"wx":..,"wy":..,"depth":..,"leaf":..,"n":..}, ...]
    void writeNodesJson(FILE* out) const {
        fprintf(out, "[");
        for (size_t nodeIdx = 0; nodeIdx < nodes.size(); ++nodeIdx) {
            const Node& node = nodes[nodeIdx];
            fprintf(out, "%s{\"llx\":%.6f,\"lly\":%.6f,\"wx\":%.6f,\"wy\":%.6f,\"depth\":%d,\"leaf\":%s,\"n\":%zu}",
                    nodeIdx ? "," : "", node.bounds.xMin, node.bounds.yMin, node.bounds.width(), node.bounds.height(), node.depth, node.isLeaf() ? "true" : "false",
                    node.shapeIds.size());
        }
        fprintf(out, "]");
    }

private:
    const vector<Shape>* allShapes;
    int leafCapacity, maxDepth;
    vector<Node> nodes;
    vector<unsigned> visitStamp;
    unsigned currentStamp = 0;
    long insertedCount = 0;

    // NOTE: nodes may reallocate during insertion, so never hold a Node& across a recursive call.
    void insertAt(int nodeIdx, int shapeId) {
        const Rect& shapeBox = (*allShapes)[shapeId].box;
        if (nodes[nodeIdx].isLeaf()) {
            nodes[nodeIdx].shapeIds.push_back(shapeId);
            if ((int)nodes[nodeIdx].shapeIds.size() > leafCapacity && nodes[nodeIdx].depth < maxDepth) split(nodeIdx);
            return;
        }
        for (int quadrant = 0; quadrant < 4; ++quadrant) {
            int childIdx = nodes[nodeIdx].children[quadrant];
            if (rectsTouch(nodes[childIdx].bounds, shapeBox)) insertAt(childIdx, shapeId);
        }
    }

    void split(int nodeIdx) {
        Rect bounds = nodes[nodeIdx].bounds;
        double midX = (bounds.xMin + bounds.xMax) / 2, midY = (bounds.yMin + bounds.yMax) / 2;
        int childDepth = nodes[nodeIdx].depth + 1;
        Rect quadrantBoxes[4] = {Rect{bounds.xMin, bounds.yMin, midX, midY}, Rect{midX, bounds.yMin, bounds.xMax, midY},
                     Rect{bounds.xMin, midY, midX, bounds.yMax}, Rect{midX, midY, bounds.xMax, bounds.yMax}};
        vector<int> shapeIds;
        shapeIds.swap(nodes[nodeIdx].shapeIds);
        for (int quadrant = 0; quadrant < 4; ++quadrant) {
            Node child;
            child.bounds = quadrantBoxes[quadrant];
            child.depth = childDepth;
            nodes[nodeIdx].children[quadrant] = (int)nodes.size();
            nodes.push_back(child);
        }
        for (int shapeId : shapeIds) {
            for (int quadrant = 0; quadrant < 4; ++quadrant) {
                int childIdx = nodes[nodeIdx].children[quadrant];
                if (rectsTouch(nodes[childIdx].bounds, (*allShapes)[shapeId].box)) insertAt(childIdx, shapeId);
            }
        }
    }

    template <class F>
    void queryAt(int nodeIdx, const Rect& region, F& visit) {
        const Node& node = nodes[nodeIdx];  // safe: no insertion happens during a query
        if (!rectsTouch(node.bounds, region)) return;
        if (node.isLeaf()) {
            for (int shapeId : node.shapeIds) {
                if (visitStamp[shapeId] == currentStamp) continue;
                visitStamp[shapeId] = currentStamp;
                if (rectsTouch((*allShapes)[shapeId].box, region)) visit(shapeId);
            }
            return;
        }
        for (int quadrant = 0; quadrant < 4; ++quadrant) queryAt(node.children[quadrant], region, visit);
    }
};