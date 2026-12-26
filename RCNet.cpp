// RCNet.cpp -- turn every connected piece into a resistor network (R only for now).
// Included by Pex_Test.cpp (unity build) after Connectivity.cpp.
//
// Model
//   * A wire is its centreline + width. R of a stretch = rsheet * length / width.
//   * A wire is cut at: both ends, every point where another shape of the same piece touches it
//     (the closest point of this wire's centreline to that shape), and every MAX_SEG_LEN.
//   * Each cut is a node; the resistor between two neighbouring cuts is one stretch of wire.
//   * Touching wires (same layer) share a node. A via pad shares a node with the wire it touches;
//     the via itself is a single resistor between its pads (CUT_R / ncuts).
//   * A turn is therefore just a junction node with one resistor on each leg, centre to centre
//     (the corner square is counted as a full square; a real corner is ~0.56).
#pragma once

struct RCNode {
    int id = -1;
    double x = 0, y = 0;  // um
    int layer = -1;
    int net = -1;
    int pieceId = -1;
};

struct Resistor {
    int nodeA = -1, nodeB = -1;                       // node ids
    double ohms = 0;
    int wireShapeId = -1;                             // wire segment this stretch belongs to, -1 for a via
    int viaIndex = -1;                             // via instance for a via resistor, else -1
    double startX = 0, startY = 0, endX = 0, endY = 0;    // where it sits on the layout (wire stretch ends / via pad centres)
    double length = 0, width = 0;                // um, wires only
    int layer = -1;
};

// A coupling capacitor between two resistor nodes of different nets. One coupling pair is spread over
// several of these (pi style: half of a run's C at each end), so the caps of one pair add up to its C.
struct Capacitor {
    int nodeA = -1, nodeB = -1;   // node ids
    double capFF = 0;
    int pairIndex = -1;        // index into the extractor's pair list
    char kind = 's';      // 's' sidewall (same layer), 'o' overlap (adjacent layers)
};

struct RCNetwork {
    vector<RCNode> nodes;
    vector<Resistor> resistors;
    vector<Capacitor> capacitors;
    int zeroResistanceWires = 0;  // wire stretches on layers with no RSHEET
    int sliverCapCount = 0;  // facing runs shorter than MIN_RUN, attached to existing nodes
};

namespace rcdetail {
// closest point on an axis-parallel centreline [(x1,y1)-(x2,y2)] to point (px,py)
inline void closestPointOnLine(const Shape& wire, double pointX, double pointY, double& outX, double& outY) {
    outX = min(max(pointX, wire.lineStartX), wire.lineEndX);
    outY = min(max(pointY, wire.lineStartY), wire.lineEndY);
}
// closest point on wire a's centreline to wire b's centreline (both axis-parallel)
inline void closestPointToWire(const Shape& wire, const Shape& other, double& outX, double& outY) {
    if (other.direction == 'N') { closestPointOnLine(wire, other.lineStartX, other.lineStartY, outX, outY); return; }
    // the pair of closest points of two axis-parallel segments: clamp each coordinate range against the other
    auto closestInRange = [](double lowA, double highA, double lowB, double highB) {
        // coordinate on segment 1 closest to segment 2's range
        double overlapLow = max(lowA, lowB), overlapHigh = min(highA, highB);
        if (overlapLow <= overlapHigh) return 0.5 * (overlapLow + overlapHigh);          // ranges overlap: any point; take the middle of the overlap
        return highA < lowB ? highA : lowA;                 // disjoint: nearest end
    };
    outX = closestInRange(wire.lineStartX, wire.lineEndX, other.lineStartX, other.lineEndX);
    outY = closestInRange(wire.lineStartY, wire.lineEndY, other.lineStartY, other.lineEndY);
}
}  // namespace rcdetail

inline RCNetwork buildRCNetwork(const Design& design, const Tech& tech, const Connectivity& conn, const vector<ShapePair>& pairs) {
    RCNetwork network;
    const double SAME_POINT_EPS = 1e-7;

    // ---- raw nodes: (segment, coordinate along it) ----
    struct RawNode { int shapeId; double x, y; };
    vector<RawNode> rawNodes;
    vector<vector<int>> cutsOnWire(design.shapes.size());  // per wire: raw node ids on it (sorted later)
    vector<int> rawNodeOfPad(design.shapes.size(), -1);       // per via pad: its raw node
    vector<pair<int, int>> mergedRawPairs;

    auto addRawNode = [&](int shapeId, double x, double y) {
        rawNodes.push_back({shapeId, x, y});
        return (int)rawNodes.size() - 1;
    };
    auto cutWireAt = [&](int wireId, double x, double y) {  // reuse an existing cut within EPS, else make one
        for (int rawId : cutsOnWire[wireId])
            if (fabs(rawNodes[rawId].x - x) < SAME_POINT_EPS && fabs(rawNodes[rawId].y - y) < SAME_POINT_EPS) return rawId;
        int rawId = addRawNode(wireId, x, y);
        cutsOnWire[wireId].push_back(rawId);
        return rawId;
    };

    for (const Shape& shape : design.shapes) {
        if (shape.isVia) { rawNodeOfPad[shape.id] = addRawNode(shape.id, shape.lineStartX, shape.lineStartY); continue; }
        if (shape.direction == 'N') continue;
        cutWireAt(shape.id, shape.lineStartX, shape.lineStartY);
        cutWireAt(shape.id, shape.lineEndX, shape.lineEndY);
    }

    // ---- junctions: touching shapes of the same piece ----
    for (int pieceId = 0; pieceId < conn.pieceCount; ++pieceId) {
        const auto& pieceShapes = conn.shapesOfPiece[pieceId];
        for (size_t idxA = 0; idxA < pieceShapes.size(); ++idxA)
            for (size_t idxB = idxA + 1; idxB < pieceShapes.size(); ++idxB) {
                const Shape& shapeA = design.shapes[pieceShapes[idxA]];
                const Shape& shapeB = design.shapes[pieceShapes[idxB]];
                if (shapeA.layer != shapeB.layer || !rectsShareAreaOrEdge(shapeA.box, shapeB.box)) continue;
                if (shapeA.isVia && shapeB.isVia) continue;  // pads of different vias: joined only if a wire links them
                int rawA = -1, rawB = -1;
                double x, y;
                if (!shapeA.isVia) { rcdetail::closestPointToWire(shapeA, shapeB, x, y); rawA = cutWireAt(shapeA.id, x, y); } else rawA = rawNodeOfPad[shapeA.id];
                if (!shapeB.isVia) { rcdetail::closestPointToWire(shapeB, shapeA, x, y); rawB = cutWireAt(shapeB.id, x, y); } else rawB = rawNodeOfPad[shapeB.id];
                mergedRawPairs.push_back({rawA, rawB});
            }
    }

    // ---- coupling caps: cut the wires where a coupling run starts / stops, and hang the caps there ----
    // Each side of a pair gets "attachment" nodes: a wire running ALONG the run gets one at each end of the run
    // (so the cap is pi-shaped over that stretch); a wire whose END faces the other wire (or a via pad) gets a single
    // node at that end. Two ends each: aligned (same direction) pairs lo-lo and hi-hi get half each, crossing wires
    // get a quarter on each of the four combinations. One end: it pairs with both ends of the other, half each.
    struct PendingCap { int rawA, rawB; double capFF; int pairIndex; char kind; };
    vector<PendingCap> pendingCaps;
    auto cutWireAlong = [&](const Shape& wire, double position) {
        double wireStart = wire.direction == 'H' ? wire.lineStartX : wire.lineStartY, wireEnd = wire.direction == 'H' ? wire.lineEndX : wire.lineEndY;
        position = min(max(position, wireStart), wireEnd);
        if (tech.minRunLength > 0) {  // MIN_RUN: a cut closer than that to an existing one (a wire end, a junction) reuses it,
            int nearbyCut = -1;   // so a run boundary never makes a resistor shorter than MIN_RUN
            double bestDistance = tech.minRunLength - 1e-9;
            for (int rawId : cutsOnWire[wire.id]) {
                double distance = fabs((wire.direction == 'H' ? rawNodes[rawId].x : rawNodes[rawId].y) - position);
                if (distance < bestDistance) { bestDistance = distance; nearbyCut = rawId; }
            }
            if (nearbyCut >= 0) return nearbyCut;
        }
        return wire.direction == 'H' ? cutWireAt(wire.id, position, wire.lineStartY) : cutWireAt(wire.id, wire.lineStartX, position);
    };
    auto attachNodes = [&](const Shape& wire, const Shape& other, double runStart, double runEnd, bool isSidewall, char gapAxis) {
        vector<int> nodes;  // raw node ids
        if (wire.isVia || wire.direction == 'N') { nodes.push_back(rawNodeOfPad[wire.id]); return nodes; }
        bool runsAlongWire = isSidewall ? ((wire.direction == 'V' && gapAxis == 'x') || (wire.direction == 'H' && gapAxis == 'y'))
                         : true;  // overlap pairs: always use the wire's own axis
        if (runsAlongWire) {
            nodes.push_back(cutWireAlong(wire, runStart));
            nodes.push_back(cutWireAlong(wire, runEnd));
        } else if (gapAxis == 'x') {  // H wire, other shape to its left or right: use the end that faces it
            bool wireIsLeftOfOther = wire.box.xMax <= other.box.xMin + GEOM_EPS;
            nodes.push_back(wireIsLeftOfOther ? cutWireAt(wire.id, wire.lineEndX, wire.lineEndY) : cutWireAt(wire.id, wire.lineStartX, wire.lineStartY));
        } else {  // V wire, other shape above or below
            bool wireIsBelowOther = wire.box.yMax <= other.box.yMin + GEOM_EPS;
            nodes.push_back(wireIsBelowOther ? cutWireAt(wire.id, wire.lineEndX, wire.lineEndY) : cutWireAt(wire.id, wire.lineStartX, wire.lineStartY));
        }
        return nodes;
    };
    auto spreadCap = [&](const vector<int>& nodesA, const vector<int>& nodesB, bool sameDirection, double capFF, int pairIndex, char kind) {
        if (nodesA.size() == 2 && nodesB.size() == 2) {
            if (sameDirection) {
                pendingCaps.push_back({nodesA[0], nodesB[0], capFF / 2, pairIndex, kind});
                pendingCaps.push_back({nodesA[1], nodesB[1], capFF / 2, pairIndex, kind});
            } else {
                for (int attachA : nodesA) for (int attachB : nodesB) pendingCaps.push_back({attachA, attachB, capFF / 4, pairIndex, kind});
            }
        } else if (nodesA.size() == 1 && nodesB.size() == 1) {
            pendingCaps.push_back({nodesA[0], nodesB[0], capFF, pairIndex, kind});
        } else {
            const vector<int>& singleSide = nodesA.size() == 1 ? nodesA : nodesB;
            const vector<int>& doubleSide = nodesA.size() == 1 ? nodesB : nodesA;
            for (int attachB : doubleSide) pendingCaps.push_back({singleSide[0], attachB, capFF / 2, pairIndex, kind});
        }
    };
    struct Sliver { int pairIndex; double runMiddle; double capFF; };  // a facing run shorter than MIN_RUN
    vector<Sliver> slivers;
    for (size_t pairIndex = 0; pairIndex < pairs.size(); ++pairIndex) {
        const ShapePair& pairRec = pairs[pairIndex];
        const Shape& shapeA = design.shapes[pairRec.shapeA];
        const Shape& shapeB = design.shapes[pairRec.shapeB];
        if (pairRec.coupling.sidewallFF > 0) {
            for (const SidewallPiece& piece : pairRec.geom.pieces) {
                // With MAX_SEG_LEN the piece is cut into equal parts no longer than that, on BOTH wires, and each part
                // gets its own pi: the capacitance is spread along the run the way the resistance is, not parked at the ends.
                double pieceLength = piece.runEnd - piece.runStart;
                if (piece.capFF <= 0 || pieceLength <= 0) continue;
                if (tech.minRunLength > 0 && pieceLength < tech.minRunLength) {  // a sliver: no cuts of its own, attached to existing nodes later
                    slivers.push_back({(int)pairIndex, 0.5 * (piece.runStart + piece.runEnd), piece.capFF});
                    continue;
                }
                int partCount = tech.maxResistorLength > 0 ? max(1, (int)ceil(pieceLength / tech.maxResistorLength - 1e-9)) : 1;
                for (int partIdx = 0; partIdx < partCount; ++partIdx) {
                    double partStart = piece.runStart + pieceLength * partIdx / partCount, partEnd = piece.runStart + pieceLength * (partIdx + 1) / partCount;
                    double partCapFF = piece.capFF * (partEnd - partStart) / pieceLength;
                    vector<int> nodesA = attachNodes(shapeA, shapeB, partStart, partEnd, true, pairRec.geom.facingAxis);
                    vector<int> nodesB = attachNodes(shapeB, shapeA, partStart, partEnd, true, pairRec.geom.facingAxis);
                    spreadCap(nodesA, nodesB, shapeA.direction == shapeB.direction, partCapFF, (int)pairIndex, 's');
                }
            }
        }
        if (pairRec.coupling.overlapFF > 0) {  // crossing / overlapping wires on adjacent layers: overlap rectangle = slab x/y range
            auto overlapRange = [&](const Shape& wire) {
                return wire.direction == 'V' ? make_pair(pairRec.geom.slabYMin, pairRec.geom.slabYMax) : make_pair(pairRec.geom.slabXMin, pairRec.geom.slabXMax);
            };
            auto rangeA = overlapRange(shapeA), rangeB = overlapRange(shapeB);
            vector<int> nodesA = attachNodes(shapeA, shapeB, rangeA.first, rangeA.second, false, 'z');
            vector<int> nodesB = attachNodes(shapeB, shapeA, rangeB.first, rangeB.second, false, 'z');
            spreadCap(nodesA, nodesB, shapeA.direction == shapeB.direction, pairRec.coupling.overlapFF, (int)pairIndex, 'o');
        }
    }

    // ---- MAX_SEG_LEN: extra cuts ----
    if (tech.maxResistorLength > 0) {
        for (const Shape& shape : design.shapes) {
            if (shape.isVia || shape.direction == 'N') continue;
            vector<double> cutPositions;  // coordinate along the wire of each cut
            for (int rawId : cutsOnWire[shape.id]) cutPositions.push_back(shape.direction == 'H' ? rawNodes[rawId].x : rawNodes[rawId].y);
            sort(cutPositions.begin(), cutPositions.end());
            vector<double> extraCuts;
            for (size_t idx = 0; idx + 1 < cutPositions.size(); ++idx) {
                double spanLength = cutPositions[idx + 1] - cutPositions[idx];
                int partCount = (int)ceil(spanLength / tech.maxResistorLength - 1e-9);
                for (int partIdx = 1; partIdx < partCount; ++partIdx) extraCuts.push_back(cutPositions[idx] + spanLength * partIdx / partCount);
            }
            for (double cutPos : extraCuts) {
                if (shape.direction == 'H') cutWireAt(shape.id, cutPos, shape.lineStartY); else cutWireAt(shape.id, shape.lineStartX, cutPos);
            }
        }
    }

    // ---- MIN_RUN: slivers. A run shorter than MIN_RUN would cost two cuts a hair apart (a tiny useless resistor),
    // so it makes none: its capacitance goes as ONE cap between the node already nearest to the middle of the
    // sliver on each wire (a wire whose end faces the other uses that end). The total is unchanged.
    for (const Sliver& sliver : slivers) {
        const ShapePair& pairRec = pairs[sliver.pairIndex];
        const Shape& shapeA = design.shapes[pairRec.shapeA];
        const Shape& shapeB = design.shapes[pairRec.shapeB];
        auto nearestNodes = [&](const Shape& wire, const Shape& other) {
            bool runsAlongWire = (wire.direction == 'V' && pairRec.geom.facingAxis == 'x') || (wire.direction == 'H' && pairRec.geom.facingAxis == 'y');
            if (wire.isVia || wire.direction == 'N' || !runsAlongWire) return attachNodes(wire, other, sliver.runMiddle, sliver.runMiddle, true, pairRec.geom.facingAxis);
            int bestRaw = -1;
            double bestDistance = 1e30;
            for (int rawId : cutsOnWire[wire.id]) {
                double distance = fabs((wire.direction == 'H' ? rawNodes[rawId].x : rawNodes[rawId].y) - sliver.runMiddle);
                if (distance < bestDistance) { bestDistance = distance; bestRaw = rawId; }
            }
            return vector<int>{bestRaw};
        };
        vector<int> nodesA = nearestNodes(shapeA, shapeB), nodesB = nearestNodes(shapeB, shapeA);
        spreadCap(nodesA, nodesB, shapeA.direction == shapeB.direction, sliver.capFF, sliver.pairIndex, 's');
        ++network.sliverCapCount;
    }

    // ---- via resistors, or a merge if the via has no cut resistance ----
    struct ViaEdge { int viaIndex, rawA, rawB; double ohms; };
    vector<ViaEdge> viaEdges;
    for (const Via& via : design.vias) {
        for (size_t idx = 1; idx < via.padShapeIds.size(); ++idx) {
            int rawA = rawNodeOfPad[via.padShapeIds[idx - 1]], rawB = rawNodeOfPad[via.padShapeIds[idx]];
            double ohms = (via.cutCount > 0 && tech.viaCutResistance.count(via.cutLayer)) ? tech.viaCutResistance.at(via.cutLayer) / via.cutCount : 0;
            if (ohms > 0) viaEdges.push_back({via.id, rawA, rawB, ohms});
            else mergedRawPairs.push_back({rawA, rawB});
        }
    }

    // ---- collapse merged raw nodes ----
    UnionFind unionFind((int)rawNodes.size());
    for (auto& mergePair : mergedRawPairs) unionFind.unite(mergePair.first, mergePair.second);
    vector<int> finalNodeOfRaw(rawNodes.size(), -1);
    for (int rawId = 0; rawId < (int)rawNodes.size(); ++rawId) {
        int rootRaw = unionFind.findRoot(rawId);
        if (finalNodeOfRaw[rootRaw] < 0) {
            RCNode node;
            node.id = (int)network.nodes.size();
            node.x = rawNodes[rootRaw].x;
            node.y = rawNodes[rootRaw].y;
            node.layer = design.shapes[rawNodes[rootRaw].shapeId].layer;
            node.net = design.shapes[rawNodes[rootRaw].shapeId].net;
            node.pieceId = conn.pieceOfShape[rawNodes[rootRaw].shapeId];
            network.nodes.push_back(node);
            finalNodeOfRaw[rootRaw] = node.id;
        }
        finalNodeOfRaw[rawId] = finalNodeOfRaw[rootRaw];
    }

    // ---- wire resistors ----
    for (const Shape& shape : design.shapes) {
        if (shape.isVia || shape.direction == 'N') continue;
        vector<int> sortedCuts = cutsOnWire[shape.id];
        auto positionAlong = [&](int rawId) { return shape.direction == 'H' ? rawNodes[rawId].x : rawNodes[rawId].y; };
        sort(sortedCuts.begin(), sortedCuts.end(), [&](int left, int right) { return positionAlong(left) < positionAlong(right); });
        double sheetRes = tech.layers[shape.layer].sheetResistance;
        if (sheetRes <= 0) ++network.zeroResistanceWires;
        for (size_t idx = 0; idx + 1 < sortedCuts.size(); ++idx) {
            Resistor resistor;
            resistor.nodeA = finalNodeOfRaw[sortedCuts[idx]];
            resistor.nodeB = finalNodeOfRaw[sortedCuts[idx + 1]];
            resistor.length = positionAlong(sortedCuts[idx + 1]) - positionAlong(sortedCuts[idx]);
            resistor.width = shape.width;
            resistor.ohms = sheetRes * resistor.length / shape.width;
            resistor.wireShapeId = shape.id;
            resistor.layer = shape.layer;
            resistor.startX = rawNodes[sortedCuts[idx]].x; resistor.startY = rawNodes[sortedCuts[idx]].y;
            resistor.endX = rawNodes[sortedCuts[idx + 1]].x; resistor.endY = rawNodes[sortedCuts[idx + 1]].y;
            network.resistors.push_back(resistor);
        }
    }
    for (auto& edge : viaEdges) {
        Resistor resistor;
        resistor.nodeA = finalNodeOfRaw[edge.rawA];
        resistor.nodeB = finalNodeOfRaw[edge.rawB];
        resistor.ohms = edge.ohms;
        resistor.viaIndex = edge.viaIndex;
        resistor.layer = design.shapes[rawNodes[edge.rawA].shapeId].layer;
        resistor.startX = rawNodes[edge.rawA].x; resistor.startY = rawNodes[edge.rawA].y;
        resistor.endX = rawNodes[edge.rawB].x; resistor.endY = rawNodes[edge.rawB].y;
        network.resistors.push_back(resistor);
    }
    map<tuple<int, int, int, char>, int> capIndexByKey;  // caps between the same two nodes from the same pair add up
    for (auto& pendingCap : pendingCaps) {
        int nodeA = finalNodeOfRaw[pendingCap.rawA], nodeB = finalNodeOfRaw[pendingCap.rawB];
        auto capKey = make_tuple(min(nodeA, nodeB), max(nodeA, nodeB), pendingCap.pairIndex, pendingCap.kind);
        auto existingCap = capIndexByKey.find(capKey);
        if (existingCap != capIndexByKey.end()) { network.capacitors[existingCap->second].capFF += pendingCap.capFF; continue; }
        Capacitor cap;
        cap.nodeA = nodeA;
        cap.nodeB = nodeB;
        cap.capFF = pendingCap.capFF;
        cap.pairIndex = pendingCap.pairIndex;
        cap.kind = pendingCap.kind;
        capIndexByKey[capKey] = (int)network.capacitors.size();
        network.capacitors.push_back(cap);
    }
    return network;
}

// The caps of the network must add up, per net pair, to what the extractor reported (sidewall and overlap separately).
inline bool checkCapsMatchCoupling(const Design& design, const RCNetwork& network, const CouplingMap& couplings, double* worstOut = nullptr) {
    map<NetPair, Coupling> capSumByNetPair;
    for (auto& cap : network.capacitors) {
        int netA = network.nodes[cap.nodeA].net, netB = network.nodes[cap.nodeB].net;
        Coupling& pairSum = capSumByNetPair[NetPair(min(netA, netB), max(netA, netB))];
        (cap.kind == 's' ? pairSum.sidewallFF : pairSum.overlapFF) += cap.capFF;
    }
    double worstRelDiff = 0;
    bool ok = true;
    auto relativeDiff = [](double first, double second) { return fabs(first - second) / max(1e-30, max(fabs(first), fabs(second))); };
    for (auto& entry : couplings) {
        const Coupling& capSum = capSumByNetPair[entry.first];
        double sideDiff = entry.second.sidewallFF > 0 || capSum.sidewallFF > 0 ? relativeDiff(capSum.sidewallFF, entry.second.sidewallFF) : 0;
        double overlapDiff = entry.second.overlapFF > 0 || capSum.overlapFF > 0 ? relativeDiff(capSum.overlapFF, entry.second.overlapFF) : 0;
        worstRelDiff = max(worstRelDiff, max(sideDiff, overlapDiff));
    }
    for (auto& entry : capSumByNetPair) if (!couplings.count(entry.first) && (entry.second.sidewallFF > 0 || entry.second.overlapFF > 0)) { ok = false; worstRelDiff = 1; }
    if (worstRelDiff > 1e-9) ok = false;
    if (worstOut) *worstOut = worstRelDiff;
    (void)design;
    return ok;
}

// The resistor graph must hold together exactly as the connectivity says: one component per piece.
inline bool checkOneComponentPerPiece(const Design& design, const Connectivity& conn, const RCNetwork& network) {
    UnionFind unionFind((int)network.nodes.size());
    for (auto& resistor : network.resistors) unionFind.unite(resistor.nodeA, resistor.nodeB);
    vector<int> componentOfPiece(conn.pieceCount, -1);
    bool ok = true;
    for (auto& node : network.nodes) {
        int root = unionFind.findRoot(node.id);
        if (componentOfPiece[node.pieceId] < 0) componentOfPiece[node.pieceId] = root;
        else if (componentOfPiece[node.pieceId] != root) ok = false;  // a piece fell apart
    }
    set<int> usedComponents;
    for (int pieceId = 0; pieceId < conn.pieceCount; ++pieceId)
        if (componentOfPiece[pieceId] >= 0 && !usedComponents.insert(componentOfPiece[pieceId]).second) ok = false;  // two pieces merged
    (void)design;
    return ok;
}

inline void printRCNetwork(const Design& design, const Tech& tech, const RCNetwork& network) {
    printf("\nResistor network (R only): %zu nodes, %zu resistors\n", network.nodes.size(), network.resistors.size());
    if (network.zeroResistanceWires) printf("  warning: %d wire(s) on layers with no RSHEET have R = 0\n", network.zeroResistanceWires);
    for (size_t netId = 0; netId < design.netNames.size(); ++netId) {
        int nodeCount = 0, resistorCount = 0;
        double totalOhms = 0;
        for (auto& node : network.nodes) if (node.net == (int)netId) ++nodeCount;
        for (auto& resistor : network.resistors) if (network.nodes[resistor.nodeA].net == (int)netId) { ++resistorCount; totalOhms += resistor.ohms; }
        if (!nodeCount) continue;
        printf("  net %-8s %3d nodes %3d resistors  sum of all R = %.4f ohm\n", design.netNames[netId].c_str(), nodeCount, resistorCount, totalOhms);
    }
    printf("  coupling capacitors: %zu\n", network.capacitors.size());
    if (tech.minRunLength > 0) printf("  MIN_RUN %.4g um: %d facing run%s shorter than that attached to existing nodes (no cuts of their own)\n",
                             tech.minRunLength, network.sliverCapCount, network.sliverCapCount == 1 ? "" : "s");
    if (network.resistors.size() <= 40) {
        for (auto& resistor : network.resistors) {
            if (resistor.viaIndex >= 0) printf("    n%-3d -- n%-3d  %10.4f ohm   via %s\n", resistor.nodeA, resistor.nodeB, resistor.ohms, design.vias[resistor.viaIndex].name.c_str());
            else printf("    n%-3d -- n%-3d  %10.4f ohm   %s wire %d  L=%.3f W=%.3f\n", resistor.nodeA, resistor.nodeB, resistor.ohms,
                        tech.layers[resistor.layer].name.c_str(), resistor.wireShapeId, resistor.length, resistor.width);
        }
    }
}