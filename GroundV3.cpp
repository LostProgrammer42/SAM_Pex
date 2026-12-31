// GroundV3.cpp -- ground (substrate) capacitance, model v3 (GROUND_MODEL V3, GROUND_V3_FILE).
// Included by Pex_Test.cpp (unity build) after Pair_Types.cpp (uses ShapeFinder).
//
// Per connected piece of a net on a layer (its rectangles that touch or overlap), everything exact on rectangles:
//   ground = (CA * area + CS * outline + CC * convex corners) * S,   S = min(1, exp(c . x))
//   x = 1, rs, rs^2, rb, rb^2, ra, ra^2, rs*rb, rs*ra, rb*ra, g, g*rs, g*rb, g*ra
//   F  = the piece's rectangles, each grown by H (the layer's height above the substrate) on all four sides
//   rs = other same-layer metal in F outside the piece / area(F minus the piece)
//   rb = metal of ALL lower layers in F / area(F);  ra = metal of the layer just above in F / area(F)
//   g  = log(clamp(gap, GAPMIN, GAPMAX)), gap = mean over the outline (sampled every DS um) of the distance to the
//        nearest other same-layer rectangle, capped at H, divided by MINSP
// "Other metal" = every rectangle not in the piece (other nets and other pieces of the same net) and, with
// GROUND_MIRROR ON, the 8 mirror images of the die area's contents across its edges and corners (all nets, the
// piece included) -- the surroundings the FastCap2 reference used (realistic metal past a window's edge).
// The same definitions are in Cap_Table_Generator/ground_shape.py, which the model was fitted with.
#pragma once

struct GroundLayerModel {
    bool loaded = false;
    double heightAboveSubstrate = 0, minSpacing = 0, coefArea = 0, coefOutline = 0, coefCorner = 0, coverageCap = 0.6, gapMin = 1.0, gapMax = 6.0;
    double shieldCoefs[14] = {0};
    bool sqrtFeatures = false;   // FEATURES SQRT (Dec 28): sqrt of the coverages in place of the coverages, coverages in
                                 // place of their squares (S falls steeply at low coverage on the real Sky130 stack)
};

struct GroundTables {
    vector<GroundLayerModel> byLayer;
    double outlineStep = 0.02;
    bool loaded = false;
};

inline bool loadGroundModel(const string& path, const vector<Layer>& layers, GroundTables& tables) {
    ifstream file(path);
    if (!file) { fprintf(stderr, "error: cannot open GROUND_V3_FILE '%s'\n", path.c_str()); return false; }
    tables.byLayer.assign(layers.size(), GroundLayerModel());
    string line; int lineNumber = 0, blockCount = 0; GroundLayerModel* current = nullptr; bool haveCoefs = false;
    auto fail = [&](const string& message) { fprintf(stderr, "error: %s:%d: %s\n", path.c_str(), lineNumber, message.c_str()); return false; };
    while (getline(file, line)) {
        ++lineNumber;
        size_t commentStart = line.find('#');
        if (commentStart != string::npos) line.erase(commentStart);
        istringstream lineStream(line);
        string keyword;
        if (!(lineStream >> keyword)) continue;
        if (keyword == "DS" && !current) { if (!(lineStream >> tables.outlineStep) || tables.outlineStep <= 0) return fail("expected: DS <um>");
        } else if (keyword == "GROUNDV3") {
            string layerName; lineStream >> layerName;
            int layerIdx = -1;
            for (size_t idx = 0; idx < layers.size(); ++idx) if (layers[idx].name == layerName) layerIdx = (int)idx;
            if (layerIdx < 0) { fprintf(stderr, "warning: %s:%d: layer '%s' not in the tech file, skipped\n", path.c_str(), lineNumber, layerName.c_str());
                         static GroundLayerModel skippedLayer; current = &skippedLayer; *current = GroundLayerModel(); haveCoefs = false; continue; }
            current = &tables.byLayer[layerIdx]; *current = GroundLayerModel(); haveCoefs = false;
        } else if (!current) { return fail("'" + keyword + "' outside a GROUNDV3 block");
        } else if (keyword == "END") {
            if (current->heightAboveSubstrate <= 0 || current->minSpacing <= 0 || !haveCoefs) return fail("GROUNDV3 needs H, MINSP and COEF");
            current->loaded = true; current = nullptr; ++blockCount;
        } else if (keyword == "H") { lineStream >> current->heightAboveSubstrate;
        } else if (keyword == "MINSP") { lineStream >> current->minSpacing;
        } else if (keyword == "CA") { lineStream >> current->coefArea;
        } else if (keyword == "CS") { lineStream >> current->coefOutline;
        } else if (keyword == "CC") { lineStream >> current->coefCorner;
        } else if (keyword == "CAPCOV") { lineStream >> current->coverageCap;
        } else if (keyword == "GAPMIN") { lineStream >> current->gapMin;
        } else if (keyword == "GAPMAX") { lineStream >> current->gapMax;
        } else if (keyword == "FEATURES") { string kind; lineStream >> kind; if (kind != "SQRT" && kind != "LINEAR") return fail("expected: FEATURES SQRT|LINEAR"); current->sqrtFeatures = (kind == "SQRT");
        } else if (keyword == "COEF") {
            for (int idx = 0; idx < 14; ++idx) if (!(lineStream >> current->shieldCoefs[idx])) return fail("COEF needs 14 numbers");
            haveCoefs = true;
        } else return fail("unknown keyword '" + keyword + "'");
    }
    if (current) return fail("GROUNDV3 without END");
    if (!blockCount) return fail("no GROUNDV3 blocks");
    tables.loaded = true;
    return true;
}

// ---- exact areas on a compressed grid -------------------------------------------------------------------------
struct CompressedGrid {
    vector<double> xLines, yLines;
    void build(const vector<const vector<Rect>*>& rectSets) {
        xLines.clear(); yLines.clear();
        for (auto* rectSet : rectSets) for (const Rect& rect : *rectSet) { xLines.push_back(rect.xMin); xLines.push_back(rect.xMax); yLines.push_back(rect.yMin); yLines.push_back(rect.yMax); }
        sort(xLines.begin(), xLines.end()); xLines.erase(unique(xLines.begin(), xLines.end()), xLines.end());
        sort(yLines.begin(), yLines.end()); yLines.erase(unique(yLines.begin(), yLines.end()), yLines.end());
    }
    int cellCountX() const { return max(0, (int)xLines.size() - 1); }
    int cellCountY() const { return max(0, (int)yLines.size() - 1); }
    // cell coverage by rects (every rect edge is a grid line)
    vector<char> coverage(const vector<Rect>& rects) const {
        int nxCells = cellCountX(), nyCells = cellCountY();
        vector<int> diff((size_t)(nxCells + 1) * (nyCells + 1), 0);
        auto diffAt = [&](int ix, int iy) -> int& { return diff[(size_t)ix * (nyCells + 1) + iy]; };
        for (const Rect& rect : rects) {
            int ixLow = (int)(lower_bound(xLines.begin(), xLines.end(), rect.xMin) - xLines.begin());
            int ixHigh = (int)(lower_bound(xLines.begin(), xLines.end(), rect.xMax) - xLines.begin());
            int iyLow = (int)(lower_bound(yLines.begin(), yLines.end(), rect.yMin) - yLines.begin());
            int iyHigh = (int)(lower_bound(yLines.begin(), yLines.end(), rect.yMax) - yLines.begin());
            if (ixHigh <= ixLow || iyHigh <= iyLow) continue;
            diffAt(ixLow, iyLow) += 1; diffAt(ixHigh, iyLow) -= 1; diffAt(ixLow, iyHigh) -= 1; diffAt(ixHigh, iyHigh) += 1;
        }
        vector<char> covered((size_t)nxCells * nyCells, 0);
        for (int ix = 0; ix <= nxCells; ++ix)
            for (int iy = 0; iy <= nyCells; ++iy) {
                int count = diffAt(ix, iy);
                if (ix) count += diffAt(ix - 1, iy);
                if (iy) count += diffAt(ix, iy - 1);
                if (ix && iy) count -= diffAt(ix - 1, iy - 1);
                diffAt(ix, iy) = count;
                if (ix < nxCells && iy < nyCells) covered[(size_t)ix * nyCells + iy] = count > 0;
            }
        return covered;
    }
    double cellArea(int ix, int iy) const { return (xLines[ix + 1] - xLines[ix]) * (yLines[iy + 1] - yLines[iy]); }
};

static vector<Rect> clipRects(const vector<Rect>& rects, const Rect& box) {
    vector<Rect> clipped;
    for (const Rect& rect : rects) {
        Rect clippedRect{max(rect.xMin, box.xMin), max(rect.yMin, box.yMin), min(rect.xMax, box.xMax), min(rect.yMax, box.yMax)};
        if (clippedRect.xMax > clippedRect.xMin && clippedRect.yMax > clippedRect.yMin) clipped.push_back(clippedRect);
    }
    return clipped;
}

struct PieceFeatures { double area = 0, outline = 0, sameLayerCover = 0, belowCover = 0, aboveCover = 0, meanGap = 0; int convexCorners = 0; };

// features of one piece C; others / below / above already clipped to the grown bounding box
static PieceFeatures pieceFeatures(const vector<Rect>& pieceRects, const vector<Rect>& others, const vector<Rect>& below,
                         const vector<Rect>& above, double height, double minSpacing, double step) {
    PieceFeatures feats;
    // outline, area and convex corners of the union of C
    CompressedGrid grid; grid.build({&pieceRects});
    vector<char> inside = grid.coverage(pieceRects);
    int nxCells = grid.cellCountX(), nyCells = grid.cellCountY();
    auto isInside = [&](int ix, int iy) -> bool { return ix >= 0 && iy >= 0 && ix < nxCells && iy < nyCells && inside[(size_t)ix * nyCells + iy]; };
    struct Edge { double startX, startY, endX, endY; };
    vector<Edge> outlineEdges;
    for (int ix = 0; ix < nxCells; ++ix) for (int iy = 0; iy < nyCells; ++iy) if (isInside(ix, iy)) feats.area += grid.cellArea(ix, iy);
    for (int ix = 0; ix <= nxCells; ++ix) for (int iy = 0; iy < nyCells; ++iy)        // vertical boundary lines x = xs[i]
        if (isInside(ix - 1, iy) != isInside(ix, iy)) outlineEdges.push_back({grid.xLines[ix], grid.yLines[iy], grid.xLines[ix], grid.yLines[iy + 1]});
    for (int ix = 0; ix < nxCells; ++ix) for (int iy = 0; iy <= nyCells; ++iy)        // horizontal boundary lines y = ys[j]
        if (isInside(ix, iy - 1) != isInside(ix, iy)) outlineEdges.push_back({grid.xLines[ix], grid.yLines[iy], grid.xLines[ix + 1], grid.yLines[iy]});
    for (int ix = 0; ix <= nxCells; ++ix) for (int iy = 0; iy <= nyCells; ++iy)
        if ((int)isInside(ix - 1, iy - 1) + (int)isInside(ix, iy - 1) + (int)isInside(ix - 1, iy) + (int)isInside(ix, iy) == 1) ++feats.convexCorners;
    for (auto& edge : outlineEdges) feats.outline += fabs(edge.endX - edge.startX) + fabs(edge.endY - edge.startY);
    // footprint coverages
    vector<Rect> grownRects;
    for (const Rect& rect : pieceRects) grownRects.push_back(rect.expanded(height));
    {
        CompressedGrid footGrid; footGrid.build({&grownRects, &pieceRects, &others});
        vector<char> inFootprint = footGrid.coverage(grownRects), inPiece = footGrid.coverage(pieceRects), inOthers = footGrid.coverage(others);
        double freeArea = 0, otherArea = 0;
        for (int ix = 0; ix < footGrid.cellCountX(); ++ix) for (int iy = 0; iy < footGrid.cellCountY(); ++iy) {
            size_t cellIdx = (size_t)ix * footGrid.cellCountY() + iy;
            if (inFootprint[cellIdx] && !inPiece[cellIdx]) { double cellArea = footGrid.cellArea(ix, iy); freeArea += cellArea; if (inOthers[cellIdx]) otherArea += cellArea; }
        }
        feats.sameLayerCover = freeArea > 0 ? otherArea / freeArea : 0.0;
    }
    auto footprintCoverage = [&](const vector<Rect>& rects) {
        if (rects.empty()) return 0.0;
        CompressedGrid footGrid; footGrid.build({&grownRects, &rects});
        vector<char> inFootprint = footGrid.coverage(grownRects), inRects = footGrid.coverage(rects);
        double footArea = 0, coveredArea = 0;
        for (int ix = 0; ix < footGrid.cellCountX(); ++ix) for (int iy = 0; iy < footGrid.cellCountY(); ++iy) {
            size_t cellIdx = (size_t)ix * footGrid.cellCountY() + iy;
            if (inFootprint[cellIdx]) { double cellArea = footGrid.cellArea(ix, iy); footArea += cellArea; if (inRects[cellIdx]) coveredArea += cellArea; }
        }
        return footArea > 0 ? coveredArea / footArea : 0.0;
    };
    feats.belowCover = footprintCoverage(below);
    feats.aboveCover = footprintCoverage(above);
    // mean gap along the outline
    double totalLength = 0, weightedGap = 0;
    for (auto& edge : outlineEdges) {
        double edgeLength = fabs(edge.endX - edge.startX) + fabs(edge.endY - edge.startY);
        int samples = max(1, (int)ceil(edgeLength / step - 1e-9));
        for (int sampleIdx = 0; sampleIdx < samples; ++sampleIdx) {
            double fraction = (sampleIdx + 0.5) / samples, sampleX = edge.startX + (edge.endX - edge.startX) * fraction, sampleY = edge.startY + (edge.endY - edge.startY) * fraction;
            double nearest = height;
            for (const Rect& rect : others) {
                double dx = max(max(rect.xMin - sampleX, 0.0), sampleX - rect.xMax), dy = max(max(rect.yMin - sampleY, 0.0), sampleY - rect.yMax);
                double distance = sqrt(dx * dx + dy * dy);
                if (distance < nearest) nearest = distance;
            }
            weightedGap += nearest * (edgeLength / samples); totalLength += edgeLength / samples;
        }
    }
    feats.meanGap = totalLength > 0 ? weightedGap / totalLength / minSpacing : height / minSpacing;
    return feats;
}

static double shieldFactor(const GroundLayerModel& model, const PieceFeatures& feats) {
    double cappedSame = min(feats.sameLayerCover, model.coverageCap), cappedBelow = min(feats.belowCover, model.coverageCap), cappedAbove = min(feats.aboveCover, model.coverageCap);
    double logGap = log(min(model.gapMax, max(model.gapMin, feats.meanGap)));
    double terms[14] = {1, cappedSame, cappedSame * cappedSame, cappedBelow, cappedBelow * cappedBelow, cappedAbove, cappedAbove * cappedAbove, cappedSame * cappedBelow, cappedSame * cappedAbove, cappedBelow * cappedAbove, logGap, logGap * cappedSame, logGap * cappedBelow, logGap * cappedAbove};
    if (model.sqrtFeatures) {
        double rootSame = sqrt(cappedSame), rootBelow = sqrt(cappedBelow), rootAbove = sqrt(cappedAbove);
        double rootTerms[14] = {1, rootSame, cappedSame, rootBelow, cappedBelow, rootAbove, cappedAbove, rootSame * rootBelow, rootSame * rootAbove, rootBelow * rootAbove, logGap, logGap * rootSame, logGap * rootBelow, logGap * rootAbove};
        for (int idx = 0; idx < 14; ++idx) terms[idx] = rootTerms[idx];
    }
    double exponent = 0;
    for (int idx = 0; idx < 14; ++idx) exponent += model.shieldCoefs[idx] * terms[idx];
    return min(1.0, exp(exponent));
}

// reflection of r across the die edges: mx, my in {-1, 0, 1} (left/none/right, bottom/none/top)
static Rect mirrorRect(const Rect& rect, const Rect& die, int mirrorX, int mirrorY) {
    Rect mirrored = rect;
    if (mirrorX == -1) { mirrored.xMin = 2 * die.xMin - rect.xMax; mirrored.xMax = 2 * die.xMin - rect.xMin; }
    if (mirrorX == 1) { mirrored.xMin = 2 * die.xMax - rect.xMax; mirrored.xMax = 2 * die.xMax - rect.xMin; }
    if (mirrorY == -1) { mirrored.yMin = 2 * die.yMin - rect.yMax; mirrored.yMax = 2 * die.yMin - rect.yMin; }
    if (mirrorY == 1) { mirrored.yMin = 2 * die.yMax - rect.yMax; mirrored.yMax = 2 * die.yMax - rect.yMin; }
    return mirrored;
}

struct GroundStats { long pieceCount = 0; double totalFF = 0, isolatedFF = 0; };
GroundStats groundStats;

// ground per net (fF); stats = add to gG3
// Nets whose own ground is not computed (empty = all are): the SUPPLY nets of a pins file.  Their metal still shields
// the other nets; only their own value is left at 0.  On a whole chip a supply rail and the filler cells on it are one
// huge piece, and the SPEF does not contain supply nets.
static vector<char> groundSkipNet;
// GROUND_UNCOUNTED ON (Dec 29): only metal that pex counts coupling to shields the substrate -- the layer just below /
// above where it overlaps the piece grown by the vertical gap between the two layers, and same-layer metal.  Lower
// layers 2+ down, and lower / upper metal beside the piece, take field the solver gives them but pex has no coupling
// term for (the near-miss and skip-layer cases): with this on, that share stays with ground instead of vanishing.
// Off (default) = every layer below and the layer above inside the footprint, as the fit's studies measure it.
static bool groundOnlyCounted = false;
// GROUND_SECTION (Dec 31): a piece longer than 1.5 x this (um) gets its shielding factor from T x T sections of itself (0 = off).
// The ground fit is on 1 - 3 um wires; one S from features averaged over a long piece lets a little metal anywhere along it
// shield the whole piece (caravel wb_clk_i, 1,305 um: S 0.43 for the whole piece, ~0.70 for 30 um parts of it).
static double groundSectionSize = 0;

inline vector<double> computeGround(const GroundTables& tables, const vector<Layer>& layers, const vector<Shape>& shapes,
                                      const ShapeFinder& findNearby, const Rect& die, bool mirror, int netCount, bool collectStats) {
    vector<double> groundOfNet(netCount, 0.0);
    static const char* debugEnv = getenv("GROUND_DEBUG");
    int layerCount = (int)layers.size();
    // metal on a layer within box b: real shapes (ids sorted) and mirror images, all clipped to b
    auto gatherMetal = [&](int layer, const Rect& box, const vector<char>* skipShapes, vector<Rect>& dest) {
        vector<int> shapeIds;
        findNearby(layer, box, [&](int shapeId) { shapeIds.push_back(shapeId); });
        sort(shapeIds.begin(), shapeIds.end());
        vector<Rect> rects;
        for (int shapeId : shapeIds) if (!skipShapes || !(*skipShapes)[shapeId]) rects.push_back(shapes[shapeId].box);
        if (mirror)
            for (int mirrorX = -1; mirrorX <= 1; ++mirrorX) for (int mirrorY = -1; mirrorY <= 1; ++mirrorY) {
                if (!mirrorX && !mirrorY) continue;
                Rect mirroredBox = mirrorRect(box, die, mirrorX, mirrorY);     // shapes whose image falls in b lie in the image of b
                vector<int> mirroredIds;
                findNearby(layer, mirroredBox, [&](int shapeId) { mirroredIds.push_back(shapeId); });
                sort(mirroredIds.begin(), mirroredIds.end());
                for (int shapeId : mirroredIds) rects.push_back(mirrorRect(shapes[shapeId].box, die, mirrorX, mirrorY));
            }
        vector<Rect> clipped = clipRects(rects, box);
        dest.insert(dest.end(), clipped.begin(), clipped.end());
    };
    vector<char> inCurrentPiece(shapes.size(), 0);
    for (int layerIdx = 0; layerIdx < layerCount && layerIdx < (int)tables.byLayer.size(); ++layerIdx) {
        const GroundLayerModel& model = tables.byLayer[layerIdx];
        if (!model.loaded) continue;
        vector<int> shapeIds;
        for (const Shape& shape : shapes) if (shape.layer == layerIdx && !shape.insideOwnWire && shape.box.xMax > shape.box.xMin && shape.box.yMax > shape.box.yMin) shapeIds.push_back(shape.id);
        // pieces: same-net shapes that touch or overlap (union-find over tree neighbours)
        unordered_map<int, int> parent;
        for (int shapeId : shapeIds) parent[shapeId] = shapeId;
        function<int(int)> findRoot = [&](int item) { while (parent[item] != item) { parent[item] = parent[parent[item]]; item = parent[item]; } return item; };
        for (int shapeId : shapeIds) {
            const Shape& shape = shapes[shapeId];
            findNearby(layerIdx, shape.box, [&](int otherId) {
                if (otherId != shapeId && shapes[otherId].net == shape.net && parent.count(otherId) && rectsTouch(shapes[otherId].box, shape.box)) {
                    int rootA = findRoot(shapeId), rootB = findRoot(otherId);
                    if (rootA != rootB) parent[max(rootA, rootB)] = min(rootA, rootB);
                }
            });
        }
        map<int, vector<int>> piecesByRoot;                      // keyed by smallest id: deterministic order
        for (int shapeId : shapeIds) piecesByRoot[findRoot(shapeId)].push_back(shapeId);
        for (auto& piece : piecesByRoot) {
            vector<int>& memberIds = piece.second;
            int pieceNet = shapes[memberIds[0]].net;
            if (pieceNet >= 0 && pieceNet < (int)groundSkipNet.size() && groundSkipNet[pieceNet]) continue;   // supply net (--pins): not needed
            sort(memberIds.begin(), memberIds.end());
            vector<Rect> pieceRects;
            Rect grownBounds{1e300, 1e300, -1e300, -1e300};
            for (int shapeId : memberIds) {
                pieceRects.push_back(shapes[shapeId].box);
                Rect grown = shapes[shapeId].box.expanded(model.heightAboveSubstrate);
                grownBounds.xMin = min(grownBounds.xMin, grown.xMin); grownBounds.yMin = min(grownBounds.yMin, grown.yMin); grownBounds.xMax = max(grownBounds.xMax, grown.xMax); grownBounds.yMax = max(grownBounds.yMax, grown.yMax);
            }
            for (int shapeId : memberIds) inCurrentPiece[shapeId] = 1;
            vector<Rect> others, below, above;
            gatherMetal(layerIdx, grownBounds, &inCurrentPiece, others);
            for (int shapeId : memberIds) inCurrentPiece[shapeId] = 0;
            if (!groundOnlyCounted) {
                for (int belowLayer = 0; belowLayer < layerIdx; ++belowLayer) gatherMetal(belowLayer, grownBounds, nullptr, below);
                if (layerIdx + 1 < layerCount) gatherMetal(layerIdx + 1, grownBounds, nullptr, above);
            } else {
                auto keepNear = [&](vector<Rect>& rects, double reach) {   // rects overlapping a piece rectangle grown by reach
                    vector<Rect> kept;
                    for (const Rect& rect : rects)
                        for (const Rect& own : pieceRects) {
                            Rect near = own.expanded(reach);
                            if (rect.xMin < near.xMax && rect.xMax > near.xMin && rect.yMin < near.yMax && rect.yMax > near.yMin) { kept.push_back(rect); break; }
                        }
                    rects.swap(kept);
                };
                if (layerIdx > 0) {
                    gatherMetal(layerIdx - 1, grownBounds, nullptr, below);
                    keepNear(below, layers[layerIdx].zBottom - (layers[layerIdx - 1].zBottom + layers[layerIdx - 1].thickness));
                }
                if (layerIdx + 1 < layerCount) {
                    gatherMetal(layerIdx + 1, grownBounds, nullptr, above);
                    keepNear(above, layers[layerIdx + 1].zBottom - (layers[layerIdx].zBottom + layers[layerIdx].thickness));
                }
            }
            PieceFeatures feats = pieceFeatures(pieceRects, others, below, above, model.heightAboveSubstrate, model.minSpacing, tables.outlineStep);
            double isolatedFF = model.coefArea * feats.area + model.coefOutline * feats.outline + model.coefCorner * feats.convexCorners;
            double shield = shieldFactor(model, feats), pieceFF = isolatedFF * shield;
            // GROUND_SECTION <um> (Dec 31; 0 = off, the default; --ground-section=um): the shielding factor S of a long piece
            // from its own sections (T x T tiles, T ~ the fit's 1-3 um wires) instead of from features averaged over the whole
            // piece; the piece's ground = its isolated value x the sections' S averaged with their isolated values as weights.
            const double sectionSize = groundSectionSize;
            Rect pieceBox{1e300, 1e300, -1e300, -1e300};
            for (const Rect& r : pieceRects) { pieceBox.xMin = min(pieceBox.xMin, r.xMin); pieceBox.yMin = min(pieceBox.yMin, r.yMin); pieceBox.xMax = max(pieceBox.xMax, r.xMax); pieceBox.yMax = max(pieceBox.yMax, r.yMax); }
            if (sectionSize > 0 && max(pieceBox.xMax - pieceBox.xMin, pieceBox.yMax - pieceBox.yMin) > 1.5 * sectionSize) {
                double weightSum = 0, shieldSum = 0;
                int nx = max(1, (int)ceil((pieceBox.xMax - pieceBox.xMin) / sectionSize - 1e-9)), ny = max(1, (int)ceil((pieceBox.yMax - pieceBox.yMin) / sectionSize - 1e-9));
                double tx = (pieceBox.xMax - pieceBox.xMin) / nx, ty = (pieceBox.yMax - pieceBox.yMin) / ny;   // equal tiles of at most T
                double h = model.heightAboveSubstrate;
                for (int ix = 0; ix < nx; ++ix)
                    for (int iy = 0; iy < ny; ++iy) {
                        Rect tile{pieceBox.xMin + ix * tx, pieceBox.yMin + iy * ty, ix == nx - 1 ? pieceBox.xMax : pieceBox.xMin + (ix + 1) * tx, iy == ny - 1 ? pieceBox.yMax : pieceBox.yMin + (iy + 1) * ty};
                        vector<Rect> secRects = clipRects(pieceRects, tile);
                        if (secRects.empty()) continue;
                        Rect secGrown{1e300, 1e300, -1e300, -1e300};
                        for (const Rect& r : secRects) { Rect g = r.expanded(h); secGrown.xMin = min(secGrown.xMin, g.xMin); secGrown.yMin = min(secGrown.yMin, g.yMin); secGrown.xMax = max(secGrown.xMax, g.xMax); secGrown.yMax = max(secGrown.yMax, g.yMax); }
                        vector<Rect> sOthers, sBelow, sAbove;
                        for (int shapeId : memberIds) inCurrentPiece[shapeId] = 1;
                        gatherMetal(layerIdx, secGrown, &inCurrentPiece, sOthers);
                        for (int shapeId : memberIds) inCurrentPiece[shapeId] = 0;
                        if (!groundOnlyCounted) {
                            for (int belowLayer = 0; belowLayer < layerIdx; ++belowLayer) gatherMetal(belowLayer, secGrown, nullptr, sBelow);
                            if (layerIdx + 1 < layerCount) gatherMetal(layerIdx + 1, secGrown, nullptr, sAbove);
                        } else {
                            auto keepNearSec = [&](vector<Rect>& rects, double reach) {
                                vector<Rect> kept;
                                for (const Rect& rect : rects)
                                    for (const Rect& own : secRects) {
                                        Rect near = own.expanded(reach);
                                        if (rect.xMin < near.xMax && rect.xMax > near.xMin && rect.yMin < near.yMax && rect.yMax > near.yMin) { kept.push_back(rect); break; }
                                    }
                                rects.swap(kept);
                            };
                            if (layerIdx > 0) { gatherMetal(layerIdx - 1, secGrown, nullptr, sBelow); keepNearSec(sBelow, layers[layerIdx].zBottom - (layers[layerIdx - 1].zBottom + layers[layerIdx - 1].thickness)); }
                            if (layerIdx + 1 < layerCount) { gatherMetal(layerIdx + 1, secGrown, nullptr, sAbove); keepNearSec(sAbove, layers[layerIdx + 1].zBottom - (layers[layerIdx].zBottom + layers[layerIdx].thickness)); }
                        }
                        PieceFeatures sf = pieceFeatures(secRects, sOthers, sBelow, sAbove, h, model.minSpacing, tables.outlineStep);
                        double w = model.coefArea * sf.area + model.coefOutline * sf.outline + model.coefCorner * sf.convexCorners;
                        weightSum += w; shieldSum += w * shieldFactor(model, sf);
                    }
                if (weightSum > 0) { shield = shieldSum / weightSum; pieceFF = isolatedFF * shield; }
            }
            int net = shapes[memberIds[0]].net;
            if (net >= 0 && net < netCount) groundOfNet[net] += pieceFF;
            if (collectStats) { ++groundStats.pieceCount; groundStats.totalFF += pieceFF; groundStats.isolatedFF += isolatedFF; }
            if (debugEnv && collectStats)
                fprintf(stderr, "G3DBG net %d layer %s shapes %zu area %.5f outline %.5f corners %d rs %.4f rb %.4f ra %.4f "
                        "gap %.4f iso %.6f S %.5f -> %.6f\n", net, layers[layerIdx].name.c_str(), memberIds.size(), feats.area, feats.outline, feats.convexCorners,
                        feats.sameLayerCover, feats.belowCover, feats.aboveCover, feats.meanGap, isolatedFF, shield, pieceFF);
        }
    }
    return groundOfNet;
}