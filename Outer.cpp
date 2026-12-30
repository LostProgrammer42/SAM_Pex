// Outer.cpp -- same-layer coupling of a pair with metal on the OUTER sides of its two wires (SAMELAYER_OUTER).
// Included by Pex_Test.cpp after Ends.cpp.
//
// Why (Dec 29): the captable is solved on two wires with nothing beside them.  In a bus, the wire beyond A (on the
// side away from B) and the wire beyond B pull field away from the A-B pair: on the Sky130 stack one minimum-gap
// neighbour on one outer side takes 5-8% off C_AB, one on each side about 11% (fsv; FastCap2 agrees within 1% on
// the pairs it was checked on).  Without this term every adjacent pair in a dense met1 bus came out 12-15% high.
//
// What: for each wire of a facing pair, the facing run is split by the nearest same-layer shape (another net) on the
// wire's outer side, within the table's reach; each part gets the factor f(s, g) for its outer gap g (1 where
// nothing is within reach), and the wire's factor is the run-weighted mean.  C_AB is multiplied by fA * fB.
//
// Table (SAMELAYER_OUTER_FILE):
//   OUTER <layer>              rows: <s / minimum spacing> <g / minimum spacing> <factor>, a full grid
//     KBELOW <k>  KABOVE <k>   optional: share of the reduction a solid plane on the layer below / above removes;
//                              with metal density d there, the reduction is scaled by (1 - k (1 - exp(-6.6 d))) each
//   END
// Interpolated in log(s) and log(g); s clamped to the grid; g below the grid's first column clamped; past the last
// column the factor goes back to 1 linearly in log(g), reaching 1 at twice the last column.
#pragma once

inline double unionAreaInside(const vector<Rect>& rects, const Rect& region);   // Pex_Test.cpp

struct OuterTable {
    vector<double> spacings, gaps;          // in units of the layer's minimum spacing, increasing
    vector<vector<double>> factor;          // [spacing][gap]
    double kBelow = 0, kAbove = 0;          // KBELOW / KABOVE: share of the reduction a solid plane below / above takes away
};
struct OuterTables {
    bool loaded = false;
    map<int, OuterTable> byLayer;
};
static OuterTables outerTables;

inline bool loadOuterTable(const string& path, const vector<Layer>& layers, OuterTables& tables) {
    ifstream in(path);
    if (!in) { fprintf(stderr, "error: cannot open SAMELAYER_OUTER_FILE %s\n", path.c_str()); return false; }
    string line; int lineNo = 0; int layerIdx = -1;
    map<pair<double, double>, double> rows;
    double pendingKBelow = 0, pendingKAbove = 0;
    auto finish = [&]() -> bool {
        set<double> sSet, gSet;
        for (auto& row : rows) { sSet.insert(row.first.first); gSet.insert(row.first.second); }
        OuterTable table; table.spacings.assign(sSet.begin(), sSet.end()); table.gaps.assign(gSet.begin(), gSet.end());
        table.kBelow = pendingKBelow; table.kAbove = pendingKAbove;
        for (double s : table.spacings) {
            vector<double> line_;
            for (double g : table.gaps) {
                auto found = rows.find({s, g});
                if (found == rows.end()) { fprintf(stderr, "error: %s: OUTER %s is not a full grid (s %g g %g missing)\n", path.c_str(), layers[layerIdx].name.c_str(), s, g); return false; }
                line_.push_back(found->second);
            }
            table.factor.push_back(line_);
        }
        tables.byLayer[layerIdx] = table;
        rows.clear(); layerIdx = -1;
        return true;
    };
    while (getline(in, line)) {
        ++lineNo;
        size_t hash = line.find('#'); if (hash != string::npos) line = line.substr(0, hash);
        istringstream stream(line); string keyword;
        if (!(stream >> keyword)) continue;
        if (keyword == "OUTER") {
            string name; stream >> name;
            layerIdx = -1;
            for (size_t k = 0; k < layers.size(); ++k) if (layers[k].name == name) layerIdx = (int)k;
            if (layerIdx < 0) { fprintf(stderr, "error: %s line %d: unknown layer %s\n", path.c_str(), lineNo, name.c_str()); return false; }
            pendingKBelow = pendingKAbove = 0;
        } else if (keyword == "KBELOW" || keyword == "KABOVE") {
            double k;
            if (layerIdx < 0 || !(stream >> k) || k < 0 || k > 1) { fprintf(stderr, "error: %s line %d: expected %s <0..1> inside an OUTER block\n", path.c_str(), lineNo, keyword.c_str()); return false; }
            (keyword == "KBELOW" ? pendingKBelow : pendingKAbove) = k;
        } else if (keyword == "END") {
            if (layerIdx < 0) { fprintf(stderr, "error: %s line %d: END without OUTER\n", path.c_str(), lineNo); return false; }
            if (!finish()) return false;
        } else {
            if (layerIdx < 0) { fprintf(stderr, "error: %s line %d: row outside an OUTER block\n", path.c_str(), lineNo); return false; }
            double s = stod(keyword), g, f;
            if (!(stream >> g >> f) || !(s > 0) || !(g > 0) || !(f > 0)) { fprintf(stderr, "error: %s line %d: expected <s> <g> <factor>, all > 0\n", path.c_str(), lineNo); return false; }
            rows[{s, g}] = f;
        }
    }
    tables.loaded = true;
    return true;
}

// f(s, g), s and g in units of the minimum spacing
inline double outerFactorAt(const OuterTable& table, double s, double g) {
    auto bracket = [](const vector<double>& grid, double value, size_t& idx, double& frac) {
        double v = log(max(value, 1e-9));
        if (grid.size() == 1 || v <= log(grid.front())) { idx = 0; frac = 0; return; }
        if (v >= log(grid.back())) { idx = grid.size() - 2; frac = 1; return; }
        idx = 0; while (idx + 2 < grid.size() && v > log(grid[idx + 1])) ++idx;
        frac = (v - log(grid[idx])) / (log(grid[idx + 1]) - log(grid[idx]));
    };
    size_t is, ig; double fs, fg;
    bracket(table.spacings, s, is, fs);
    size_t isNext = min(is + 1, table.spacings.size() - 1);
    double gLast = table.gaps.back();
    double gUse = min(g, gLast);
    bracket(table.gaps, gUse, ig, fg);
    size_t igNext = min(ig + 1, table.gaps.size() - 1);
    auto at = [&](size_t a, size_t b) { return table.factor[a][b]; };
    double value = (1 - fs) * ((1 - fg) * at(is, ig) + fg * at(is, igNext)) + fs * ((1 - fg) * at(isNext, ig) + fg * at(isNext, igNext));
    if (g > gLast) {                     // back to 1 at twice the last column
        double t = min(1.0, log(g / gLast) / log(2.0));
        value = value + (1 - value) * t;
    }
    return value;
}

// run-weighted outer factor of `wire` in its pair with `other` over the facing run [runLow, runHigh]
inline double outerFactorOfWire(const vector<Shape>& shapes, const ShapeFinder& findNearby, const Tech& tech, const OuterTable& table,
                                const Shape& wire, const Shape& other, bool runAlongY, double runLow, double runHigh, double spacing) {
    const double tol = 1e-6;
    double minSp = tech.layers[wire.layer].minSpacing;
    double reach = 2 * table.gaps.back() * minSp;
    double wireLow = runAlongY ? wire.box.xMin : wire.box.yMin, wireHigh = runAlongY ? wire.box.xMax : wire.box.yMax;
    double otherLow = runAlongY ? other.box.xMin : other.box.yMin;
    bool farSideIsHigh = otherLow < wireLow;
    double bandLow = farSideIsHigh ? wireHigh : wireLow - reach, bandHigh = farSideIsHigh ? wireHigh + reach : wireLow;
    Rect searchBox = runAlongY ? Rect{bandLow, runLow, bandHigh, runHigh} : Rect{runLow, bandLow, runHigh, bandHigh};
    vector<array<double, 3>> candidates;   // gap, along low, along high
    findNearby(wire.layer, searchBox, [&](int shapeId) {
        if (shapeId == wire.id || shapeId == other.id) return;
        const Shape& shape = shapes[shapeId];
        if (shape.net == wire.net) return;
        const Rect& box = shape.box;
        double acrossLow = runAlongY ? box.xMin : box.yMin, acrossHigh = runAlongY ? box.xMax : box.yMax;
        double alongLow = max(runLow, runAlongY ? box.yMin : box.xMin), alongHigh = min(runHigh, runAlongY ? box.yMax : box.xMax);
        if (alongHigh <= alongLow + tol) return;
        double gap = farSideIsHigh ? acrossLow - wireHigh : wireLow - acrossHigh;
        if (gap < tol || gap > reach) return;
        candidates.push_back({gap, alongLow, alongHigh});
    });
    double run = runHigh - runLow;
    if (run <= tol || candidates.empty()) return 1.0;
    sort(candidates.begin(), candidates.end());
    vector<pair<double, double>> covered;  // disjoint, sorted
    double weighted = 0, coveredLength = 0;
    for (auto& cand : candidates) {
        // the parts of [lo, hi] not yet covered
        vector<pair<double, double>> parts{{cand[1], cand[2]}};
        for (auto& cv : covered) {
            vector<pair<double, double>> next;
            for (auto& part : parts) {
                if (cv.second <= part.first || cv.first >= part.second) { next.push_back(part); continue; }
                if (cv.first > part.first) next.push_back({part.first, cv.first});
                if (cv.second < part.second) next.push_back({cv.second, part.second});
            }
            parts.swap(next);
        }
        double f = outerFactorAt(table, spacing / minSp, cand[0] / minSp);
        for (auto& part : parts) {
            double len = part.second - part.first;
            if (len <= tol) continue;
            weighted += f * len; coveredLength += len;
            covered.push_back(part);
        }
        sort(covered.begin(), covered.end());
    }
    return (weighted + (run - coveredLength)) / run;
}

// C_AB multiplier of a same-layer facing pair: fA * fB (1 if the layer has no OUTER block)
inline double outerPairFactor(const vector<Shape>& shapes, const ShapeFinder& findNearby, const Tech& tech, const Shape& shapeA, const Shape& shapeB) {
    if (!outerTables.loaded || shapeA.layer != shapeB.layer) return 1.0;
    auto found = outerTables.byLayer.find(shapeA.layer);
    if (found == outerTables.byLayer.end()) return 1.0;
    double gapX = max(shapeA.box.xMin, shapeB.box.xMin) - min(shapeA.box.xMax, shapeB.box.xMax);
    double gapY = max(shapeA.box.yMin, shapeB.box.yMin) - min(shapeA.box.yMax, shapeB.box.yMax);
    bool gapInX;
    double spacing, runLow, runHigh;
    if (gapX > GEOM_EPS && gapY < -GEOM_EPS) { gapInX = true; spacing = gapX; runLow = max(shapeA.box.yMin, shapeB.box.yMin); runHigh = min(shapeA.box.yMax, shapeB.box.yMax); }
    else if (gapY > GEOM_EPS && gapX < -GEOM_EPS) { gapInX = false; spacing = gapY; runLow = max(shapeA.box.xMin, shapeB.box.xMin); runHigh = min(shapeA.box.xMax, shapeB.box.xMax); }
    else return 1.0;
    bool runAlongY = gapInX;   // gap across x -> the run goes along y
    const OuterTable& table = found->second;
    // metal on the layers just below / above, over (A's far edge .. B's far edge) x run, as CAP_ENV measures it; a
    // plane there takes most of the outer neighbours' effect away (fsv, met1: one plane ~half, both ~all)
    int layerIdx = shapeA.layer, layerCount = (int)tech.layers.size();
    double acrossLow = gapInX ? min(shapeA.box.xMin, shapeB.box.xMin) : min(shapeA.box.yMin, shapeB.box.yMin);
    double acrossHigh = gapInX ? max(shapeA.box.xMax, shapeB.box.xMax) : max(shapeA.box.yMax, shapeB.box.yMax);
    Rect region = gapInX ? Rect{acrossLow, runLow, acrossHigh, runHigh} : Rect{runLow, acrossLow, runHigh, acrossHigh};
    auto density = [&](int other) {
        if (other < 0 || other >= layerCount) return 0.0;
        vector<Rect> rects;
        findNearby(other, region, [&](int shapeId) { rects.push_back(shapes[shapeId].box); });
        double area = (region.xMax - region.xMin) * (region.yMax - region.yMin);
        return area > 0 ? min(1.0, unionAreaInside(rects, region) / area) : 0.0;
    };
    double effBelow = 1 - exp(-6.6 * density(layerIdx - 1)), effAbove = 1 - exp(-6.6 * density(layerIdx + 1));
    double keep = (1 - table.kBelow * effBelow) * (1 - table.kAbove * effAbove);   // share of the reduction left
    double fA = outerFactorOfWire(shapes, findNearby, tech, table, shapeA, shapeB, runAlongY, runLow, runHigh, spacing);
    double fB = outerFactorOfWire(shapes, findNearby, tech, table, shapeB, shapeA, runAlongY, runLow, runHigh, spacing);
    return (1 - (1 - fA) * keep) * (1 - (1 - fB) * keep);
}