// GroundV3.cpp -- ground (substrate) capacitance, model v3 (GROUND_MODEL V3, GROUND_V3_FILE).
// Included by Pex_Test.cpp (unity build) after Interlayer.cpp (uses ILFinder).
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

struct G3Layer {
    bool ok = false;
    double H = 0, minSp = 0, cA = 0, cS = 0, cC = 0, capCov = 0.6, gapMin = 1.0, gapMax = 6.0;
    double c[14] = {0};
};

struct G3Tables {
    vector<G3Layer> L;
    double ds = 0.02;
    bool loaded = false;
};

inline bool loadGroundV3(const string& path, const vector<Layer>& layers, G3Tables& T) {
    ifstream f(path);
    if (!f) { fprintf(stderr, "error: cannot open GROUND_V3_FILE '%s'\n", path.c_str()); return false; }
    T.L.assign(layers.size(), G3Layer());
    string line; int ln = 0, blocks = 0; G3Layer* G = nullptr; bool coef = false;
    auto fail = [&](const string& m) { fprintf(stderr, "error: %s:%d: %s\n", path.c_str(), ln, m.c_str()); return false; };
    while (getline(f, line)) {
        ++ln;
        size_t h = line.find('#');
        if (h != string::npos) line.erase(h);
        istringstream ss(line);
        string kw;
        if (!(ss >> kw)) continue;
        if (kw == "DS" && !G) { if (!(ss >> T.ds) || T.ds <= 0) return fail("expected: DS <um>");
        } else if (kw == "GROUNDV3") {
            string n; ss >> n;
            int i = -1;
            for (size_t k = 0; k < layers.size(); ++k) if (layers[k].name == n) i = (int)k;
            if (i < 0) { fprintf(stderr, "warning: %s:%d: layer '%s' not in the tech file, skipped\n", path.c_str(), ln, n.c_str());
                         static G3Layer dummy; G = &dummy; *G = G3Layer(); coef = false; continue; }
            G = &T.L[i]; *G = G3Layer(); coef = false;
        } else if (!G) { return fail("'" + kw + "' outside a GROUNDV3 block");
        } else if (kw == "END") {
            if (G->H <= 0 || G->minSp <= 0 || !coef) return fail("GROUNDV3 needs H, MINSP and COEF");
            G->ok = true; G = nullptr; ++blocks;
        } else if (kw == "H") { ss >> G->H;
        } else if (kw == "MINSP") { ss >> G->minSp;
        } else if (kw == "CA") { ss >> G->cA;
        } else if (kw == "CS") { ss >> G->cS;
        } else if (kw == "CC") { ss >> G->cC;
        } else if (kw == "CAPCOV") { ss >> G->capCov;
        } else if (kw == "GAPMIN") { ss >> G->gapMin;
        } else if (kw == "GAPMAX") { ss >> G->gapMax;
        } else if (kw == "COEF") {
            for (int k = 0; k < 14; ++k) if (!(ss >> G->c[k])) return fail("COEF needs 14 numbers");
            coef = true;
        } else return fail("unknown keyword '" + kw + "'");
    }
    if (G) return fail("GROUNDV3 without END");
    if (!blocks) return fail("no GROUNDV3 blocks");
    T.loaded = true;
    return true;
}

// ---- exact areas on a compressed grid -------------------------------------------------------------------------
struct G3Grid {
    vector<double> xs, ys;
    void build(const vector<const vector<Rect>*>& sets) {
        xs.clear(); ys.clear();
        for (auto* s : sets) for (const Rect& r : *s) { xs.push_back(r.x1); xs.push_back(r.x2); ys.push_back(r.y1); ys.push_back(r.y2); }
        sort(xs.begin(), xs.end()); xs.erase(unique(xs.begin(), xs.end()), xs.end());
        sort(ys.begin(), ys.end()); ys.erase(unique(ys.begin(), ys.end()), ys.end());
    }
    int nx() const { return max(0, (int)xs.size() - 1); }
    int ny() const { return max(0, (int)ys.size() - 1); }
    // cell coverage by rects (every rect edge is a grid line)
    vector<char> cover(const vector<Rect>& rects) const {
        int X = nx(), Y = ny();
        vector<int> d((size_t)(X + 1) * (Y + 1), 0);
        auto at = [&](int i, int j) -> int& { return d[(size_t)i * (Y + 1) + j]; };
        for (const Rect& r : rects) {
            int i1 = (int)(lower_bound(xs.begin(), xs.end(), r.x1) - xs.begin());
            int i2 = (int)(lower_bound(xs.begin(), xs.end(), r.x2) - xs.begin());
            int j1 = (int)(lower_bound(ys.begin(), ys.end(), r.y1) - ys.begin());
            int j2 = (int)(lower_bound(ys.begin(), ys.end(), r.y2) - ys.begin());
            if (i2 <= i1 || j2 <= j1) continue;
            at(i1, j1) += 1; at(i2, j1) -= 1; at(i1, j2) -= 1; at(i2, j2) += 1;
        }
        vector<char> c((size_t)X * Y, 0);
        for (int i = 0; i <= X; ++i)
            for (int j = 0; j <= Y; ++j) {
                int v = at(i, j);
                if (i) v += at(i - 1, j);
                if (j) v += at(i, j - 1);
                if (i && j) v -= at(i - 1, j - 1);
                at(i, j) = v;
                if (i < X && j < Y) c[(size_t)i * Y + j] = v > 0;
            }
        return c;
    }
    double cell(int i, int j) const { return (xs[i + 1] - xs[i]) * (ys[j + 1] - ys[j]); }
};

static vector<Rect> g3Clip(const vector<Rect>& v, const Rect& b) {
    vector<Rect> o;
    for (const Rect& r : v) {
        Rect c{max(r.x1, b.x1), max(r.y1, b.y1), min(r.x2, b.x2), min(r.y2, b.y2)};
        if (c.x2 > c.x1 && c.y2 > c.y1) o.push_back(c);
    }
    return o;
}

struct G3Feat { double A = 0, P = 0, rs = 0, rb = 0, ra = 0, gap = 0; int K = 0; };

// features of one piece C; others / below / above already clipped to the grown bounding box
static G3Feat g3Features(const vector<Rect>& C, const vector<Rect>& others, const vector<Rect>& below,
                         const vector<Rect>& above, double H, double s, double ds) {
    G3Feat f;
    // outline, area and convex corners of the union of C
    G3Grid g; g.build({&C});
    vector<char> in = g.cover(C);
    int X = g.nx(), Y = g.ny();
    auto I = [&](int i, int j) -> bool { return i >= 0 && j >= 0 && i < X && j < Y && in[(size_t)i * Y + j]; };
    struct Seg { double x1, y1, x2, y2; };
    vector<Seg> segs;
    for (int i = 0; i < X; ++i) for (int j = 0; j < Y; ++j) if (I(i, j)) f.A += g.cell(i, j);
    for (int i = 0; i <= X; ++i) for (int j = 0; j < Y; ++j)        // vertical boundary lines x = xs[i]
        if (I(i - 1, j) != I(i, j)) segs.push_back({g.xs[i], g.ys[j], g.xs[i], g.ys[j + 1]});
    for (int i = 0; i < X; ++i) for (int j = 0; j <= Y; ++j)        // horizontal boundary lines y = ys[j]
        if (I(i, j - 1) != I(i, j)) segs.push_back({g.xs[i], g.ys[j], g.xs[i + 1], g.ys[j]});
    for (int i = 0; i <= X; ++i) for (int j = 0; j <= Y; ++j)
        if ((int)I(i - 1, j - 1) + (int)I(i, j - 1) + (int)I(i - 1, j) + (int)I(i, j) == 1) ++f.K;
    for (auto& a : segs) f.P += fabs(a.x2 - a.x1) + fabs(a.y2 - a.y1);
    // footprint coverages
    vector<Rect> Gr;
    for (const Rect& r : C) Gr.push_back(r.expanded(H));
    {
        G3Grid q; q.build({&Gr, &C, &others});
        vector<char> F = q.cover(Gr), c = q.cover(C), o = q.cover(others);
        double aR = 0, aO = 0;
        for (int i = 0; i < q.nx(); ++i) for (int j = 0; j < q.ny(); ++j) {
            size_t k = (size_t)i * q.ny() + j;
            if (F[k] && !c[k]) { double a = q.cell(i, j); aR += a; if (o[k]) aO += a; }
        }
        f.rs = aR > 0 ? aO / aR : 0.0;
    }
    auto fpCov = [&](const vector<Rect>& v) {
        if (v.empty()) return 0.0;
        G3Grid q; q.build({&Gr, &v});
        vector<char> F = q.cover(Gr), b = q.cover(v);
        double aF = 0, aB = 0;
        for (int i = 0; i < q.nx(); ++i) for (int j = 0; j < q.ny(); ++j) {
            size_t k = (size_t)i * q.ny() + j;
            if (F[k]) { double a = q.cell(i, j); aF += a; if (b[k]) aB += a; }
        }
        return aF > 0 ? aB / aF : 0.0;
    };
    f.rb = fpCov(below);
    f.ra = fpCov(above);
    // mean gap along the outline
    double sw = 0, sd = 0;
    for (auto& a : segs) {
        double L = fabs(a.x2 - a.x1) + fabs(a.y2 - a.y1);
        int n = max(1, (int)ceil(L / ds - 1e-9));
        for (int k = 0; k < n; ++k) {
            double t = (k + 0.5) / n, px = a.x1 + (a.x2 - a.x1) * t, py = a.y1 + (a.y2 - a.y1) * t;
            double best = H;
            for (const Rect& r : others) {
                double dx = max(max(r.x1 - px, 0.0), px - r.x2), dy = max(max(r.y1 - py, 0.0), py - r.y2);
                double d = sqrt(dx * dx + dy * dy);
                if (d < best) best = d;
            }
            sd += best * (L / n); sw += L / n;
        }
    }
    f.gap = sw > 0 ? sd / sw / s : H / s;
    return f;
}

static double g3S(const G3Layer& G, const G3Feat& f) {
    double rs = min(f.rs, G.capCov), rb = min(f.rb, G.capCov), ra = min(f.ra, G.capCov);
    double g = log(min(G.gapMax, max(G.gapMin, f.gap)));
    double x[14] = {1, rs, rs * rs, rb, rb * rb, ra, ra * ra, rs * rb, rs * ra, rb * ra, g, g * rs, g * rb, g * ra};
    double e = 0;
    for (int k = 0; k < 14; ++k) e += G.c[k] * x[k];
    return min(1.0, exp(e));
}

// reflection of r across the die edges: mx, my in {-1, 0, 1} (left/none/right, bottom/none/top)
static Rect g3Mirror(const Rect& r, const Rect& die, int mx, int my) {
    Rect o = r;
    if (mx == -1) { o.x1 = 2 * die.x1 - r.x2; o.x2 = 2 * die.x1 - r.x1; }
    if (mx == 1) { o.x1 = 2 * die.x2 - r.x2; o.x2 = 2 * die.x2 - r.x1; }
    if (my == -1) { o.y1 = 2 * die.y1 - r.y2; o.y2 = 2 * die.y1 - r.y1; }
    if (my == 1) { o.y1 = 2 * die.y2 - r.y2; o.y2 = 2 * die.y2 - r.y1; }
    return o;
}

struct G3Stats { long pieces = 0; double total = 0, sumIso = 0; };
G3Stats gG3;

// ground per net (fF); stats = add to gG3
inline vector<double> computeGroundV3(const G3Tables& T, const vector<Layer>& layers, const vector<Segment>& segs,
                                      const ILFinder& find, const Rect& die, bool mirror, int nNets, bool stats) {
    vector<double> out(nNets, 0.0);
    static const char* dbg = getenv("GROUND_DEBUG");
    int nL = (int)layers.size();
    // metal on a layer within box b: real shapes (ids sorted) and mirror images, all clipped to b
    auto gather = [&](int layer, const Rect& b, const vector<char>* skip, vector<Rect>& dst) {
        vector<int> ids;
        find(layer, b, [&](int id) { ids.push_back(id); });
        sort(ids.begin(), ids.end());
        vector<Rect> raw;
        for (int id : ids) if (!skip || !(*skip)[id]) raw.push_back(segs[id].box);
        if (mirror)
            for (int mx = -1; mx <= 1; ++mx) for (int my = -1; my <= 1; ++my) {
                if (!mx && !my) continue;
                Rect q = g3Mirror(b, die, mx, my);     // shapes whose image falls in b lie in the image of b
                vector<int> mi;
                find(layer, q, [&](int id) { mi.push_back(id); });
                sort(mi.begin(), mi.end());
                for (int id : mi) raw.push_back(g3Mirror(segs[id].box, die, mx, my));
            }
        vector<Rect> c = g3Clip(raw, b);
        dst.insert(dst.end(), c.begin(), c.end());
    };
    vector<char> own(segs.size(), 0);
    for (int l = 0; l < nL && l < (int)T.L.size(); ++l) {
        const G3Layer& G = T.L[l];
        if (!G.ok) continue;
        vector<int> ids;
        for (const Segment& s : segs) if (s.layer == l && s.box.x2 > s.box.x1 && s.box.y2 > s.box.y1) ids.push_back(s.id);
        // pieces: same-net shapes that touch or overlap (union-find over tree neighbours)
        unordered_map<int, int> par;
        for (int id : ids) par[id] = id;
        function<int(int)> root = [&](int a) { while (par[a] != a) { par[a] = par[par[a]]; a = par[a]; } return a; };
        for (int id : ids) {
            const Segment& s = segs[id];
            find(l, s.box, [&](int o) {
                if (o != id && segs[o].net == s.net && par.count(o) && overlapsClosed(segs[o].box, s.box)) {
                    int a = root(id), b = root(o);
                    if (a != b) par[max(a, b)] = min(a, b);
                }
            });
        }
        map<int, vector<int>> pieces;                      // keyed by smallest id: deterministic order
        for (int id : ids) pieces[root(id)].push_back(id);
        for (auto& pc : pieces) {
            vector<int>& m = pc.second;
            sort(m.begin(), m.end());
            vector<Rect> C;
            Rect bb{1e300, 1e300, -1e300, -1e300};
            for (int id : m) {
                C.push_back(segs[id].box);
                Rect g = segs[id].box.expanded(G.H);
                bb.x1 = min(bb.x1, g.x1); bb.y1 = min(bb.y1, g.y1); bb.x2 = max(bb.x2, g.x2); bb.y2 = max(bb.y2, g.y2);
            }
            for (int id : m) own[id] = 1;
            vector<Rect> others, below, above;
            gather(l, bb, &own, others);
            for (int id : m) own[id] = 0;
            for (int lb = 0; lb < l; ++lb) gather(lb, bb, nullptr, below);
            if (l + 1 < nL) gather(l + 1, bb, nullptr, above);
            G3Feat f = g3Features(C, others, below, above, G.H, G.minSp, T.ds);
            double iso = G.cA * f.A + G.cS * f.P + G.cC * f.K;
            double S = g3S(G, f), v = iso * S;
            int net = segs[m[0]].net;
            if (net >= 0 && net < nNets) out[net] += v;
            if (stats) { ++gG3.pieces; gG3.total += v; gG3.sumIso += iso; }
            if (dbg && stats)
                fprintf(stderr, "G3DBG net %d layer %s shapes %zu area %.5f outline %.5f corners %d rs %.4f rb %.4f ra %.4f "
                        "gap %.4f iso %.6f S %.5f -> %.6f\n", net, layers[l].name.c_str(), m.size(), f.A, f.P, f.K,
                        f.rs, f.rb, f.ra, f.gap, iso, S, v);
        }
    }
    return out;
}