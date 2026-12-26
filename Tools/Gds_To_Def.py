#!/usr/bin/env python3
"""SAMPEX full-geometry input from GDS: write the DEF pex reads (every piece of metal, as rectangles of a net).

Two modes:
  routed DEF + cell GDS   the router's wires and vias from the DEF, and inside every placed cell its real metal from
                          the cell GDS (pins, internal wiring, power rails), each piece given its net:
      python3 Gds_To_Def.py --layers Layer_Maps/Gds_Sky130.cfg --def routed.def --tech-lef tech.lef \\
                            --cells cells.gds [more.gds | folder ...] --out out.def
  complete GDS            one flattened layout (e.g. 6_final.gds or a test layout); nets are found from the metal and
                          its contacts and named from the text labels:
      python3 Gds_To_Def.py --layers Layer_Maps/Gds_Sky130.cfg --gds chip.gds [--top CELL] --out out.def

How a cell's metal gets its net (both modes): touching metal on one layer is one piece; a cut (contact / via) that
overlaps metal on its two layers joins them.  A piece with a label on it is named by the label:
  - a cell pin label (A, Y, ...) -> the DEF net connected to ( instance pin ) [routed mode]; else "<instance>/<pin>"
  - a POWER label (layer map: VPWR -> VDD, VGND -> VSS) -> that supply net, unless the DEF's SPECIALNETS
    connect ( * VPWR ) to another name
  - a top-level label [complete mode] -> its text
A piece without a label is a cell-internal net: "<instance>/n1", "<instance>/n2", ...  This is what LEF cannot give
(Lef_To_Def.py has to lump the cell's internal metal into one "<instance>/OBS" net).

Rules: Manhattan metal only (a polygon with a slanted edge is skipped with a warning); everything is clipped to the
DEF's DIEAREA (routed mode).  DEF regular wiring is extended by half its width at both ends; special wiring is flush.

Cuts (cell contacts, the layout's vias, the DEF's route vias) are also written as DEF vias whose pads are the cut
itself, so pex joins the layers through the cut's resistance (CUT_R in the tech file).  Such a pad lies inside the
metal around it, so pex gives it no capacitance of its own: the capacitance is the same as with --no-vias.
--no-vias writes metal only (as before, and as Lef_To_Def.py / Cap3d_To_Def.py).

Besides the DEF, a pins file <out>.pins is written for pex --pins (SPEF output): where each cell pin and top-level
port is (PIN / PORT lines), and which nets are not in the netlist (LOCAL: cell-internal and unconnected pins;
SUPPLY: power and ground).  Pin directions come from --cell-lef (the cells' LEF); without it every pin is B.
"""
import argparse, os, re, sys
from collections import defaultdict

G = 10000                 # internal grid: 1e-4 um; the output DEF uses UNITS DISTANCE MICRONS 10000


def warn(msg, _seen=set()):
    if msg not in _seen:
        _seen.add(msg)
        print("warning: " + msg, file=sys.stderr)


# ------------------------------------------------------------------ layer map
class LayerMap:
    def __init__(self, path):
        self.metal, self.label, self.cut, self.power, self.boundary = {}, {}, {}, {}, []
        self.order = []
        for n, line in enumerate(open(path), 1):
            f = line.split("#", 1)[0].split()
            if not f:
                continue
            k = f[0].upper()
            try:
                if k == "METAL":
                    self.metal[(int(f[2]), int(f[3]))] = f[1]; self.order.append(f[1])
                elif k == "LABEL":
                    self.label[(int(f[2]), int(f[3]))] = f[1]
                elif k == "CUT":
                    self.cut[(int(f[2]), int(f[3]))] = (f[1], f[4], f[5])
                elif k == "BOUNDARY":
                    self.boundary.append((int(f[1]), int(f[2])))
                elif k == "POWER":
                    self.power[f[1]] = f[2]
                else:
                    raise ValueError(f"unknown keyword {f[0]}")
            except (IndexError, ValueError) as e:
                sys.exit(f"error: {path}:{n}: {e}")
        self.cut_by_name = {name: (lo, hi) for name, lo, hi in self.cut.values()}
        for name, lo, hi in self.cut.values():
            for lay in (lo, hi):
                if lay not in self.order:
                    sys.exit(f"error: {path}: CUT {name} names layer {lay}, which has no METAL line")


# ------------------------------------------------------------------ geometry
def rects_of_polygon(pts):
    """a Manhattan polygon (integer points) -> rectangles (horizontal slabs, merged upwards); None if not Manhattan"""
    n = len(pts)
    vert = []
    for i in range(n):
        (x1, y1), (x2, y2) = pts[i], pts[(i + 1) % n]
        if x1 == x2 and y1 != y2:
            vert.append((x1, min(y1, y2), max(y1, y2)))
        elif y1 != y2:
            return None                                   # slanted edge
    ys = sorted({y for _, y in pts})
    out, open_ = [], {}
    for y0, y1 in zip(ys, ys[1:]):
        ym = (y0 + y1) / 2
        xs = sorted(x for x, a, b in vert if a < ym < b)
        now = set(zip(xs[0::2], xs[1::2]))
        for iv in list(open_):
            if iv not in now:
                out.append((iv[0], open_.pop(iv), iv[1], y0))
        for iv in now:
            open_.setdefault(iv, y0)
    for iv, ys0 in open_.items():
        out.append((iv[0], ys0, iv[1], ys[-1]))
    return [r for r in out if r[2] > r[0] and r[3] > r[1]]


def touches(a, b):
    """shared area or a shared edge of positive length (a corner alone does not count) -- pex's rule"""
    ox = min(a[2], b[2]) - max(a[0], b[0])
    oy = min(a[3], b[3]) - max(a[1], b[1])
    return ox >= 0 and oy >= 0 and (ox > 0 or oy > 0)


def overlaps(a, b):
    return min(a[2], b[2]) > max(a[0], b[0]) and min(a[3], b[3]) > max(a[1], b[1])


class Buckets:
    """rectangles on one layer, found by area (grid buckets of 2 um)"""
    S = 2 * G

    def __init__(self):
        self.b = defaultdict(list)

    def keys(self, r):
        for i in range(r[0] // self.S, r[2] // self.S + 1):
            for j in range(r[1] // self.S, r[3] // self.S + 1):
                yield i, j

    def add(self, idx, r):
        for k in self.keys(r):
            self.b[k].append(idx)

    def near(self, r):
        seen = set()
        for k in self.keys(r):
            for idx in self.b.get(k, ()):
                if idx not in seen:
                    seen.add(idx); yield idx


def find_groups(rects, cuts, labels):
    """rects [(layer, r)], cuts [(lower, upper, r, ...)], labels [(layer, x, y, text)] ->
       (group of each rect, {group: [label texts]}, group of each cut (None: it touches no metal))"""
    parent = list(range(len(rects)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]; i = parent[i]
        return i

    def unite(i, j):
        i, j = find(i), find(j)
        if i != j:
            parent[max(i, j)] = min(i, j)

    by_layer = defaultdict(Buckets)
    for idx, (lay, r) in enumerate(rects):
        b = by_layer[lay]
        for j in b.near(r):
            if touches(r, rects[j][1]):
                unite(idx, j)
        b.add(idx, r)
    cut_hit = []
    for lo, hi, c, *_ in cuts:
        hit = [j for lay in (lo, hi) if lay in by_layer for j in by_layer[lay].near(c) if overlaps(c, rects[j][1])]
        for j in hit[1:]:
            unite(hit[0], j)
        cut_hit.append(hit[0] if hit else None)
    group = [find(i) for i in range(len(rects))]
    cut_group = [group[h] if h is not None else None for h in cut_hit]
    names = defaultdict(list)
    for lay, x, y, text in labels:
        if lay not in by_layer:
            continue
        for j in by_layer[lay].near((x, y, x, y)):
            r = rects[j][1]
            if r[0] <= x <= r[2] and r[1] <= y <= r[3]:
                if text not in names[group[j]]:
                    names[group[j]].append(text)
                break
    return group, names, cut_group


def read_layout(polygons, labels, lmap, what):
    """gdstk polygons / labels -> rects [(layer, r)], cuts [(lower, upper, r, cut name)], labels [(layer, x, y, text)]"""
    rects, cuts, labs = [], [], []
    skipped = 0
    for p in polygons:
        key = (p.layer, p.datatype)
        if key not in lmap.metal and key not in lmap.cut:
            continue
        pts = [(int(round(x * G)), int(round(y * G))) for x, y in p.points]
        rs = rects_of_polygon(pts)
        if rs is None:
            skipped += 1; continue
        if key in lmap.metal:
            rects += [(lmap.metal[key], r) for r in rs]
        else:
            cname, lo, hi = lmap.cut[key]
            cuts += [(lo, hi, r, cname) for r in rs]
    if skipped:
        warn(f"{what}: {skipped} metal / cut polygon(s) with slanted edges skipped")
    for l in labels:
        key = (l.layer, l.texttype)
        if key in lmap.label:
            labs.append((lmap.label[key], int(round(l.origin[0] * G)), int(round(l.origin[1] * G)), l.text))
    return rects, cuts, labs


# ------------------------------------------------------------------ cells (routed DEF + cell GDS)
class CellLibrary:
    """cell name -> (width, height, [(layer, rect, net key)], [(cut, lower, upper, rect, net key)]);
       net key = ("pin", text) or ("int", "n<k>")"""

    def __init__(self, paths, lmap):
        import gdstk
        self.lmap, self.raw, self.done = lmap, {}, {}
        files = []
        for p in paths:
            if os.path.isdir(p):
                for root, _, fs in os.walk(p):
                    files += [os.path.join(root, f) for f in fs if f.lower().endswith((".gds", ".gds2", ".gdsii"))]
            else:
                files.append(p)
        for f in sorted(files):
            lib = gdstk.read_gds(f, unit=1e-6)
            for c in lib.cells:
                if c.name not in self.raw:
                    self.raw[c.name] = c

    def get(self, name):
        if name in self.done:
            return self.done[name]
        c = self.raw.get(name)
        if c is None:
            return None
        lmap = self.lmap
        polys, labels = c.get_polygons(depth=None), c.get_labels(depth=None)
        box = None
        for layer in lmap.boundary:                  # the first outline layer the cell has
            bb = [p for p in polys if (p.layer, p.datatype) == layer]
            if bb:
                box = (min(p.points[:, 0].min() for p in bb), min(p.points[:, 1].min() for p in bb),
                       max(p.points[:, 0].max() for p in bb), max(p.points[:, 1].max() for p in bb))
                break
        if box is None:
            (x0, y0), (x1, y1) = c.bounding_box()
            box = (x0, y0, x1, y1)
            warn(f"cell {name}: none of the BOUNDARY layers; using the bounding box of everything in it -- "
                 f"flipped placements may be off (add the cell's outline layer to the layer map)")
        if abs(box[0]) > 1e-6 or abs(box[1]) > 1e-6:
            warn(f"cell {name}: outline does not start at (0, 0) ({box[0]:g}, {box[1]:g}); placed as in the GDS")
        rects, cuts, labs = read_layout(polys, labels, lmap, f"cell {name}")
        group, names, cut_group = find_groups(rects, cuts, labs)
        key_of, k = {}, 0
        for gid in sorted(set(group)):
            texts = names.get(gid, [])
            if texts:
                if len(texts) > 1:
                    warn(f"cell {name}: one piece of metal carries labels {texts}; using '{texts[0]}'")
                key_of[gid] = ("pin", texts[0])
            else:
                k += 1
                key_of[gid] = ("int", f"n{k}")
        out = [(lay, r, key_of[group[i]]) for i, (lay, r) in enumerate(rects)]
        vias = [(cname, lo, hi, r, key_of[cut_group[i]]) for i, (lo, hi, r, cname) in enumerate(cuts) if cut_group[i] is not None]
        self.done[name] = (int(round((box[2] - box[0]) * G)), int(round((box[3] - box[1]) * G)), out, vias)
        return self.done[name]


def orient(r, w, h, o):
    """a rectangle in cell coordinates -> placed coordinates relative to the placement point (DEF orientations)"""
    def pt(x, y):
        return {"N": (x, y), "S": (w - x, h - y), "FN": (w - x, y), "FS": (x, h - y),
                "W": (h - y, x), "E": (y, w - x), "FW": (y, x), "FE": (h - y, w - x)}[o]
    if o not in ("N", "S", "FN", "FS", "W", "E", "FW", "FE"):
        sys.exit(f"error: orientation {o} not known")
    (a, b), (c, d) = pt(r[0], r[1]), pt(r[2], r[3])
    return (min(a, c), min(b, d), max(a, c), max(b, d))


# ------------------------------------------------------------------ DEF (routed mode)
def tokens_of(text):
    return re.sub(r"#[^\n]*", " ", text).replace("(", " ( ").replace(")", " ) ").replace(";", " ; ").split()


def read_tech_lef(path):
    """default wire widths per layer and VIA definitions {via: [(layer, x1, y1, x2, y2) in um]}"""
    widths, vias, cur, via, vlay = {}, {}, None, None, None
    for line in open(path):
        t = line.replace(";", " ").split()
        if not t:
            continue
        if t[0] == "LAYER" and via is None and len(t) >= 2:
            cur = t[1]
        elif t[0] == "WIDTH" and cur and via is None and cur not in widths:
            widths[cur] = float(t[1])
        elif t[0] == "VIA" and len(t) >= 2:
            via = t[1]; vias[via] = []; vlay = None
        elif via is not None and t[0] == "LAYER":
            vlay = t[1]
        elif via is not None and t[0] == "RECT" and vlay:
            vias[via].append((vlay,) + tuple(float(x) for x in t[1:5]))
        elif t[0] == "END" and len(t) >= 2 and t[1] == via:
            via = None
        elif t[0] == "END" and len(t) >= 2 and t[1] == cur:
            cur = None
    return widths, vias


def read_cell_lef(paths):
    """{(cell, pin): "I" | "O" | "B"} from cell LEF files (DIRECTION of each PIN of each MACRO)"""
    code = {"INPUT": "I", "OUTPUT": "O", "INOUT": "B", "FEEDTHRU": "B"}
    dirs = {}
    for path in paths:
        macro = pin = None
        for line in open(path):
            t = line.replace(";", " ").split()
            if not t:
                continue
            if t[0] == "MACRO" and len(t) >= 2:
                macro, pin = t[1], None
            elif t[0] == "PIN" and macro and len(t) >= 2:
                pin = t[1]
            elif t[0] == "DIRECTION" and macro and pin and len(t) >= 2:
                dirs[(macro, pin)] = code.get(t[1].upper(), "B")
            elif t[0] == "END" and len(t) >= 2 and t[1] == pin:
                pin = None
            elif t[0] == "END" and len(t) >= 2 and t[1] == macro:
                macro = pin = None
    return dirs


def orient_point(x, y, o):
    """DEF orientation of a pin's shape about its placement point"""
    return {"N": (x, y), "S": (-x, -y), "W": (-y, x), "E": (y, -x),
            "FN": (-x, y), "FS": (x, -y), "FW": (-y, -x), "FE": (y, x)}.get(o, (x, y))


RULE_FIELDS = {"VIARULE": 1, "CUTSIZE": 2, "LAYERS": 3, "CUTSPACING": 2, "ENCLOSURE": 4, "ROWCOL": 2, "ORIGIN": 2,
               "OFFSET": 4, "PATTERN": 1}


def via_rule_rects(name, rule, dbu):
    """a DEF via made from a VIARULE (CUTSIZE, LAYERS, CUTSPACING, ENCLOSURE, ROWCOL, ORIGIN, OFFSET) -> RECTs (um)"""
    try:
        cx, cy = (float(v) / dbu for v in rule["CUTSIZE"])
        bot, cut, top = rule["LAYERS"]
        sx, sy = (float(v) / dbu for v in rule.get("CUTSPACING", ["0", "0"]))
        ebx, eby, etx, ety = (float(v) / dbu for v in rule.get("ENCLOSURE", ["0"] * 4))
        rows, cols = (int(v) for v in rule.get("ROWCOL", ["1", "1"]))
        ox, oy = (float(v) / dbu for v in rule.get("ORIGIN", ["0", "0"]))
        obx, oby, otx, oty = (float(v) / dbu for v in rule.get("OFFSET", ["0"] * 4))
    except (KeyError, ValueError):
        warn(f"DEF via {name}: VIARULE via not understood; its pads are missing")
        return []
    if "PATTERN" in rule:
        warn(f"DEF via {name}: VIARULE PATTERN (missing cuts) not read: every cut of the array is used")
    W, H = cols * cx + (cols - 1) * sx, rows * cy + (rows - 1) * sy
    rs = [(bot, ox + obx - W / 2 - ebx, oy + oby - H / 2 - eby, ox + obx + W / 2 + ebx, oy + oby + H / 2 + eby),
          (top, ox + otx - W / 2 - etx, oy + oty - H / 2 - ety, ox + otx + W / 2 + etx, oy + oty + H / 2 + ety)]
    for r in range(rows):
        for c in range(cols):
            x1, y1 = ox - W / 2 + c * (cx + sx), oy - H / 2 + r * (cy + sy)
            rs.append((cut, x1, y1, x1 + cx, y1 + cy))
    return rs


def read_def(path):
    tk = tokens_of(open(path).read())
    d = dict(dbu=1000.0, die=None, comps={}, vias={}, via_rules={}, nets=[], pins=[])
    i = 0

    def pt(i):                                    # "( x y [ext] )" -> (x, y, ext or None), next index
        assert tk[i] == "(", f"expected ( at token {i}"
        vals = []
        i += 1
        while tk[i] != ")":
            vals.append(tk[i]); i += 1
        return vals, i + 1

    while i < len(tk):
        t = tk[i]
        if t == "UNITS":
            d["dbu"] = float(tk[i + 3]); i += 4
        elif t == "DIEAREA":
            a, i = pt(i + 1); b, i = pt(i)
            u = d["dbu"]
            d["die"] = (float(a[0]) / u, float(a[1]) / u, float(b[0]) / u, float(b[1]) / u)
        elif t == "VIAS" and tk[i + 2] == ";":
            i += 3
            while tk[i] != "END":
                if tk[i] == "-":
                    name = tk[i + 1]; i += 2; rs = []
                    rule = {}
                    while tk[i] != ";":
                        if tk[i] == "RECT":
                            lay = tk[i + 1]
                            a, j = pt(i + 2); b, i = pt(j)
                            u = d["dbu"]
                            rs.append((lay, float(a[0]) / u, float(a[1]) / u, float(b[0]) / u, float(b[1]) / u))
                        elif tk[i] == "+" and tk[i + 1] in RULE_FIELDS:
                            key, n = tk[i + 1], RULE_FIELDS[tk[i + 1]]
                            rule[key] = tk[i + 2:i + 2 + n]; i += 2 + n
                        else:
                            i += 1
                    if rule:
                        d["via_rules"][name] = via_rule_rects(name, rule, d["dbu"])
                    d["vias"][name] = rs
                i += 1
            i += 2
        elif t == "PINS" and tk[i + 2] == ";":
            i += 3
            u = d["dbu"]
            while tk[i] != "END":
                if tk[i] != "-":
                    i += 1; continue
                pin = dict(name=tk[i + 1], net=tk[i + 1], dir="B", rects=[])
                i += 2
                pending = []
                while tk[i] != ";":
                    if tk[i] == "+" and tk[i + 1] == "NET":
                        pin["net"] = tk[i + 2]; i += 3
                    elif tk[i] == "+" and tk[i + 1] == "DIRECTION":
                        pin["dir"] = {"INPUT": "I", "OUTPUT": "O"}.get(tk[i + 2], "B"); i += 3
                    elif tk[i] == "+" and tk[i + 1] == "LAYER":
                        lay = tk[i + 2]; i += 3
                        while tk[i] != "(":
                            i += 2              # MASK n / SPACING s / DESIGNRULEWIDTH w
                        a, j = pt(i); b, i = pt(j)
                        pending.append((lay, float(a[0]) / u, float(a[1]) / u, float(b[0]) / u, float(b[1]) / u))
                    elif tk[i] == "+" and tk[i + 1] in ("PLACED", "FIXED", "COVER"):
                        a, i = pt(i + 2)
                        o = tk[i]; i += 1
                        x0, y0 = float(a[0]) / u, float(a[1]) / u
                        for lay, x1, y1, x2, y2 in pending:
                            (ax, ay), (bx, by) = orient_point(x1, y1, o), orient_point(x2, y2, o)
                            pin["rects"].append((lay, x0 + min(ax, bx), y0 + min(ay, by), x0 + max(ax, bx), y0 + max(ay, by)))
                        pending = []
                    else:
                        i += 1
                d["pins"].append(pin)
                i += 1
            i += 2
        elif t == "COMPONENTS" and tk[i + 2] == ";":
            i += 3
            while tk[i] != "END":
                if tk[i] == "-":
                    name, model = tk[i + 1], tk[i + 2]; i += 3
                    while tk[i] != ";":
                        if tk[i] in ("PLACED", "FIXED", "COVER"):
                            a, i = pt(i + 1)
                            d["comps"][name] = (model, float(a[0]) / d["dbu"], float(a[1]) / d["dbu"], tk[i]); i += 1
                        else:
                            i += 1
                i += 1
            i += 2
        elif t in ("NETS", "SPECIALNETS") and tk[i + 2] == ";":
            special = t == "SPECIALNETS"
            i += 3
            while tk[i] != "END":
                if tk[i] != "-":
                    i += 1; continue
                net = dict(name=tk[i + 1], special=special, conns=[], paths=[], use=None)
                i += 2
                while tk[i] == "(":                     # ( inst pin ) connections
                    a, i = pt(i)
                    if len(a) >= 2:
                        net["conns"].append((a[0], a[1]))
                while tk[i] != ";":
                    if tk[i] in ("ROUTED", "FIXED", "COVER", "SHIELD", "NEW", "NOSHIELD"):
                        if tk[i] == "SHIELD":
                            i += 1                      # shield net name
                        i += 1
                        lay = tk[i]; i += 1
                        width = None
                        if special and re.fullmatch(r"-?\d+(\.\d+)?", tk[i]):
                            width = float(tk[i]) / d["dbu"]; i += 1
                        while tk[i] == "+" and tk[i + 1] in ("SHAPE", "MASK", "STYLE"):
                            i += 3                      # + SHAPE STRIPE / + MASK n before the points
                        steps, x = [], None
                        while tk[i] not in (";", "NEW", "+"):
                            if tk[i] == "(":
                                a, i = pt(i)
                                px = x[0] if a[0] == "*" else float(a[0]) / d["dbu"]
                                py = x[1] if a[1] == "*" else float(a[1]) / d["dbu"]
                                ext = float(a[2]) / d["dbu"] if len(a) > 2 else None
                                x = (px, py); steps.append(("pt", px, py, ext))
                            elif tk[i] in ("TAPER", "VIRTUAL"):
                                i += 1
                            elif tk[i] in ("TAPERRULE", "STYLE", "MASK", "SHAPE"):
                                i += 2
                            elif tk[i] == "RECT":           # a patch at the last point: RECT ( dx1 dy1 dx2 dy2 ) (DEF 5.8)
                                a, j = pt(i + 1)                # or RECT ( dx1 dy1 ) ( dx2 dy2 )
                                if len(a) >= 4:
                                    b, i = a[2:4], j
                                else:
                                    b, i = pt(j)
                                u = d["dbu"]
                                steps.append(("rect", x[0] + float(a[0]) / u, x[1] + float(a[1]) / u,
                                              x[0] + float(b[0]) / u, x[1] + float(b[1]) / u))
                            elif re.fullmatch(r"-?\d+", tk[i]):
                                i += 1                  # a stray number (e.g. a via's DO count)
                            else:
                                steps.append(("via", tk[i], x)); i += 1
                        net["paths"].append((lay, width, steps))
                    elif tk[i] == "+" and tk[i + 1] == "USE":
                        net["use"] = tk[i + 2]; i += 3
                    elif tk[i] == "+" and tk[i + 1] == "RECT" and special:
                        lay = tk[i + 2]
                        a, j = pt(i + 3); b, i = pt(j)
                        u = d["dbu"]
                        net["paths"].append((lay, None, [("rect", float(a[0]) / u, float(a[1]) / u,
                                                          float(b[0]) / u, float(b[1]) / u)]))
                    else:
                        i += 1
                d["nets"].append(net)
                i += 1
            i += 2
        else:
            i += 1
    return d


# ------------------------------------------------------------------ output
def half(twice):
    """twice a coordinate (an integer) -> the coordinate as text: an integer, or one ending in .5"""
    if twice < 0:
        return "-" + half(-twice)
    return str(twice // 2) if twice % 2 == 0 else f"{twice // 2}.5"


class Shapes:
    def __init__(self, clip=None, vias=True, skip_via_nets=()):
        self.skip_via_nets = set(skip_via_nets)    # nets whose cuts are not written (supply: see --supply-vias)
        self.by_net = defaultdict(list)
        self.vias_of_net = defaultdict(list)       # net -> [(via name, lower layer, x, y)]
        self.via_defs = {}                         # via name -> (cut, lower, upper, w, h)
        self.clip = clip
        self.with_vias = vias

    def add_via(self, net, cut, lo, hi, r):
        """a cut (x1, y1, x2, y2) as a DEF via whose pads on lo and hi are the cut itself"""
        if not self.with_vias or net in self.skip_via_nets:
            return
        if self.clip:
            X1, Y1, X2, Y2 = self.clip
            if r[0] < X1 or r[1] < Y1 or r[2] > X2 or r[3] > Y2:
                return                             # a cut that is not wholly inside the window is left out
        w, h = r[2] - r[0], r[3] - r[1]
        if w <= 0 or h <= 0:
            return
        name = f"{cut}_{lo}_{hi}_{w}x{h}"
        self.via_defs[name] = (cut, lo, hi, w, h)
        self.vias_of_net[net].append((name, lo, r[0], r[1]))

    def add(self, net, lay, r):
        if self.clip:
            X1, Y1, X2, Y2 = self.clip
            r = (max(r[0], X1), max(r[1], Y1), min(r[2], X2), min(r[3], Y2))
        if r[2] > r[0] and r[3] > r[1]:
            self.by_net[net].append((lay, r))

    def write(self, path, die, design):
        X1, Y1, X2, Y2 = die
        with open(path, "w") as f:
            f.write(f"VERSION 5.7 ;\nDIVIDERCHAR \"/\" ;\nBUSBITCHARS \"[]\" ;\nDESIGN {design} ;\n"
                    f"UNITS DISTANCE MICRONS {G} ;\nDIEAREA ( {X1} {Y1} ) ( {X2} {Y2} ) ;\n\n")
            if self.via_defs:
                f.write(f"VIAS {len(self.via_defs)} ;\n")
                for name, (cut, lo, hi, w, h) in sorted(self.via_defs.items()):
                    f.write(f"   - {name}\n" + "".join(f"      + RECT {lay} ( 0 0 ) ( {w} {h} )\n" for lay in (lo, cut, hi)) + "   ;\n")
                f.write("END VIAS\n\n")
            nets = list(self.by_net) + [n for n in self.vias_of_net if n not in self.by_net]
            f.write(f"SPECIALNETS {len(nets)} ;\n")
            for net in nets:
                rs = self.by_net.get(net, [])
                segs = []
                for lay, (x1, y1, x2, y2) in rs:
                    # a rectangle = a flush path along its longer side; a centre line on a half unit is written as
                    # x.5 (never in exponent form, which rounds coordinates past 100 um)
                    if x2 - x1 >= y2 - y1:
                        yc = half(y1 + y2)
                        segs.append(f"{lay} {y2 - y1} ( {x1} {yc} ) ( {x2} {yc} )")
                    else:
                        xc = half(x1 + x2)
                        segs.append(f"{lay} {x2 - x1} ( {xc} {y1} ) ( {xc} {y2} )")
                for name, lo, x, y in self.vias_of_net.get(net, []):
                    segs.append(f"{lo} 0 ( {x} {y} ) {name}")      # placed at the cut's lower-left corner
                f.write(f"   - {net}\n      + ROUTED " + "\n      NEW ".join(segs) + " ;\n")
            f.write("END SPECIALNETS\n\nEND DESIGN\n")
        return len(nets), sum(len(v) for v in self.by_net.values())


def ii(v):
    return int(round(v * G))


def write_pins(path, pins, ports, local, supply):
    """pins [(inst, pin, net, dir, cell, [(layer, rect)])], ports [(name, net, dir, [(layer, rect)])] (grid units)"""
    um = lambda r: " ".join(f"{v / G:.4f}" for v in r)
    with open(path, "w") as f:
        f.write("# pins file for pex --pins (SPEF output)\n"
                "# PIN <instance> <pin> <net> <I|O|B> <cell> <layer> x1 y1 x2 y2   (um; several lines: several rectangles)\n"
                "# PORT <port> <net> <I|O|B> <layer> x1 y1 x2 y2\n"
                "# LOCAL <net>   not in the netlist (cell-internal, unconnected pin)      SUPPLY <net>   power / ground\n")
        for net in sorted(supply):
            f.write(f"SUPPLY {net}\n")
        for net in sorted(local):
            f.write(f"LOCAL {net}\n")
        for name, net, dr, rects in ports:
            for lay, r in rects:
                f.write(f"PORT {name} {net} {dr} {lay} {um(r)}\n")
        for inst, pin, net, dr, cell, rects in pins:
            for lay, r in rects:
                f.write(f"PIN {inst} {pin} {net} {dr} {cell} {lay} {um(r)}\n")


_LIBRARIES = {}


def convert_routed(defpath, layers, tech_lef, cells, out, no_clip=False, no_vias=False, cell_lef=None):
    """routed DEF + cell GDS -> out (for Run_Capbench.py); the cell library is read once per process"""
    key = (os.path.abspath(layers), tuple(os.path.abspath(c) for c in cells))
    if key not in _LIBRARIES:
        lmap = LayerMap(layers)
        _LIBRARIES[key] = (lmap, CellLibrary(cells, lmap))
    lmap, lib = _LIBRARIES[key]
    a = argparse.Namespace(defpath=defpath, tech_lef=tech_lef, cells=cells, out=out, no_clip=no_clip, quiet=True,
                           no_vias=no_vias, cell_lef=cell_lef or [], supply_vias=False)
    return routed_mode(a, lmap, lib)


def routed_mode(a, lmap, lib=None):
    d = read_def(a.defpath)
    widths, lef_vias = read_tech_lef(a.tech_lef) if a.tech_lef else ({}, {})
    if d["die"] is None:
        sys.exit("error: the DEF has no DIEAREA")
    die = tuple(ii(v) for v in d["die"])
    S = Shapes(clip=None if a.no_clip else die, vias=not getattr(a, "no_vias", False))
    metals = set(lmap.order)
    pin_net, power_net = {}, {}
    supply = set(lmap.power.values())
    if not getattr(a, "supply_vias", False):
        S.skip_via_nets = supply                   # the same set object: nets added to it below are skipped too
        for net in d["nets"]:                      # (the DEF's power nets are known before any via is added)
            if net["use"] in ("POWER", "GROUND") or any(inst == "*" for inst, _ in net["conns"]):
                supply.add(net["name"])
    # wires and vias of the routed nets
    for net in d["nets"]:
        if net["use"] in ("POWER", "GROUND"):
            supply.add(net["name"])
        for inst, pin in net["conns"]:
            if inst == "*":
                power_net[pin] = net["name"]          # SPECIALNETS ( * VPWR )
                supply.add(net["name"])
            elif inst != "PIN":
                pin_net[(inst, pin)] = net["name"]
        for lay, width, steps in net["paths"]:
            prev = None
            for s in steps:
                if s[0] == "pt":
                    if prev and lay in metals:
                        w = width if width is not None else widths.get(lay)
                        if w is None:
                            sys.exit(f"error: net {net['name']}: no width for layer {lay} (give --tech-lef)")
                        h = w / 2
                        e0 = (prev[3] if prev[3] is not None else (0 if net["special"] else h))
                        e1 = (s[3] if s[3] is not None else (0 if net["special"] else h))
                        (xa, ya), (xb, yb) = prev[1:3], s[1:3]
                        if abs(ya - yb) < 1e-9:
                            lo, hi = (xa, e0), (xb, e1)
                            if xa > xb:
                                lo, hi = hi, lo
                            S.add(net["name"], lay, (ii(lo[0] - lo[1]), ii(ya - h), ii(hi[0] + hi[1]), ii(ya + h)))
                        elif abs(xa - xb) < 1e-9:
                            lo, hi = (ya, e0), (yb, e1)
                            if ya > yb:
                                lo, hi = hi, lo
                            S.add(net["name"], lay, (ii(xa - h), ii(lo[0] - lo[1]), ii(xa + h), ii(hi[0] + hi[1])))
                        else:
                            warn(f"net {net['name']}: slanted wire skipped")
                    prev = s
                elif s[0] == "via":
                    name, at = s[1], s[2]
                    shapes = d["vias"].get(name) or lef_vias.get(name)
                    if not shapes and S.with_vias and d["via_rules"].get(name):
                        shapes = d["via_rules"][name]       # a VIARULE via (not read with --no-vias, as before)
                    elif not shapes and name in d["via_rules"]:
                        warn(f"DEF via {name}: VIARULE vias are read only when vias are written (not with --no-vias); its pads are missing")
                    if shapes is None:
                        warn(f"via {name} is neither in the DEF VIAS nor in the tech LEF: its pads are missing"); continue
                    for vl, x1, y1, x2, y2 in shapes:
                        r = (ii(at[0] + x1), ii(at[1] + y1), ii(at[0] + x2), ii(at[1] + y2))
                        if vl in metals:
                            S.add(net["name"], vl, r)
                        elif vl in lmap.cut_by_name:      # the via's cut: joins its two layers
                            S.add_via(net["name"], vl, *lmap.cut_by_name[vl], r)
                    # a path continues on the via's other metal layer
                    other = [vl for vl, *_ in shapes if vl in metals and vl != lay]
                    if other:
                        lay = other[0]
                    prev = ("pt", at[0], at[1], None)
                elif s[0] == "rect" and lay in metals:
                    S.add(net["name"], lay, (ii(s[1]), ii(s[2]), ii(s[3]), ii(s[4])))
    # cells
    lib = lib or CellLibrary(a.cells, lmap)
    dirs = read_cell_lef(getattr(a, "cell_lef", []) or [])
    missing, n_int = set(), 0
    local, pins = set(), []
    for inst, (model, x0, y0, o) in d["comps"].items():
        cell = lib.get(model)
        if cell is None:
            missing.add(model); continue
        w, h, shapes, cuts = cell
        X0, Y0 = ii(x0), ii(y0)
        pin_rects = defaultdict(list)

        def net_of(key):
            kind, text = key
            if kind == "pin":
                return pin_net.get((inst, text)) or power_net.get(text) or lmap.power.get(text) or f"{inst}/{text}"
            return f"{inst}/{text}"
        for lay, r, key in shapes:
            net = net_of(key)
            if key[0] != "pin":
                n_int += 1
            if "/" in net and net.startswith(inst + "/"):
                local.add(net)
            q = orient(r, w, h, o)
            q = (X0 + q[0], Y0 + q[1], X0 + q[2], Y0 + q[3])
            S.add(net, lay, q)
            if key[0] == "pin" and (inst, key[1]) in pin_net:
                if S.clip:
                    X1, Y1, X2, Y2 = S.clip
                    q = (max(q[0], X1), max(q[1], Y1), min(q[2], X2), min(q[3], Y2))
                if q[2] > q[0] and q[3] > q[1]:
                    pin_rects[key[1]].append((lay, q))
        for cut, lo, hi, r, key in cuts:
            q = orient(r, w, h, o)
            S.add_via(net_of(key), cut, lo, hi, (X0 + q[0], Y0 + q[1], X0 + q[2], Y0 + q[3]))
        for pin, rects in pin_rects.items():
            pins.append((inst, pin, pin_net[(inst, pin)], dirs.get((model, pin), "B"), model, rects))
    # top-level ports (DEF PINS): their metal, and PORT lines
    ports = []
    for pin in d["pins"]:
        rects = []
        for lay, x1, y1, x2, y2 in pin["rects"]:
            if lay in metals:
                r = (ii(x1), ii(y1), ii(x2), ii(y2))
                S.add(pin["net"], lay, r)
                rects.append((lay, r))
        if rects:
            ports.append((pin["name"], pin["net"], pin["dir"], rects))
    if missing:
        warn(f"{len(missing)} cell type(s) not in the cell GDS (their metal is missing): {sorted(missing)[:6]}")
    n, s = S.write(a.out, die, os.path.splitext(os.path.basename(a.defpath))[0])
    write_pins(a.out + ".pins", pins, ports, local - supply, supply)
    if not getattr(a, "quiet", False):
        nv = sum(len(v) for v in S.vias_of_net.values())
        print(f"wrote {a.out}: {n} nets, {s} rectangles, {nv} cuts as vias ({len(d['comps'])} cells placed, "
              f"{len(lib.done)} cell types read)")
        print(f"wrote {a.out}.pins: {len(pins)} connected cell pins, {len(ports)} ports, {len(local - supply)} cell-local nets, "
              f"{len(supply)} supply nets" + ("" if dirs else "  (no --cell-lef: pin directions are B)"))
    return n, s


def complete_mode(a, lmap):
    import gdstk
    lib = gdstk.read_gds(a.gds, unit=1e-6)
    tops = lib.top_level()
    if a.top:
        tops = [c for c in lib.cells if c.name == a.top]
        if not tops:
            sys.exit(f"error: no cell {a.top} in {a.gds}")
    elif len(tops) > 1:
        sys.exit(f"error: {a.gds} has several top cells ({[c.name for c in tops][:5]}): choose one with --top")
    top = tops[0]
    # own metal and labels of the top cell, then every placed sub-cell with an instance tag (for its labels)
    rects, cuts, labs = read_layout(top.polygons, top.labels, lmap, f"cell {top.name}")
    tags = [("", lab) for lab in labs]
    owner = [""] * len(rects)
    cell_of_tag = {}
    k = 0
    for ref in top.references:
        for r in (ref.apply_repetition() or [ref]):
            k += 1
            tag = f"X{k}_{r.cell.name if hasattr(r.cell, 'name') else r.cell}"
            rr, cc, ll = read_layout(r.get_polygons(depth=None), r.get_labels(depth=None), lmap, f"cell {tag}")
            rects += rr; cuts += cc; tags += [(tag, lab) for lab in ll]
            owner += [tag] * len(rr)
            cell_of_tag[tag] = r.cell.name if hasattr(r.cell, "name") else str(r.cell)
    group, _, cut_group = find_groups(rects, cuts, [])
    # names: a top-level label wins; then a sub-cell label (power labels -> the supply net); else n<k>
    name_of = {}
    pos = {}
    by_layer = defaultdict(Buckets)
    for idx, (lay, r) in enumerate(rects):
        by_layer[lay].add(idx, r)
    label_group = []
    for tag, (lay, x, y, text) in tags:
        for j in by_layer[lay].near((x, y, x, y)) if lay in by_layer else ():
            r = rects[j][1]
            if r[0] <= x <= r[2] and r[1] <= y <= r[3]:
                g = group[j]
                label_group.append((tag, text, g))
                cand = text if not tag else (lmap.power.get(text) or f"{tag}/{text}")
                rank = 0 if not tag else (1 if text in lmap.power else 2)
                if g not in name_of or rank < pos[g]:
                    name_of[g], pos[g] = cand, rank
                break
    n = 0
    S = Shapes(vias=not a.no_vias, skip_via_nets=() if a.supply_vias else set(lmap.power.values()))
    for gid in sorted(set(group)):
        if gid not in name_of:
            n += 1; name_of[gid] = f"n{n}"
    for idx, (lay, r) in enumerate(rects):
        S.add(name_of[group[idx]], lay, r)
    for (lo, hi, r, cut), g in zip(cuts, cut_group):
        if g is not None:
            S.add_via(name_of[g], cut, lo, hi, r)
    # pins file: top-level labels are ports; sub-cell pin labels are pins of instance <tag>; power -> SUPPLY
    supply = set(lmap.power.values())
    local = {nm for nm in name_of.values() if "/" in nm}
    rects_of = defaultdict(list)
    for idx, g in enumerate(group):
        rects_of[(g, owner[idx])].append(rects[idx])
    pins, ports, seen = [], [], set()
    for tag, text, g in label_group:
        net = name_of[g]
        if (tag, text) in seen or net in supply or text in lmap.power:
            continue
        seen.add((tag, text))
        if not tag:
            ports.append((text, net, "B", rects_of[(g, "")]))
        elif "/" not in net:
            pins.append((tag, text, net, "B", cell_of_tag[tag], rects_of[(g, tag)]))
    xs = [r[0] for _, r in rects] + [r[2] for _, r in rects]
    ys = [r[1] for _, r in rects] + [r[3] for _, r in rects]
    die = (min(xs), min(ys), max(xs), max(ys)) if rects else (0, 0, 0, 0)
    nn, s = S.write(a.out, die, top.name)
    write_pins(a.out + ".pins", pins, ports, local - supply, supply)
    nv = sum(len(v) for v in S.vias_of_net.values())
    print(f"wrote {a.out}: {nn} nets ({n} without a label), {s} rectangles, {nv} cuts as vias, {k} sub-cell placements")
    print(f"wrote {a.out}.pins: {len(pins)} sub-cell pins (instance = X<k>_<cell>), {len(ports)} ports (top-level labels), "
          f"{len(local - supply)} cell-local nets")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True, help="the DEF to write (pex input)")
    ap.add_argument("--layers", required=True, help="GDS layer map (Layer_Maps/Gds_<PDK>.cfg)")
    ap.add_argument("--def", dest="defpath", help="routed DEF (routed mode)")
    ap.add_argument("--tech-lef", help="tech LEF: default wire widths and via definitions (routed mode)")
    ap.add_argument("--cells", nargs="+", default=[], help="cell GDS files or folders (routed mode)")
    ap.add_argument("--gds", help="a complete layout (complete mode)")
    ap.add_argument("--top", help="top cell of --gds (when it has several)")
    ap.add_argument("--no-clip", action="store_true", help="do not clip to the DEF's DIEAREA")
    ap.add_argument("--no-vias", action="store_true", help="metal only: do not write the cuts as DEF vias")
    ap.add_argument("--supply-vias", action="store_true",
                    help="also write the cuts of supply nets (by default they are left out: they add no capacitance, and "
                         "the SPEF has no supply nets; on a whole chip they are millions of filler-cell contacts)")
    ap.add_argument("--cell-lef", nargs="+", default=[], help="cell LEF files: pin directions for the pins file (routed mode)")
    a = ap.parse_args()
    lmap = LayerMap(a.layers)
    if bool(a.defpath) == bool(a.gds):
        sys.exit("error: give either --def (with --cells) or --gds")
    if a.defpath:
        if not a.cells:
            sys.exit("error: --def needs --cells (the cell GDS)")
        routed_mode(a, lmap)
    else:
        complete_mode(a, lmap)