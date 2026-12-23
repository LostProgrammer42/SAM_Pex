#!/usr/bin/env python3
"""SAMPEX post-route mode: turn a routed DEF + the cell LEFs into the DEF pex reads (same rectangle format as
Cap3d_To_Def.py), so pex sees what OpenRCX sees: the router's wires plus each cell's LEF view.

    python3 Lef_To_Def.py window.def tech.lef cells.lef out.def

What goes in:
  - routed wires (NETS): each path segment as a rectangle of the layer's default width (or the path's own width),
    extended by half the width at both ends (DEF rule for regular wiring); special nets (VDD/VSS rails) flush
  - cell pins: every ( instance pin ) a net lists -> that pin's LEF shapes become metal of that net
  - power pins (USE POWER / GROUND) -> VDD / VSS
  - pins no net lists -> their own net "<instance>/<pin>"
  - cell obstructions (OBS: LEF's stand-in for the wiring inside the cell, which LEF does not split into nets)
    -> one net per instance, "<instance>/OBS"
  - everything clipped to the DEF's DIEAREA; only li1 / met1..met5 (no cuts, no wells)
LEF does not give the cell-internal nets (CAP3D's Net.1, Net.2, ...), so their metal is the OBS approximation.
"""
import re
import sys

METALS = ("li1", "met1", "met2", "met3", "met4", "met5")


def read_tech(path):
    w, cur = {}, None
    for line in open(path):
        t = line.split()
        if t[:1] == ["LAYER"] and len(t) >= 2:
            cur = t[1]
        elif t[:1] == ["WIDTH"] and cur in METALS and cur not in w:
            w[cur] = float(t[1])
        elif t[:1] == ["END"] and len(t) >= 2 and t[1] == cur:
            cur = None
    return w


def read_cells(path):
    """{macro: {"size": (w, h), "pins": {pin: (use, [(layer, x1, y1, x2, y2)])}, "obs": [...]}}"""
    cells, m, pin, layer, inobs = {}, None, None, None, False
    use = None
    for line in open(path):
        t = line.replace(";", " ").split()
        if not t:
            continue
        if t[0] == "MACRO":
            m = cells.setdefault(t[1], {"size": (0, 0), "pins": {}, "obs": []}); pin = None; inobs = False
        elif m is None:
            continue
        elif t[0] == "SIZE":
            m["size"] = (float(t[1]), float(t[3]))
        elif t[0] == "PIN":
            pin = t[1]; use = "SIGNAL"; m["pins"][pin] = [use, []]; layer = None
        elif t[0] == "USE" and pin:
            m["pins"][pin][0] = t[1]
        elif t[0] == "OBS":
            inobs = True; pin = None; layer = None
        elif t[0] == "LAYER":
            layer = t[1]
        elif t[0] == "RECT" and layer in METALS:
            r = (layer,) + tuple(float(x) for x in t[1:5])
            if inobs:
                m["obs"].append(r)
            elif pin:
                m["pins"][pin][1].append(r)
        elif t[0] == "POLYGON" and layer in METALS:
            raise SystemExit(f"POLYGON in cell LEF ({line.strip()}): not supported")
        elif t[0] == "END" and len(t) == 2 and pin and t[1] == pin:
            pin = None
        elif t[0] == "END" and len(t) == 1 and inobs:
            inobs = False
        elif t[0] == "END" and len(t) == 2 and m is not None and t[1] in cells and cells[t[1]] is m:
            m = None
    return cells


def orient(x, y, w, h, o):
    if o == "N":
        return x, y
    if o == "S":
        return w - x, h - y
    if o == "FN":
        return w - x, y
    if o == "FS":
        return x, h - y
    raise SystemExit(f"cell orientation {o} not supported")


def read_def(path):
    txt = open(path).read()
    dbu = int(re.search(r"UNITS DISTANCE MICRONS (\d+)", txt).group(1))
    d = re.search(r"DIEAREA \( (-?\d+) (-?\d+) \) \( (-?\d+) (-?\d+) \)", txt)
    die = tuple(int(x) / dbu for x in d.groups())
    comps = {}
    sec = re.search(r"\nCOMPONENTS.*?\nEND COMPONENTS", txt, re.S)
    if sec:
        for m in re.finditer(r"- (\S+) (\S+) .*?\+ (?:PLACED|FIXED) \( (-?\d+) (-?\d+) \) (\S+)", sec.group(0)):
            comps[m.group(1)] = (m.group(2), int(m.group(3)) / dbu, int(m.group(4)) / dbu, m.group(5))

    def nets_of(section):
        out = []
        sec = re.search(r"\n" + section + r" \d+ ;(.*?)\nEND " + section, txt, re.S)
        if not sec:
            return out
        for block in re.split(r"\n\s*- ", "\n" + sec.group(1))[1:]:
            body = block.split(";")[0]
            name = body.split()[0]
            head = body.split("+")[0]
            conns = re.findall(r"\( (\S+) (\S+) \)", head)
            paths = []
            for seg in re.split(r"\+ ROUTED|\bNEW\b|\+ FIXED|\+ COVER", body)[1:]:
                t = seg.replace("(", " ( ").replace(")", " ) ").split()
                if not t:
                    continue
                lay = t[0]; k = 1
                width = None
                if k < len(t) and t[k].lstrip("-").isdigit():
                    width = int(t[k]) / dbu; k += 1
                pts, x, y = [], None, None
                while k < len(t):
                    if t[k] == "(":
                        xs, ys = t[k + 1], t[k + 2]
                        x = x if xs == "*" else int(xs) / dbu
                        y = y if ys == "*" else int(ys) / dbu
                        pts.append((x, y)); k += 3
                        while k < len(t) and t[k] != ")":
                            k += 1
                        k += 1
                    elif t[k] == "+":
                        break
                    else:
                        k += 1      # a via name: no metal of its own here (pex has no via bodies)
                paths.append((lay, width, pts))
            out.append((name, conns, paths))
        return out

    return dbu, die, comps, nets_of("SPECIALNETS"), nets_of("NETS")


def convert(defpath, techpath, cellpath, out):
    tw = read_tech(techpath)
    cells = read_cells(cellpath)
    dbu, die, comps, special, nets = read_def(defpath)
    X1, Y1, X2, Y2 = die
    shapes = {}                                   # net -> [(layer, x1, y1, x2, y2)]

    def add(net, lay, x1, y1, x2, y2):
        x1, x2 = sorted((x1, x2)); y1, y2 = sorted((y1, y2))
        x1, y1, x2, y2 = max(x1, X1), max(y1, Y1), min(x2, X2), min(y2, Y2)
        if x2 - x1 > 1e-6 and y2 - y1 > 1e-6:
            shapes.setdefault(net, []).append((lay, x1, y1, x2, y2))

    def wire(net, lay, width, pts, ext):
        if lay not in METALS:
            return
        w = width if width is not None else tw[lay]
        h, e = w / 2, (w / 2 if ext else 0.0)
        for (xa, ya), (xb, yb) in zip(pts, pts[1:]):
            if ya == yb:
                add(net, lay, min(xa, xb) - e, ya - h, max(xa, xb) + e, ya + h)
            elif xa == xb:
                add(net, lay, xa - h, min(ya, yb) - e, xa + h, max(ya, yb) + e)

    for name, _, paths in special:
        for lay, width, pts in paths:
            wire(name, lay, width, pts, ext=False)
    pinnet = {}
    for name, conns, paths in nets:
        for lay, width, pts in paths:
            wire(name, lay, width, pts, ext=True)
        for inst, pin in conns:
            if inst != "PIN":
                pinnet[(inst, pin)] = name
    power = {"POWER": "VDD", "GROUND": "VSS"}
    missing = set()
    for inst, (macro, x0, y0, o) in comps.items():
        c = cells.get(macro)
        if c is None:
            missing.add(macro); continue
        w, h = c["size"]

        def place(net, r):
            lay, a, b, cc, d = r
            p1, p2 = orient(a, b, w, h, o), orient(cc, d, w, h, o)
            add(net, lay, x0 + p1[0], y0 + p1[1], x0 + p2[0], y0 + p2[1])

        for pin, (use, rects) in c["pins"].items():
            net = pinnet.get((inst, pin)) or power.get(use) or f"{inst}/{pin}"
            for r in rects:
                place(net, r)
        for r in c["obs"]:
            place(f"{inst}/OBS", r)
    if missing:
        print(f"warning: {len(missing)} cell types not in the cell LEF: {sorted(missing)[:5]}", file=sys.stderr)
    D = 1000 if dbu <= 1000 else dbu
    i = lambda v: int(round(v * D))
    with open(out, "w") as f:
        f.write(f"VERSION 5.7 ;\nDIVIDERCHAR \"/\" ;\nBUSBITCHARS \"[]\" ;\nDESIGN lefmode ;\nUNITS DISTANCE MICRONS {D} ;\n"
                f"DIEAREA ( {i(X1)} {i(Y1)} ) ( {i(X2)} {i(Y2)} ) ;\n\n")
        f.write(f"SPECIALNETS {len(shapes)} ;\n")
        for net, rs in shapes.items():
            segs = []
            for lay, x1, y1, x2, y2 in rs:
                dx, dy = x2 - x1, y2 - y1
                if dx >= dy:
                    segs.append(f"{lay} {i(dy)} ( {i(x1)} {i((y1 + y2) / 2)} ) ( {i(x2)} {i((y1 + y2) / 2)} )")
                else:
                    segs.append(f"{lay} {i(dx)} ( {i((x1 + x2) / 2)} {i(y1)} ) ( {i((x1 + x2) / 2)} {i(y2)} )")
            f.write(f"   - {net}\n      + ROUTED " + "\n      NEW ".join(segs) + " ;\n")
        f.write("END SPECIALNETS\n\nEND DESIGN\n")
    return len(shapes), sum(len(v) for v in shapes.values())


if __name__ == "__main__":
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    n, s = convert(*sys.argv[1:])
    print(f"wrote {sys.argv[4]}: {n} nets, {s} shapes")