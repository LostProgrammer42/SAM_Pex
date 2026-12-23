#!/usr/bin/env python3
"""Turn a CapBench CAP3D window into a DEF that pex reads, with exactly the CAP3D's metal geometry.

    python3 Cap3d_To_Def.py W0.cap3d W0_cap3d.def

Every <block> of every <conductor> on an interconnect layer (li1, met1..met5) becomes one SPECIALNETS ROUTED
segment of its net: centre line along the block's long side, width = its short side (SPECIALNETS ends are flush,
so the DEF rectangle is exactly the block).  The conductor name is the net name (cell-internal nets keep their
CAP3D names, Net.1, Net.2, ...; VDD / VSS too).
Skipped: the GROUND conductor (the substrate plate) and via blocks (mcon, via, via2, ...) -- pex has no via-body
capacitance, and without the via blocks a net's shapes on different layers are separate pieces (fine for C; the
RC network of such a net is not meaningful).  CAP3D boxes must be axis-aligned (they are in CapBench).
DEF units: 10000 per um (CAP3D coordinates have 4 decimals).
"""
import re
import sys

METALS = {"li1", "met1", "met2", "met3", "met4", "met5"}
DBU = 10000


def parse(path):
    txt = open(path).read()
    layers = {int(m.group(2)): (m.group(1), m.group(3))
              for m in re.finditer(r"<layer>\s*name\s+(\S+)\s*id\s+(\d+)\s*type\s+(\S+)", txt)}
    win = re.search(r"<window>.*?v1\(([^)]*)\)\s*v2\(([^)]*)\)", txt, re.S)
    wv1 = [float(x) for x in win.group(1).split(",")]
    wv2 = [float(x) for x in win.group(2).split(",")]
    conds = []
    for c in re.finditer(r"<conductor>\s*name\s+(\S+)(.*?)</conductor>", txt, re.S):
        blocks = []
        for b in re.finditer(r"layer\s+(\d+)\s*basepoint\(([^)]*)\)\s*v1\(([^)]*)\)\s*v2\(([^)]*)\)\s*hvector\(([^)]*)\)",
                             c.group(2)):
            L = int(b.group(1))
            bp, v1, v2, h = ([float(x) for x in b.group(k).split(",")] for k in (2, 3, 4, 5))
            if abs(v1[1]) > 1e-9 or abs(v1[2]) > 1e-9 or abs(v2[0]) > 1e-9 or abs(v2[2]) > 1e-9 or abs(h[0]) + abs(h[1]) > 1e-9:
                raise SystemExit(f"{path}: non axis-aligned block in {c.group(1)}")
            x1, x2 = sorted((bp[0], bp[0] + v1[0])); y1, y2 = sorted((bp[1], bp[1] + v2[1]))
            blocks.append((L, x1, y1, x2, y2, bp[2], h[2]))
        conds.append((c.group(1), blocks))
    return layers, (wv1, wv2), conds


def to_def(path, out, design=None):
    layers, (wv1, wv2), conds = parse(path)
    design = design or re.sub(r"\.cap3d$", "", path.split("/")[-1])
    i = lambda v: int(round(v * DBU))
    nets, skipped = [], {"GROUND": 0, "via": 0, "other": 0}
    for name, blocks in conds:
        if name == "GROUND":
            skipped["GROUND"] += len(blocks); continue
        segs = []
        for L, x1, y1, x2, y2, z, t in blocks:
            lname, ltype = layers.get(L, ("?", "?"))
            if lname not in METALS or ltype != "interconnect":
                skipped["via" if ltype == "via" or lname.startswith(("mcon", "via")) else "other"] += 1
                continue
            dx, dy = x2 - x1, y2 - y1
            if dx <= 0 or dy <= 0:
                continue
            if dx >= dy:   # horizontal centre line, width dy
                yc = (y1 + y2) / 2
                segs.append(f"{lname} {i(dy)} ( {i(x1)} {i(yc)} ) ( {i(x2)} {i(yc)} )")
            else:
                xc = (x1 + x2) / 2
                segs.append(f"{lname} {i(dx)} ( {i(xc)} {i(y1)} ) ( {i(xc)} {i(y2)} )")
        if segs:
            nets.append((name, segs))
    with open(out, "w") as f:
        f.write(f"VERSION 5.7 ;\nDIVIDERCHAR \"/\" ;\nBUSBITCHARS \"[]\" ;\nDESIGN {design} ;\n"
                f"UNITS DISTANCE MICRONS {DBU} ;\n"
                f"DIEAREA ( {i(wv1[0])} {i(wv1[1])} ) ( {i(wv2[0])} {i(wv2[1])} ) ;\n\n")
        f.write(f"SPECIALNETS {len(nets)} ;\n")
        for name, segs in nets:
            f.write(f"   - {name}\n      + ROUTED " + "\n      NEW ".join(segs) + " ;\n")
        f.write("END SPECIALNETS\n\nEND DESIGN\n")
    return len(nets), sum(len(s) for _, s in nets), skipped


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    n, s, sk = to_def(sys.argv[1], sys.argv[2])
    print(f"wrote {sys.argv[2]}: {n} nets, {s} shapes; skipped {sk}")