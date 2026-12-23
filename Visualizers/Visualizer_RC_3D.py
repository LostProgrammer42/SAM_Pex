#!/usr/bin/env python3
"""RC viewer with a 3D drill-down.

Starts as the 2D layout view (resistors, coupling caps, nodes). CLICK a coupling cap and the window switches
to a 3D view of exactly the two walls that produce it:

  * the two shapes (translucent, net colours) and the facing walls (solid, net colours)
  * the dielectric slab between the walls (yellow) with the gap measured across it
  * parts of the run blocked by another shape (slab blocking) shown as faded wall + the blocking shapes in grey
  * the part of the walls whose capacitance lands on THIS cap (orange) -- with the pi model each node
    takes half of each neighbouring run piece
  * the two RC nodes the cap is connected to, joined by a thick black line

Keys (3D view):  b / Esc = back to 2D     [ and ] = previous / next cap
Mouse 2D: hover a cap to see it, click to open it. While a toolbar zoom/pan tool is active clicks are not used
(the status line says so); hover a cap and press  e  (or Enter) to open it anyway. If a click opens nothing, the status line
at the bottom says why (no cap within 14 px, tool active, or an error).  Mouse 3D: left-drag rotates, right-drag zooms.

Usage:
  Visualizer_RC3D.py out.sampex                      interactive window
  Visualizer_RC3D.py out.sampex --list               print the caps (number, nets, value) and exit
  Visualizer_RC3D.py out.sampex --cap 12 --save a.png   headless: write the 3D view of cap 12 and exit
  Visualizer_RC3D.py out.sampex --save a.png         headless: write the 2D view and exit
  --net=NAME[,NAME] / --layer=NAME[,NAME] choose what is ticked in the 2D view at start-up."""
import argparse
import json
import textwrap

ap = argparse.ArgumentParser()
ap.add_argument("sampex", nargs="?", default="out.sampex")
ap.add_argument("--cap", type=int, default=None, help="open this cap number in 3D at start-up")
ap.add_argument("--save", help="write a PNG and exit (no window)")
ap.add_argument("--list", action="store_true", help="list the caps and exit")
ap.add_argument("--net", default="", help="comma separated nets ticked at start-up (default all)")
ap.add_argument("--layer", default="", help="comma separated layers ticked at start-up (default all)")
ap.add_argument("--elev", type=float, default=24)
ap.add_argument("--azim", type=float, default=-62)
args = ap.parse_args()

import numpy as np
import matplotlib

if args.save:
    matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgba
from matplotlib.patches import Rectangle
from matplotlib.widgets import Button, CheckButtons
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

# ------------------------------------------------------------------ load
d = json.load(open(args.sampex))
if "rc" not in d or "caps" not in d["rc"]:
    raise SystemExit("this .sampex has no rc/caps section: re-run pex (newer version) to produce it")
rc = d["rc"]
nets = [n["name"] for n in d["nets"]]
layers = d["layers"]
layer_z = d["layer_z"]
segs = {s["id"]: s for s in d["segments"]}
pairs = d["pairs"]
CAP_ENV = bool(d.get("cap_env", False))  # CAP_ENV ON: blocked runs carry a reduced C, described by each pair's "pieces"


def run_intervals(p):
    """stretches of the run that carry C: the clear stretches (CAP_ENV OFF), or the pieces merged where they touch (ON)"""
    if not (CAP_ENV and p.get("pieces")):
        return [tuple(iv) for iv in p.get("clear_iv", [])]
    out = []
    for lo, hi, *_ in sorted(p["pieces"]):
        if out and lo <= out[-1][1] + 1e-9:
            out[-1] = (out[-1][0], max(out[-1][1], hi))
        else:
            out.append((lo, hi))
    return out
caps = rc["caps"]
nodes = rc["nodes"]
VIA = "via"
NCOL = plt.get_cmap("tab10")
LCOL = {0: "#ECBA6F", 1: "#b48ad6"}


def ncol(net):
    return NCOL(net % 10)


if args.list:
    for i, c in enumerate(caps):
        na, nb = nodes[c["a"]], nodes[c["b"]]
        print(f'cap {i:3d}  {nets[na["net"]]:>6s} - {nets[nb["net"]]:<6s} {c["fF"]:.6g} fF  {c["kind"]:8s} pair {c["pair"]}'
              f'  n{c["a"]}({na["x"]:.3f},{na["y"]:.3f}) n{c["b"]}({nb["x"]:.3f},{nb["y"]:.3f})')
    raise SystemExit(0)

pair_caps = {}  # pair index -> cap indices
for i, c in enumerate(caps):
    pair_caps.setdefault(c["pair"], []).append(i)


def listopt(s, allv):
    return set(allv) if not s else set(s.split(","))


init_nets = listopt(args.net, nets)
init_layers = listopt(args.layer, layers + [VIA])

# ------------------------------------------------------------------ figure
fig = plt.figure(figsize=(14, 8.5))
ax2 = fig.add_axes([0.2, 0.07, 0.78, 0.86])
ax3 = fig.add_axes([0.0, 0.02, 0.66, 0.93], projection="3d")
axi = fig.add_axes([0.67, 0.08, 0.32, 0.84])
axi.axis("off")
ax_back = fig.add_axes([0.02, 0.93, 0.13, 0.05])
btn_back = Button(ax_back, "< back to 2D  (b)")
status = fig.text(0.2, 0.012, "", fontsize=9)
state = {"mode": "2d", "cap": None}

# ------------------------------------------------------------------ 2D view
span = max(d["die"][2] - d["die"][0], d["die"][3] - d["die"][1])
amp = span * 0.006
tagged = []  # (artist, net, layername, kind)


def add(artist, net, lay, kind):
    tagged.append((artist, net, lay, kind))
    return artist


def fmt(o):
    return f"{o:.3g} Ω" if o < 1000 else f"{o / 1000:.3g} kΩ"


def zigzag(x1, y1, x2, y2):
    L = ((x2 - x1) ** 2 + (y2 - y1) ** 2) ** 0.5
    if L == 0:
        return [x1], [y1]
    ux, uy = (x2 - x1) / L, (y2 - y1) / L
    nx, ny = -uy, ux
    lead = 0.2 * L
    pts = [(x1, y1), (x1 + ux * lead, y1 + uy * lead)]
    for k in range(6):
        f = lead + (L - 2 * lead) * (k + 0.5) / 6
        sg = 1 if k % 2 == 0 else -1
        pts.append((x1 + ux * f + nx * amp * sg, y1 + uy * f + ny * amp * sg))
    pts += [(x2 - ux * lead, y2 - uy * lead), (x2, y2)]
    return [p[0] for p in pts], [p[1] for p in pts]


for s in d["segments"]:
    r = Rectangle((s["llx"], s["lly"]), s["wx"], s["wy"], facecolor=LCOL.get(s["layer"], "#ccc"), edgecolor="none",
                  alpha=0.35, zorder=1 + s["layer"])
    ax2.add_patch(r)
    add(r, s["net"], layers[s["layer"]], "shape")

for r in rc["res"]:
    net = nodes[r["a"]]["net"]
    col = ncol(net)
    if r["via"] >= 0:
        cx, cy = r["x1"], r["y1"]
        b = Rectangle((cx - amp * 2, cy - amp * 2), amp * 4, amp * 4, fill=False, edgecolor=col, lw=1.8, zorder=20)
        ax2.add_patch(b)
        add(b, net, VIA, "res")
        t = ax2.text(cx + amp * 2.5, cy - amp * 2.5, f'via {fmt(r["ohm"])}', fontsize=7, zorder=21,
                     bbox=dict(fc="w", ec="none", alpha=0.7, pad=0.5))
        add(t, net, VIA, "val")
        continue
    lay = layers[r["layer"]]
    xs, ys = zigzag(r["x1"], r["y1"], r["x2"], r["y2"])
    ln, = ax2.plot(xs, ys, "-", color=col, lw=1.4, zorder=10)
    add(ln, net, lay, "res")
    horiz = abs(r["y2"] - r["y1"]) < 1e-9
    mx, my = (r["x1"] + r["x2"]) / 2, (r["y1"] + r["y2"]) / 2
    t = ax2.text(mx + (0 if horiz else amp * 2.5), my + (amp * 2.5 if horiz else 0), fmt(r["ohm"]), fontsize=7,
                 ha="center" if horiz else "left", va="bottom" if horiz else "center", color=col, zorder=21,
                 bbox=dict(fc="w", ec="none", alpha=0.75, pad=0.5))
    add(t, net, lay, "val")

cap_items = []  # dict per cap: parts, label, nets, layers, geometry
for ci, c in enumerate(caps):
    na, nb = nodes[c["a"]], nodes[c["b"]]
    x1, y1, x2, y2 = na["x"], na["y"], nb["x"], nb["y"]
    L = ((x2 - x1) ** 2 + (y2 - y1) ** 2) ** 0.5 or 1e-9
    ux, uy = (x2 - x1) / L, (y2 - y1) / L
    nx, ny = -uy, ux
    mx, my = (x1 + x2) / 2, (y1 + y2) / 2
    g = min(amp * 0.5, L * 0.12)
    pl = amp * 1.6
    col = "#d62728" if c["kind"] == "overlap" else "#1f77b4"
    ls = "-" if c["kind"] == "side" else "--"
    parts = [ax2.plot([x1, mx - ux * g], [y1, my - uy * g], ls, color=col, lw=0.9, zorder=12)[0],
             ax2.plot([mx + ux * g, x2], [my + uy * g, y2], ls, color=col, lw=0.9, zorder=12)[0]]
    for sgn in (-1, 1):
        px, py = mx + sgn * ux * g, my + sgn * uy * g
        parts.append(ax2.plot([px - nx * pl, px + nx * pl], [py - ny * pl, py + ny * pl], "-", color=col, lw=1.8,
                              zorder=13)[0])
    lab = ax2.text(mx + nx * pl * 1.3, my + ny * pl * 1.3, f'{c["fF"]:.3g} fF', fontsize=6.5, color=col, zorder=23,
                   bbox=dict(fc="w", ec="none", alpha=0.75, pad=0.4))
    cap_items.append(dict(parts=parts, lab=lab, n1=na["net"], n2=nb["net"], l1=layers[na["layer"]],
                          l2=layers[nb["layer"]], p1=(x1, y1), p2=(x2, y2)))

node_art = {}
for n in nodes:
    p, = ax2.plot(n["x"], n["y"], "o", ms=4, color="k", zorder=15)
    t = ax2.text(n["x"], n["y"], f' n{n["id"]}', fontsize=6, color="0.3", va="top", zorder=22)
    node_art[n["id"]] = (p, t)
node_layers = {n["id"]: {layers[n["layer"]]} for n in nodes}
for r in rc["res"]:
    for k in (r["a"], r["b"]):
        node_layers[k].add(VIA if r["via"] >= 0 else layers[r["layer"]])

hover = ax2.plot([], [], "-", color="#ffd400", lw=7, alpha=0.65, zorder=11, solid_capstyle="round")[0]
ax2.set_aspect("equal")
ax2.autoscale_view()
ax2.set_xlabel("um")
ax2.set_ylabel("um")
ax2.set_title(f'{d["design"]}: {len(nodes)} nodes, {len(rc["res"])} resistors, {len(caps)} coupling caps'
              "   -   click a cap for the 3D view")
ax2.legend(handles=[plt.Line2D([], [], color="#1f77b4", lw=1.5, label="sidewall cap (same layer)"),
                    plt.Line2D([], [], color="#d62728", lw=1.5, ls="--", label="overlap cap (adjacent layers)")],
           fontsize=7, loc="lower right")

layer_names = layers + [VIA]
a_l = fig.add_axes([0.01, 0.62, 0.16, 0.26])
a_l.set_title("Layers", fontsize=9, loc="left")
a_n = fig.add_axes([0.01, 0.31, 0.16, 0.28])
a_n.set_title("Nets", fontsize=9, loc="left")
a_o = fig.add_axes([0.01, 0.03, 0.16, 0.25])
a_o.set_title("Show", fontsize=9, loc="left")
for a in (a_l, a_n, a_o):
    a.set_frame_on(False)
w_l = CheckButtons(a_l, layer_names, [l in init_layers for l in layer_names])
w_n = CheckButtons(a_n, nets, [n in init_nets for n in nets])
OPTS = ["layout shapes", "resistors", "R values", "coupling caps", "C values", "nodes", "node ids"]
w_o = CheckButtons(a_o, OPTS, [True, True, True, True, True, True, False])
for i in range(len(nets)):
    w_n.labels[i].set_color(NCOL(i % 10))
    w_n.labels[i].set_fontweight("bold")
for w in (w_l, w_n, w_o):
    for lab in w.labels:
        lab.set_fontsize(9)
widgets2d = (w_l, w_n, w_o)
widget_axes = (a_l, a_n, a_o)


def cap_visible(ci, ls, ns, os_):
    it = cap_items[ci]
    return ns[nets[it["n1"]]] and ns[nets[it["n2"]]] and ls[it["l1"]] and ls[it["l2"]] and os_["coupling caps"]


def refresh(_=None):
    ls = dict(zip(layer_names, w_l.get_status()))
    ns = dict(zip(nets, w_n.get_status()))
    os_ = dict(zip(OPTS, w_o.get_status()))
    kopt = {"shape": "layout shapes", "res": "resistors", "val": "R values"}
    for art, net, lay, kind in tagged:
        art.set_visible(ns[nets[net]] and ls[lay] and os_[kopt[kind]])
    for ci, it in enumerate(cap_items):
        v = cap_visible(ci, ls, ns, os_)
        for p in it["parts"]:
            p.set_visible(v)
        it["lab"].set_visible(v and os_["C values"])
    for n in nodes:
        v = ns[nets[n["net"]]] and any(ls[l] for l in node_layers[n["id"]])
        node_art[n["id"]][0].set_visible(v and os_["nodes"])
        node_art[n["id"]][1].set_visible(v and os_["node ids"])
    fig.canvas.draw_idle()


for w in widgets2d:
    w.on_clicked(refresh)


def visible_state():
    return (dict(zip(layer_names, w_l.get_status())), dict(zip(nets, w_n.get_status())),
            dict(zip(OPTS, w_o.get_status())))


PICK_PX = 14.0


def nearest_cap(event, tol_px=PICK_PX):
    """(cap within tol_px of the mouse or None, nearest visible cap, its distance in pixels).
    Distance is to the line drawn between the cap's two nodes."""
    ls, ns, os_ = visible_state()
    best, bd = None, float("inf")
    P = np.array([event.x, event.y])
    for ci, it in enumerate(cap_items):
        if not cap_visible(ci, ls, ns, os_):
            continue
        A = ax2.transData.transform(it["p1"])
        B = ax2.transData.transform(it["p2"])
        AB = B - A
        L2 = float(AB @ AB)
        t = 0.0 if L2 == 0 else max(0.0, min(1.0, float((P - A) @ AB) / L2))
        dist = float(np.linalg.norm(P - (A + t * AB)))
        if dist < bd:
            best, bd = ci, dist
    return (best if bd <= tol_px else None), best, bd


# ------------------------------------------------------------------ 3D view
FACES = [(0, 1, 2, 3), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)]


def box_faces(x1, y1, z1, x2, y2, z2):
    v = np.array([[x1, y1, z1], [x2, y1, z1], [x2, y2, z1], [x1, y2, z1],
                  [x1, y1, z2], [x2, y1, z2], [x2, y2, z2], [x1, y2, z2]])
    return [v[list(f)] for f in FACES]


def seg_box(s):
    z0, t = layer_z[s["layer"]]
    return (s["llx"], s["lly"], z0, s["llx"] + s["wx"], s["lly"] + s["wy"], z0 + t)


def poly(ax, faces, fc, ec, alpha, lw=0.8, z=1, ls="-"):
    pc = Poly3DCollection(faces, facecolors=to_rgba(fc, alpha), edgecolors=to_rgba(ec, 0.95), linewidths=lw,
                          linestyles=ls)
    ax.add_collection3d(pc)
    pc.set_zorder(z)
    return pc


def wall_face(axis, pos, lo, hi, z1, z2):
    if axis == "x":
        return np.array([[pos, lo, z1], [pos, hi, z1], [pos, hi, z2], [pos, lo, z2]])
    return np.array([[lo, pos, z1], [hi, pos, z1], [hi, pos, z2], [lo, pos, z2]])


def cap_axis_coord(c, axis):
    """position of the cap's nodes along the run (y when the walls face across x, else x)"""
    k = "y" if axis == "x" else "x"
    return nodes[c["a"]][k], nodes[c["b"]][k]


def catchment(ci, p):
    """interval of the run whose capacitance lands on this cap (pi: half of each neighbouring piece), or None"""
    c = caps[ci]
    pcs = pair_caps.get(c["pair"], [])
    coords = []
    for j in pcs:
        u, v = cap_axis_coord(caps[j], p["axis"])
        if abs(u - v) > 1e-6:
            return None  # an end-facing wall or a mixed pair: no clean per-position split
        coords.append(u)
    pos, _ = cap_axis_coord(c, p["axis"])
    eps = 1e-6
    iv = next(((lo, hi) for lo, hi in run_intervals(p) if lo - eps <= pos <= hi + eps), None)
    if iv is None:
        return None
    prev = [x for x in coords if iv[0] - eps <= x < pos - eps]
    nxt = [x for x in coords if pos + eps < x <= iv[1] + eps]
    lo = pos if not prev else (max(prev) + pos) / 2
    hi = pos if not nxt else (min(nxt) + pos) / 2
    return lo, hi


def show3d(ci):
    c = caps[ci]
    p = pairs[c["pair"]]
    sa, sb = segs[p["a"]], segs[p["b"]]
    na, nb = nodes[c["a"]], nodes[c["b"]]
    x1, y1, z1, x2, y2, z2 = p["box"]
    ax3.cla()
    ax3.computed_zorder = False
    side = p["type"] == "side"
    margin = max(0.3, 1.5 * p["gap"]) if side else 0.3
    win = (x1 - margin, y1 - margin, x2 + margin, y2 + margin)  # around the slab; shapes are clipped to it

    def clipped(s):
        bx = seg_box(s)
        nx1, ny1, nx2, ny2 = max(bx[0], win[0]), max(bx[1], win[1]), min(bx[3], win[2]), min(bx[4], win[3])
        return None if nx1 >= nx2 or ny1 >= ny2 else (nx1, ny1, bx[2], nx2, ny2, bx[5])

    # context shapes, then the two shapes, then blockers
    zdraw = []
    for i, sg in segs.items():
        if i in (p["a"], p["b"]):
            continue
        bx = clipped(sg)
        if bx is None:
            continue
        blk = i in p["blockers"]
        poly(ax3, box_faces(*bx), "#777777" if blk else ncol(sg["net"]), "#444444",
             0.50 if blk else 0.10, lw=1.0 if blk else 0.4, z=2 if blk else 1, ls="--" if blk else "-")
        zdraw += [bx[2], bx[5]]
    for sg in (sa, sb):
        bx = clipped(sg)
        poly(ax3, box_faces(*bx), ncol(sg["net"]), "#222222", 0.30, lw=1.0, z=3)
        zdraw += [bx[2], bx[5]]
    # the slab (the dielectric the capacitance is computed across)
    poly(ax3, box_faces(x1, y1, z1, x2, y2, z2), "#ffee00", "#b59f00", 0.35 if side else 0.5, lw=1.2, z=4)
    notes = []
    if side:
        axis = p["axis"]
        lo, hi = (y1, y2) if axis == "x" else (x1, x2)
        wa = (x1 if abs(sa["llx"] + sa["wx"] - x1) < 1e-6 else x2) if axis == "x" else \
             (y1 if abs(sa["lly"] + sa["wy"] - y1) < 1e-6 else y2)
        wb = (x2 if wa == x1 else x1) if axis == "x" else (y2 if wa == y1 else y1)
        # whole run faded (blocked part stays faded), clear stretches solid
        for pos, s in ((wa, sa), (wb, sb)):
            poly(ax3, [wall_face(axis, pos, lo, hi, z1, z2)], "#bbbbbb", "#888888", 0.35, lw=0.6, z=5)
            if CAP_ENV and p.get("pieces"):
                # every piece carries C now: clear pieces solid, blocked pieces (span > 0) half-transparent + dashed
                for a, b, _dB, _dA, span, _f in p["pieces"]:
                    blocked = span > 0
                    poly(ax3, [wall_face(axis, pos, a, b, z1, z2)], ncol(s["net"]), "#111111",
                         0.45 if blocked else 0.92, lw=1.3, z=6, ls="--" if blocked else "-")
            else:
                for a, b in p.get("clear_iv", [(lo, hi)]):
                    poly(ax3, [wall_face(axis, pos, a, b, z1, z2)], ncol(s["net"]), "#111111", 0.92, lw=1.3, z=6)
        cat = catchment(ci, p)
        if cat and cat[1] - cat[0] > 1e-9:
            off = 0.004 * (1 if True else -1)
            for pos, sgn in ((wa, -1 if wa == min(wa, wb) else 1), (wb, -1 if wb == min(wa, wb) else 1)):
                # nudge the highlight into the slab side so it is not z-fighting with the wall
                inward = -sgn * off
                poly(ax3, [wall_face(axis, pos + inward, cat[0], cat[1], z1, z2)], "#ff00ff", "#8a008a", 0.98, lw=1.6, z=7)
            notes.append(f"magenta = the part of the run whose C lands on this cap: {cat[0]:.3f} .. {cat[1]:.3f} um "
                         f"({cat[1] - cat[0]:.3f} um)")
        else:
            notes.append("no per-position split for this pair (a wall that faces an end / mixed): the whole run feeds it")
        # gap dimension
        zm = (z1 + z2) / 2
        mid = (lo + hi) / 2
        if axis == "x":
            ax3.plot([x1, x2], [mid, mid], [zm, zm], "-", color="k", lw=1.2, zorder=8)
            ax3.text((x1 + x2) / 2, mid, z2 + 0.02, f'gap {p["gap"]:.3g} um', fontsize=8, ha="center", zorder=9)
        else:
            ax3.plot([mid, mid], [y1, y2], [zm, zm], "-", color="k", lw=1.2, zorder=8)
            ax3.text(mid, (y1 + y2) / 2, z2 + 0.02, f'gap {p["gap"]:.3g} um', fontsize=8, ha="center", zorder=9)
        ax3.set_title(f'cap {ci}: sidewall coupling {nets[sa["net"]]} <-> {nets[sb["net"]]}  ({layers[sa["layer"]]})',
                      fontsize=10)
    else:
        lo_s, hi_s = (sa, sb) if sa["layer"] < sb["layer"] else (sb, sa)
        for s, zf in ((lo_s, z1), (hi_s, z2)):
            poly(ax3, [np.array([[x1, y1, zf], [x2, y1, zf], [x2, y2, zf], [x1, y2, zf]])], ncol(s["net"]), "#111111",
                 0.92, lw=1.5, z=6)
        notes.append("solid squares = the two overlapping surfaces: top of the lower wire, bottom of the upper wire")
        notes.append("this cap is one of four corner pieces of the overlap (C/4 each)" if len(pair_caps.get(c["pair"], [])) == 4
                     else "")
        ax3.set_title(f'cap {ci}: overlap coupling {nets[sa["net"]]} ({layers[sa["layer"]]}) <-> '
                      f'{nets[sb["net"]]} ({layers[sb["layer"]]})', fontsize=10)
    # the two RC nodes of the cap and the cap itself
    zA = layer_z[na["layer"]][0] + layer_z[na["layer"]][1] / 2
    zB = layer_z[nb["layer"]][0] + layer_z[nb["layer"]][1] / 2
    ax3.plot([na["x"], nb["x"]], [na["y"], nb["y"]], [zA, zB], "-", color="k", lw=3.2, zorder=10)
    ax3.plot([na["x"]], [na["y"]], [zA], "o", color=ncol(na["net"]), mec="k", ms=9, zorder=11)
    ax3.plot([nb["x"]], [nb["y"]], [zB], "o", color=ncol(nb["net"]), mec="k", ms=9, zorder=11)
    ax3.text(na["x"], na["y"], zA + 0.04, f' n{na["id"]}', fontsize=8, zorder=12)
    ax3.text(nb["x"], nb["y"], zB + 0.04, f' n{nb["id"]}', fontsize=8, zorder=12)
    # axes: true x/y and true z tick values, z stretched so the thin layers are visible
    zlo, zhi = min(zdraw + [zA, zB, z1]) - 0.02, max(zdraw + [zA, zB, z2]) + 0.12
    ax3.set_xlim(win[0], win[2])
    ax3.set_ylim(win[1], win[3])
    ax3.set_zlim(zlo, zhi)
    dx, dy = win[2] - win[0], win[3] - win[1]
    ax3.set_box_aspect((dx, dy, min(8.0, max(1.0, 0.35 * max(dx, dy) / (zhi - zlo))) * (zhi - zlo)))
    ax3.set_xlabel("x (um)")
    ax3.set_ylabel("y (um)")
    ax3.set_zlabel("z (um)")
    ax3.view_init(elev=args.elev, azim=args.azim)
    # info panel
    axi.cla()
    axi.axis("off")
    pc = pair_caps.get(c["pair"], [])
    ptot = sum(caps[j]["fF"] for j in pc)
    lines = [f'CAP {ci}', f'{c["fF"]:.6g} fF', "",
             f'nets: {nets[na["net"]]}  <->  {nets[nb["net"]]}',
             f'kind: {"sidewall (same layer)" if side else "overlap (adjacent layers)"}',
             f'nodes: n{na["id"]} ({na["x"]:.3f}, {na["y"]:.3f})   n{nb["id"]} ({nb["x"]:.3f}, {nb["y"]:.3f})', "",
             f'shapes: seg {p["a"]} ({nets[sa["net"]]}, {layers[sa["layer"]]})   seg {p["b"]} ({nets[sb["net"]]}, {layers[sb["layer"]]})',
             f'pair {c["pair"]}: C(pair) = {p["fF"]:.6g} fF  in {len(pc)} cap(s); this cap = {100 * c["fF"] / ptot:.1f}%']
    if side:
        lines += [f'gap (wall to wall): {p["gap"]:.4g} um', f'facing run: {p["extent"]:.4g} um', f'clear (not blocked): {p["clear"]:.4g} um']
        if CAP_ENV and p.get("pieces"):
            lines += [f'C with no env and no blocking: {p["raw_fF"]:.6g} fF',
                      'CAP_ENV ON: C = sum len*c(s,dB,dA)*frac(s,span)',
                      '  lo..hi (um)      dB   dA   span   fF']
            for a, b, dB, dA, span, f in p["pieces"][:8]:
                lines.append(f'  {a:6.3f}..{b:<6.3f} {dB:4.2f} {dA:4.2f} {span:5.3f} {f:.2e}')
            if len(p["pieces"]) > 8:
                lines.append(f'  ... {len(p["pieces"]) - 8} more pieces')
        else:
            lines += [f'C before blocking: {p["raw_fF"]:.6g} fF']
        lines += [f'blocked by: {", ".join("seg %d (%s)" % (b, nets[segs[b]["net"]]) for b in p["blockers"]) or "nothing"}']
    else:
        lines += [f'overlap area: {p["extent"]:.4g} um^2', f'vertical gap: {p["gap"]:.4g} um']
    lines += [""] + [n for n in notes if n] + ["", "b / Esc: back     [ ]: previous / next cap"]
    wrapped = []
    for ln in lines:
        wrapped += textwrap.wrap(ln, 52, subsequent_indent="    ") or [""]
    axi.text(0.0, 1.0, "\n".join(wrapped), va="top", ha="left", fontsize=9, family="monospace",
             transform=axi.transAxes)


# ------------------------------------------------------------------ mode switching
def set_mode(mode, ci=None):
    state["mode"] = mode
    state["cap"] = ci
    two = mode == "2d"
    ax2.set_visible(two)
    for a in widget_axes:
        a.set_visible(two)
    for w in widgets2d:
        w.active = two
    ax3.set_visible(not two)
    axi.set_visible(not two)
    ax_back.set_visible(not two)
    btn_back.active = not two
    if not two:
        show3d(ci)
        status.set_text("left-drag rotates, right-drag zooms")
    else:
        status.set_text(IDLE_MSG)
    fig.canvas.draw_idle()


btn_back.on_clicked(lambda _e: set_mode("2d"))


IDLE_MSG = "hover a cap to highlight it, click (or press e) to open its 3D view"
last_mouse = {"x": None, "y": None}


def safe(fn):
    """callbacks must never die silently: show the error in the status line and on the console"""
    def wrapper(*a, **k):
        try:
            return fn(*a, **k)
        except Exception as e:  # noqa
            import traceback
            traceback.print_exc()
            status.set_text(f"error: {e!r}  (see console)")
            fig.canvas.draw_idle()
    return wrapper


def tool_active():
    tb = getattr(fig.canvas, "toolbar", None)
    mode = getattr(tb, "mode", "") if tb is not None else ""
    return str(mode) != "", str(mode)


def open_under(x, y, from_key=False):
    class E:  # minimal event with pixel coordinates
        pass
    e = E()
    e.x, e.y = x, y
    hit, near, dist = nearest_cap(e)
    if hit is not None:
        set_mode("3d", hit)
    elif near is None:
        status.set_text("no coupling cap is visible (check 'coupling caps' and the layer / net ticks)")
    else:
        status.set_text(f"no cap within {PICK_PX:.0f} px of the click (nearest: cap {near}, {dist:.0f} px away)")
    fig.canvas.draw_idle()


@safe
def on_click(ev):
    if state["mode"] != "2d" or ev.inaxes is not ax2 or ev.button != 1:
        return
    active, mode = tool_active()
    if active:
        status.set_text(f"the toolbar '{mode}' tool is active, so clicks are not used: click its icon again to turn it off "
                        "(or hover a cap and press e)")
        fig.canvas.draw_idle()
        return
    open_under(ev.x, ev.y)


@safe
def on_move(ev):
    if ev.x is not None:
        last_mouse["x"], last_mouse["y"] = ev.x, ev.y
    if state["mode"] != "2d" or ev.inaxes is not ax2:
        return
    hit, near, dist = nearest_cap(ev)
    if hit is None:
        hover.set_data([], [])
        status.set_text(IDLE_MSG)
    else:
        it = cap_items[hit]
        hover.set_data([it["p1"][0], it["p2"][0]], [it["p1"][1], it["p2"][1]])
        c = caps[hit]
        status.set_text(f'cap {hit}: {nets[it["n1"]]} - {nets[it["n2"]]}   {c["fF"]:.4g} fF   {c["kind"]}   (click or press e to open in 3D)')
    fig.canvas.draw_idle()


@safe
def on_key(ev):
    if state["mode"] == "2d":
        if ev.key in ("e", "enter") and last_mouse["x"] is not None:
            open_under(last_mouse["x"], last_mouse["y"], True)  # works even while a toolbar tool is active
        return
    if ev.key in ("b", "escape", "backspace"):
        set_mode("2d")
    elif ev.key in ("]", "right"):
        set_mode("3d", (state["cap"] + 1) % len(caps))
    elif ev.key in ("[", "left"):
        set_mode("3d", (state["cap"] - 1) % len(caps))


fig.canvas.mpl_connect("button_press_event", on_click)
fig.canvas.mpl_connect("motion_notify_event", on_move)
fig.canvas.mpl_connect("key_press_event", on_key)

refresh()
set_mode("2d")
if args.cap is not None:
    if not 0 <= args.cap < len(caps):
        raise SystemExit(f"cap {args.cap} does not exist (0..{len(caps) - 1}); use --list")
    set_mode("3d", args.cap)
if args.save:
    fig.savefig(args.save, dpi=120)
    print("wrote", args.save)
else:
    plt.show()