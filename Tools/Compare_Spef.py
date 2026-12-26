#!/usr/bin/env python3
"""Compare two SPEF files of the same design net by net (e.g. pex against OpenRCX).

  python3 Tools/Compare_Spef.py ours.spef reference.spef [--csv nets.csv] [--min-ff 0.5]

Per net found in both: total capacitance, ground part, coupling part, and the resistance from the driver to each
load (the cheapest resistor path, exact for a tree).  Prints how far "ours" is from "reference": mean |difference|,
median, signed mean and the share within 10% / 20%, for nets whose reference total is at least --min-ff.
Pins are matched by instance:pin names (each file's NAME_MAP is applied), so the two files may number things
differently.  Neither file is assumed to be right: the numbers say how the two differ.
"""
import argparse, heapq, statistics
from collections import defaultdict



def parse(path):
    """-> {net: dict(total, ground, coupling, pins {name: dir}, res [(a, b, ohm)])} (capacitance in fF)"""
    name_map, nets, unit = {}, {}, 1.0

    def real(s):
        if not s.startswith("*"):
            return s
        head, sep, tail = s.partition(":")
        return name_map.get(head, head) + sep + tail

    sec, d = None, None
    for line in open(path):
        f = line.split()
        if not f:
            continue
        k = f[0]
        if k == "*C_UNIT":
            unit = float(f[1]) * {"PF": 1e3, "FF": 1.0, "NF": 1e6}[f[2].upper()]
        elif k == "*NAME_MAP":
            sec = "map"
        elif k == "*D_NET":
            d = dict(total=float(f[2]) * unit, ground=0.0, coupling=0.0, pins={}, res=[])
            nets[real(f[1])] = d; sec = None
        elif k in ("*CONN", "*CAP", "*RES"):
            sec = k
        elif k == "*END":
            sec, d = None, None
        elif sec == "map" and k.startswith("*") and k[1:].isdigit() and len(f) >= 2:
            name_map[k] = f[1]
        elif k.startswith("*") and sec == "map":
            sec = None
        elif sec == "*CONN" and k in ("*I", "*P"):
            d["pins"][real(f[1])] = f[2]
        elif sec == "*CAP" and len(f) == 3:
            d["ground"] += float(f[2]) * unit
        elif sec == "*CAP" and len(f) >= 4:
            d["coupling"] += float(f[3]) * unit
        elif sec == "*RES" and len(f) >= 4:
            d["res"].append((real(f[1]), real(f[2]), float(f[3])))
    return nets


def driver_to_loads(d):
    """{load pin: ohms on the cheapest path from the driver}; None if the net has no single driver"""
    drivers = [p for p, dr in d["pins"].items() if dr == "O"] or [p for p, dr in d["pins"].items() if dr == "I" and ":" not in p]
    if len(drivers) != 1:
        return None
    adj = defaultdict(list)
    for a, b, r in d["res"]:
        adj[a].append((b, r)); adj[b].append((a, r))
    dist = {drivers[0]: 0.0}
    heap = [(0.0, drivers[0])]
    while heap:
        c, u = heapq.heappop(heap)
        if c > dist.get(u, 1e300):
            continue
        for v, r in adj[u]:
            if c + r < dist.get(v, 1e300):
                dist[v] = c + r; heapq.heappush(heap, (c + r, v))
    return {p: dist.get(p) for p in d["pins"] if p != drivers[0]}


def stats(pairs):
    errs = [(o - r) / r * 100 for o, r in pairs if r > 0]
    if not errs:
        return "no nets"
    a = [abs(e) for e in errs]
    return (f"n={len(errs):5d}  mean |diff| {statistics.mean(a):5.1f}%  median |diff| {statistics.median(a):5.1f}%  "
            f"signed mean {statistics.mean(errs):+6.1f}%  within 10% {100 * sum(x <= 10 for x in a) / len(a):3.0f}%  "
            f"within 20% {100 * sum(x <= 20 for x in a) / len(a):3.0f}%")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("ours"); ap.add_argument("reference")
    ap.add_argument("--csv"); ap.add_argument("--min-ff", type=float, default=0.5)
    a = ap.parse_args()
    O, R = parse(a.ours), parse(a.reference)
    common = sorted(set(O) & set(R))
    print(f"{a.ours}: {len(O)} nets   {a.reference}: {len(R)} nets   in both: {len(common)}")
    only_r = sorted(set(R) - set(O))
    if only_r:
        print(f"  only in the reference: {len(only_r)} (e.g. {only_r[:5]})")
    sel = [n for n in common if R[n]["total"] >= a.min_ff]
    so, sr = sum(O[n]["total"] for n in sel), sum(R[n]["total"] for n in sel)
    print(f"\nnets with reference total >= {a.min_ff} fF: {len(sel)}; sum of totals ours {so:.1f} fF, reference {sr:.1f} fF "
          f"({(so / sr - 1) * 100:+.1f}%)")
    print("  total capacitance   " + stats([(O[n]["total"], R[n]["total"]) for n in sel]))
    print(f"  split  ours: ground {sum(O[n]['ground'] for n in sel):.1f} + coupling {sum(O[n]['coupling'] for n in sel):.1f} fF"
          f"   reference: ground {sum(R[n]['ground'] for n in sel):.1f} + coupling {sum(R[n]['coupling'] for n in sel):.1f} fF")
    rpairs, rows = [], []
    for n in sel:
        lo, lr = driver_to_loads(O[n]), driver_to_loads(R[n])
        rmax_o = rmax_r = None
        if lo and lr:
            both = [p for p in lr if lo.get(p) is not None and lr.get(p) is not None]
            if both:
                rmax_o, rmax_r = max(lo[p] for p in both), max(lr[p] for p in both)
                if rmax_r > 1:
                    rpairs.append((rmax_o, rmax_r))
        rows.append((n, O[n]["total"], R[n]["total"], O[n]["ground"], R[n]["ground"], O[n]["coupling"], R[n]["coupling"],
                     rmax_o, rmax_r))
    print("  driver to farthest load resistance (nets > 1 ohm)  " + stats(rpairs))
    print(f"    sum ours {sum(o for o, _ in rpairs):.0f} ohm, reference {sum(r for _, r in rpairs):.0f} ohm")
    big = sorted(rows, key=lambda r: -abs(r[1] - r[2]))[:10]
    print("\nlargest total differences (fF):  net  ours  reference")
    for r in big:
        print(f"  {r[0]:40s} {r[1]:9.3f} {r[2]:9.3f}  ({(r[1] / r[2] - 1) * 100:+.0f}%)")
    if a.csv:
        with open(a.csv, "w") as f:
            f.write("net,ours_total_fF,ref_total_fF,ours_ground_fF,ref_ground_fF,ours_coupling_fF,ref_coupling_fF,ours_rmax_ohm,ref_rmax_ohm\n")
            for r in rows:
                f.write(",".join([r[0]] + ["" if v is None else f"{v:.6g}" for v in r[1:]]) + "\n")
        print(f"\nwrote {a.csv}")


if __name__ == "__main__":
    main()