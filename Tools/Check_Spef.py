#!/usr/bin/env python3
"""Check a SPEF written by pex against pex's own result (.sampex) and the pins file.

  python3 Tools/Check_Spef.py out.spef out.sampex [--pins out.def.pins]

Checks: the file parses (header, NAME_MAP, PORTS, every *D_NET with *CONN / *CAP / *RES / *END); each net's total is
the sum of its *CAP lines; every coupling capacitor appears in both nets with the same value; the coupling between two
written nets adds up to pex's coupling for that net pair; each net's ground + coupling to nets not written equals
pex's ground + its coupling to those nets; the *RES graph of each net is connected; every connected pin is on its net.
"""
import argparse, json, re, sys
from collections import defaultdict


def parse_spef(path):
    tk = open(path).read().split()
    hdr, name_map, ports, nets = {}, {}, {}, {}
    i = 0
    while i < len(tk):
        t = tk[i]
        if t == "*NAME_MAP":
            i += 1
            while i + 1 < len(tk) and re.fullmatch(r"\*\d+", tk[i]):
                name_map[tk[i]] = tk[i + 1]; i += 2
        elif t == "*PORTS":
            i += 1
            while i + 1 < len(tk) and not tk[i].startswith("*") or (i < len(tk) and tk[i] not in ("*D_NET",) and not tk[i].startswith("*D")):
                if tk[i].startswith("*"):
                    break
                ports[tk[i]] = tk[i + 1]; i += 2
        elif t == "*D_NET":
            net = dict(total=float(tk[i + 2]), conn=[], nodes=[], cap=[], res=[])
            name = tk[i + 1]
            i += 3
            sec = None
            while tk[i] != "*END":
                if tk[i] in ("*CONN", "*CAP", "*RES"):
                    sec = tk[i]; i += 1
                elif sec == "*CONN":
                    kind = tk[i]
                    if kind in ("*I", "*P"):
                        j = i + 3
                        info = dict(kind=kind, name=tk[i + 1], dir=tk[i + 2])
                        while j < len(tk) and tk[j] in ("*C", "*D", "*L", "*S"):
                            if tk[j] == "*C": info["xy"] = (float(tk[j + 1]), float(tk[j + 2])); j += 3
                            elif tk[j] == "*D": info["cell"] = tk[j + 1]; j += 2
                            else: j += 2
                        net["conn"].append(info); i = j
                    elif kind == "*N":
                        net["nodes"].append(tk[i + 1]); i += 5
                    else:
                        sys.exit(f"parse error: unexpected {kind} in *CONN of {name}")
                elif sec == "*CAP":
                    k = i + 1; vals = []
                    while not re.fullmatch(r"[-+]?\d*\.?\d+(e[-+]?\d+)?", tk[k], re.I) or len(vals) == 0:
                        vals.append(tk[k]); k += 1
                    # vals = node [othernode]; tk[k] = value
                    net["cap"].append((vals, float(tk[k]))); i = k + 1
                elif sec == "*RES":
                    net["res"].append((tk[i + 1], tk[i + 2], float(tk[i + 3]))); i += 4
                else:
                    sys.exit(f"parse error at token {i} ({tk[i]}) in {name}")
            nets[name] = net
            i += 1
        else:
            if t.startswith("*") and i + 1 < len(tk) and t in ("*C_UNIT", "*R_UNIT", "*T_UNIT", "*L_UNIT"):
                hdr[t] = (tk[i + 1], tk[i + 2]); i += 3
            else:
                i += 1
    return hdr, name_map, ports, nets


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("spef"); ap.add_argument("sampex"); ap.add_argument("--pins")
    a = ap.parse_args()
    hdr, name_map, ports, nets = parse_spef(a.spef)
    cs = {"PF": 1e3, "FF": 1.0, "NF": 1e6}[hdr["*C_UNIT"][1]] * float(hdr["*C_UNIT"][0])   # -> fF
    real = lambda n: name_map.get(n, n)
    def net_of_node(node):
        if node.startswith("*") and ":" in node:
            return real(node.split(":")[0])
        return None
    problems = []
    # totals, and coupling symmetry
    coupling = defaultdict(float)
    seen = defaultdict(list)
    ground = defaultdict(float)
    for nm, n in nets.items():
        net = real(nm)
        tot = sum(v for _, v in n["cap"])
        if abs(tot - n["total"]) > 1e-5 * max(tot, 1e-9) + 1e-12:
            problems.append(f"{net}: *D_NET total {n['total']} but its caps add up to {tot}")
        for nodes, v in n["cap"]:
            if len(nodes) == 1:
                ground[net] += v * cs
            else:
                seen[tuple(sorted(nodes))].append(v)
    pin_net = {}
    for nm, n in nets.items():
        for c in n["conn"]:
            pin_net[c["name"]] = real(nm)
    for nodes, vs in seen.items():
        if len(vs) != 2 or abs(vs[0] - vs[1]) > 1e-12:
            problems.append(f"coupling {nodes} listed {len(vs)} times / values {vs}")
        nets2 = [net_of_node(x) or pin_net.get(x) for x in nodes]
        coupling[tuple(sorted(nets2))] += vs[0] * cs
    # against pex
    d = json.load(open(a.sampex))
    names = [x["name"] for x in d["nets"]]
    written = {real(nm) for nm in nets}
    pex_pair = defaultdict(float)
    pex_ground = {x["name"]: x.get("ground_fF", 0.0) for x in d["nets"]}
    for e in d["coupling"]:
        A, B = names[e["a"]], names[e["b"]]
        c = e["side_fF"] + e["overlap_fF"]
        if A in written and B in written:
            pex_pair[tuple(sorted((A, B)))] += c
        else:
            for x, y in ((A, B), (B, A)):
                if x in written and y not in written:
                    pex_ground[x] = pex_ground.get(x, 0) + c
    worst_pair = max([abs(coupling.get(k, 0) - pex_pair.get(k, 0)) for k in set(coupling) | set(pex_pair)] or [0])
    worst_ground = max([abs(ground.get(k, 0) - pex_ground.get(k, 0)) for k in written] or [0])
    if worst_pair > 1e-6: problems.append(f"coupling per net pair differs from pex by up to {worst_pair:.3g} fF")
    if worst_ground > 1e-6: problems.append(f"ground (with coupling to unwritten nets) differs from pex by up to {worst_ground:.3g} fF")
    # resistor graph connected
    split = []
    for nm, n in nets.items():
        parent = {}
        def find(x):
            parent.setdefault(x, x)
            while parent[x] != x:
                parent[x] = parent[parent[x]]; x = parent[x]
            return x
        allnodes = set(n["nodes"]) | {c["name"] for c in n["conn"]}
        for nodes, _ in n["cap"]:
            if net_of_node(nodes[0]) == real(nm) or nodes[0] in allnodes: allnodes.add(nodes[0])
        for x, y, _ in n["res"]:
            parent[find(x)] = find(y); allnodes |= {x, y}
        roots = {find(x) for x in allnodes}
        if len(roots) > 1: split.append((real(nm), len(roots)))
    # pins
    missing = []
    if a.pins:
        for line in open(a.pins):
            f = line.split("#")[0].split()
            if not f or f[0] not in ("PIN", "PORT"): continue
            label, net = (f"{f[1]}:{f[2]}", f[3]) if f[0] == "PIN" else (f[1], f[2])
            if net in written and pin_net.get(label) != net and (label, net) not in missing:
                missing.append((label, net))
    nres = sum(len(n["res"]) for n in nets.values()); ncap = sum(len(n["cap"]) for n in nets.values())
    print(f"{a.spef}: {len(nets)} nets, {len(ports)} ports, {sum(len(n['conn']) for n in nets.values())} pins/ports on nets, "
          f"{ncap} caps, {nres} resistors")
    print(f"  coupling between written nets {sum(coupling.values()):.4f} fF, pex {sum(pex_pair.values()):.4f} fF (largest pair difference {worst_pair:.2e})")
    print(f"  ground incl. coupling to unwritten nets {sum(ground.values()):.4f} fF, pex {sum(pex_ground[k] for k in written):.4f} fF (largest net difference {worst_ground:.2e})")
    print(f"  nets whose resistors do not join all their nodes: {len(split)}" + (f"  e.g. {split[:4]}" if split else ""))
    if a.pins: print(f"  connected pins / ports not found on their net: {len(missing)}" + (f"  e.g. {missing[:4]}" if missing else ""))
    for p in problems[:10]: print("  PROBLEM:", p)
    print("PASS" if not problems else "FAIL")
    return 0 if not problems else 1


if __name__ == "__main__":
    sys.exit(main())