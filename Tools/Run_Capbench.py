#!/usr/bin/env python3
"""Run SAMPEX on CapBench windows and compare with the true values (RWCap) and with OpenRCX.

    python3 Run_Capbench.py --dir capbench/small --jobs 8                  # every window that has RWCap labels
    python3 Run_Capbench.py --dir capbench/small --limit 200 --jobs 8      # first 200 (by name) only
    python3 Run_Capbench.py --dir capbench/small --openrcx-only --jobs 8   # only windows that also have OpenRCX
    options: --pex ../pex  --tech ../Tables/Tech_Capbench.cfg  --cap-env on|off  --out capbench_run  --keep (keep DEF/sampex)

Per window: CAP3D -> DEF (Cap3d_To_Def.py, same metal geometry RWCap solved on) -> pex -> .sampex, then:
  A  COUPLING per net pair: SAMPEX (sidewall + overlap) against RWCap's coupling between the same two nets
  B  TOTAL per net: SAMPEX's total (sum of its couplings, plus its ground capacitance with --ground on) against
     RWCap's total.  With ground on, the coupling-only total is kept too (column sampex_coupling), and the ground
     itself is compared with RWCap's "ground" (its total minus its couplings, which also holds the field to the
     window's box walls -- see claude/ground_capacitance.md: a physical substrate value is expected to be lower)
  C  OpenRCX's total against RWCap's total, on the same nets (only windows with labels_openrcx; those labels
     cover the routed DEF nets only)
Written to <out>/: nets.csv (one row per net and window), pairs.csv (one row per net pair and window), and the
summary printed at the end (also summary.txt).  Results are cached per window in <out>/win/*.json, so a rerun
skips finished windows (delete <out> after changing the tech file or the captable).
Capacitance in fF.
"""
import argparse, csv, json, os, statistics, subprocess, sys, tempfile, time
import concurrent.futures as cf

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import Cap3d_To_Def, Spef_Lite


def run_window(task):
    w, a = task
    cache = os.path.join(a.out, "win", w + ".json")
    if os.path.exists(cache):
        return json.load(open(cache))
    d = a.dir
    work = os.path.join(a.out, "work") if a.keep else tempfile.mkdtemp(prefix="cb_")
    os.makedirs(work, exist_ok=True)
    df, sx = os.path.join(work, w + ".def"), os.path.join(work, w + ".sampex")
    t0 = time.time()
    if a.window_def:        # the CapBench window DEF as it is (routing only: what OpenRCX reads), not the CAP3D metal
        df = os.path.join(d, "def", w + ".def")
    elif a.lef_mode:        # post-route mode: window DEF + cell LEFs (pins as their nets' metal, OBS) -> Lef_To_Def.py
        import Lef_To_Def
        Lef_To_Def.convert(os.path.join(d, "def", w + ".def"), a.lef_mode[0], a.lef_mode[1], df)
    elif a.gds_mode:        # full geometry in a real flow: window DEF + cell GDS -> Gds_To_Def.py
        import Gds_To_Def
        Gds_To_Def.convert_routed(os.path.join(d, "def", w + ".def"), a.gds_mode[0], a.gds_mode[1], a.gds_mode[2:], df)
    else:
        Cap3d_To_Def.to_def(os.path.join(d, "cap3d", w + ".cap3d"), df, w)
    cmd = [a.pex, df, a.tech, sx, f"--cap-env={a.cap_env}"] + ([f"--interlayer={a.interlayer}"] if a.interlayer else []) + ([f"--arm={a.arm}"] if a.arm else []) + ([f"--dedup={a.dedup}"] if a.dedup else []) + ([f"--halo={a.halo}"] if a.halo else []) + ([f"--ends={a.ends}"] if a.ends else []) + ([f"--end-env={a.end_env}"] if a.end_env else []) + ([f"--ground={a.ground}"] if a.ground else []) + ([f"--ground-mirror={a.ground_mirror}"] if a.ground_mirror else []) + ([f"--ground-uncounted={a.ground_uncounted}"] if a.ground_uncounted else []) + ([f"--parallel-width-at-edge={a.parallel_width_at_edge}"] if a.parallel_width_at_edge else []) + ([f"--samelayer-outer={a.samelayer_outer}"] if a.samelayer_outer else []) + ([f"--end-facing={a.end_facing}"] if a.end_facing else []) + ([f"--third-layer={a.third_layer}"] if a.third_layer else []) + ([f"--long-arm={a.long_arm}"] if a.long_arm else []) + ([f"--end-capenv={a.end_capenv}"] if a.end_capenv else []) + ([f"--ground-section={a.ground_section}"] if a.ground_section is not None else [])
    p = subprocess.run(cmd, capture_output=True, text=True)
    if p.returncode != 0 or not os.path.exists(sx):
        return dict(window=w, error=(p.stderr or p.stdout)[-400:])
    sec = time.time() - t0
    s = json.load(open(sx))
    names = [Spef_Lite.norm(n["name"]) for n in s["nets"]]     # DEF bus names (a\[3\]) -> RWCap's (a3)
    pairs = {}
    for c in s["coupling"]:
        k = tuple(sorted((names[c["a"]], names[c["b"]])))
        side, ov = pairs.get(k, (0.0, 0.0))
        pairs[k] = (side + c["side_fF"], ov + c["overlap_fF"])
    rt, rc = Spef_Lite.read(os.path.join(d, "labels_rwcap", w + ".spef"))
    po = os.path.join(d, "labels_openrcx", w + ".spef")
    ot = Spef_Lite.read(po)[0] if os.path.exists(po) else {}
    pr = os.path.join(d, "labels_raphael", w + ".spef")
    pt = Spef_Lite.read(pr)[0] if os.path.exists(pr) else {}
    tot = {}
    for (x, y), (sd, ov) in pairs.items():
        tot[x] = tot.get(x, 0.0) + sd + ov
        tot[y] = tot.get(y, 0.0) + sd + ov
    gnd = {}
    for n, nm in zip(s["nets"], names):
        if "ground_fF" in n:
            gnd[nm] = gnd.get(nm, 0.0) + n["ground_fF"]
    rcsum = {}
    for (x, y), v in rc.items():
        if x != y:
            rcsum[x] = rcsum.get(x, 0.0) + v
            rcsum[y] = rcsum.get(y, 0.0) + v
    nets = []
    for n, T in rt.items():
        if T <= 0:
            continue
        nets.append(dict(window=w, net=n, kind="supply" if n in ("VDD", "VSS") else ("cell" if n.startswith("Net.") else "routed"),
                         true=T * 1e3, sampex=tot.get(n, 0.0) + gnd.get(n, 0.0), sampex_coupling=tot.get(n, 0.0),
                         sampex_ground=gnd[n] if n in gnd else None, true_ground=(T - rcsum.get(n, 0.0)) * 1e3,
                         openrcx=ot[n] * 1e3 if n in ot else None,
                         raphael=pt[n] * 1e3 if n in pt else None))
    prs = []
    for k in set(rc) | set(pairs):
        if k[0] == k[1]:
            continue
        sd, ov = pairs.get(k, (0.0, 0.0))
        prs.append(dict(window=w, a=k[0], b=k[1], true=rc.get(k, 0.0) * 1e3, sampex=sd + ov, side=sd, overlap=ov))
    r = dict(window=w, nets=nets, pairs=prs, sec=sec)
    os.makedirs(os.path.dirname(cache), exist_ok=True)
    json.dump(r, open(cache, "w"))
    if not a.keep:
        for f in (df, sx):
            if os.path.dirname(os.path.abspath(f)) == os.path.abspath(work):   # only our own temporary files
                os.remove(f)
        os.rmdir(work)
    return r


def stats(errs):
    """errs: relative errors (fractions). mean |e|, median |e|, p90 |e|, mean e, share within 5/10/20 %"""
    if not errs:
        return "n=0"
    ab = sorted(abs(e) for e in errs)
    p90 = ab[min(len(ab) - 1, int(0.9 * len(ab)))]
    w = lambda x: 100 * sum(1 for e in ab if e <= x) / len(ab)
    return (f"n={len(errs):6d}  mean|err| {100 * statistics.mean(ab):6.1f}%  median {100 * statistics.median(ab):6.1f}%  "
            f"p90 {100 * p90:6.1f}%  mean(signed) {100 * statistics.mean(errs):+6.1f}%  "
            f"within 5/10/20%: {w(.05):4.0f}/{w(.10):4.0f}/{w(.20):4.0f}%")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", required=True, help="a CapBench split folder, e.g. capbench/small")
    ap.add_argument("--pex", default=os.path.join(HERE, "..", "pex"))
    ap.add_argument("--tech", default=os.path.join(HERE, "..", "Tables", "Tech_Capbench.cfg"))
    ap.add_argument("--cap-env", default="off", choices=("on", "off"))
    ap.add_argument("--interlayer", default=None, choices=("on", "off"),
                    help="override INTERLAYER of the tech file (inter-layer table on / off)")
    ap.add_argument("--arm", default=None, choices=("on", "off"),
                    help="override INTERLAYER_ARM of the tech file (crossing arm factors on / off)")
    ap.add_argument("--window-def", action="store_true",
                    help="run pex on CapBench's window DEF (routing only, as OpenRCX sees it) instead of the CAP3D metal")
    ap.add_argument("--lef-mode", nargs=2, metavar=("TECH_LEF", "CELL_LEF"), default=None,
                    help="post-route mode: build pex's input from the CapBench window DEF + these LEFs (Lef_To_Def.py)")
    ap.add_argument("--gds-mode", nargs="+", metavar="FILE", default=None,
                    help="full geometry from the window DEF + cell GDS (Gds_To_Def.py): LAYER_MAP TECH_LEF CELL_GDS "
                         "[more cell GDS files or folders]")
    ap.add_argument("--end-env", default=None, choices=("on", "off"),
                    help="override SAMELAYER_END_ENV (v2: scale the stretch ends by their surroundings)")
    ap.add_argument("--ends", default=None, choices=("on", "off"),
                    help="override SAMELAYER_END of the tech file (extra coupling at the ends of same-layer facing stretches)")
    ap.add_argument("--halo", default=None,
                    help="override HALO of the tech file (um): how far sideways same-layer neighbours are looked for")
    ap.add_argument("--end-capenv", default=None, choices=("local", "none"),
                    help="with CAP_ENV on and ends on: per-um value at the ends (default: as in the tech file)")
    ap.add_argument("--ground", default=None, choices=("on", "off"),
                    help="ground (substrate) capacitance, added to SAMPEX's totals (default: as in the tech file)")
    ap.add_argument("--ground-mirror", default=None, choices=("on", "off"), help="default: as in the tech file")
    ap.add_argument("--ground-uncounted", default=None, choices=("on", "off"), help="GROUND_UNCOUNTED; default: as in the tech file")
    ap.add_argument("--ground-section", default=None, type=float, metavar="UM", help="GROUND_SECTION (um, 0 = off); default: as in the tech file")
    ap.add_argument("--parallel-width-at-edge", default=None, choices=("on", "off"), help="PARALLEL_WIDTH_AT_EDGE; default: as in the tech file")
    ap.add_argument("--end-facing", default=None, choices=("on", "off"), help="SAMELAYER_END_FACING; default: as in the tech file")
    ap.add_argument("--third-layer", default=None, choices=("on", "off"), help="INTERLAYER_THIRD (needs INTERLAYER_THIRD_FILE in the tech file); default: as in the tech file")
    ap.add_argument("--long-arm", default=None, choices=("on", "off"), help="INTERLAYER_LONGARM (needs INTERLAYER_LONGARM_FILE in the tech file); default: as in the tech file")
    ap.add_argument("--samelayer-outer", default=None, choices=("on", "off"), help="SAMELAYER_OUTER (needs SAMELAYER_OUTER_FILE in the tech file); default: as in the tech file")
    ap.add_argument("--dedup", default=None, choices=("on", "off"),
                    help="override INTERLAYER_DEDUP of the tech file (one crossing value per spot)")
    ap.add_argument("--jobs", type=int, default=os.cpu_count() or 1)
    ap.add_argument("--limit", type=int, default=0, help="only the first N windows (sorted by name)")
    ap.add_argument("--openrcx-only", action="store_true", help="only windows that have labels_openrcx")
    ap.add_argument("--out", default="capbench_run")
    ap.add_argument("--keep", action="store_true", help="keep the DEF and .sampex of every window in <out>/work")
    a = ap.parse_args()
    if a.gds_mode and len(a.gds_mode) < 3:
        ap.error("--gds-mode needs LAYER_MAP TECH_LEF CELL_GDS [...]")
    a.pex, a.tech = os.path.abspath(a.pex), os.path.abspath(a.tech)
    stem = lambda f: os.path.splitext(f)[0]
    ws = {stem(f) for f in os.listdir(os.path.join(a.dir, "labels_rwcap"))}
    ws &= {stem(f) for f in os.listdir(os.path.join(a.dir, "def" if (a.window_def or a.lef_mode or a.gds_mode) else "cap3d"))}
    if a.openrcx_only:
        ws &= {stem(f) for f in os.listdir(os.path.join(a.dir, "labels_openrcx"))}
    ws = sorted(ws, key=lambda x: (len(x), x))
    if a.limit:
        ws = ws[:a.limit]
    os.makedirs(a.out, exist_ok=True)
    print(f"{len(ws)} windows, {a.jobs} at a time, CAP_ENV {a.cap_env}, tech {a.tech}", flush=True)
    res, errs, t0 = [], [], time.time()
    with cf.ProcessPoolExecutor(a.jobs) as ex:
        for i, r in enumerate(ex.map(run_window, [(w, a) for w in ws], chunksize=4), 1):
            (errs if "error" in r else res).append(r)
            if i % 200 == 0 or i == len(ws):
                print(f"  {i}/{len(ws)} windows  ({time.time() - t0:.0f} s)", flush=True)
    for r in errs[:5]:
        print("  FAILED", r["window"], r["error"].strip().splitlines()[-1] if r["error"].strip() else "")
    if not res:
        raise SystemExit("every window failed (see above)")
    nets = [n for r in res for n in r["nets"]]
    prs = [p for r in res for p in r["pairs"]]
    with open(os.path.join(a.out, "nets.csv"), "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(nets[0])); wr.writeheader(); wr.writerows(nets)
    with open(os.path.join(a.out, "pairs.csv"), "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(prs[0])); wr.writeheader(); wr.writerows(prs)

    rel = lambda x, t: x / t - 1
    out = []
    P = out.append
    P(f"CapBench comparison: {len(res)} windows ({len(errs)} failed), CAP_ENV {a.cap_env}, "
      f"INTERLAYER {a.interlayer or 'as in the tech file'}, ARM {a.arm or 'as in the tech file'}, DEDUP {a.dedup or 'as in the tech file'}, HALO {a.halo or 'as in the tech file'}, ENDS {a.ends or 'as in the tech file'}, END_ENV {a.end_env or 'as in the tech file'}{', END_CAPENV ' + a.end_capenv if a.end_capenv else ''}, GROUND {a.ground or 'as in the tech file'}, GROUND_UNCOUNTED {a.ground_uncounted or 'as in the tech file'}, GROUND_SECTION {a.ground_section if a.ground_section is not None else 'as in the tech file'}, PARALLEL_WIDTH_AT_EDGE {a.parallel_width_at_edge or 'as in the tech file'}, SAMELAYER_OUTER {a.samelayer_outer or 'as in the tech file'}, tech {os.path.basename(a.tech)}")
    P(f"pex time per window: mean {statistics.mean(r['sec'] for r in res):.3f} s (incl. CAP3D->DEF)")
    P("\nB  TOTAL capacitance per net, SAMPEX vs RWCap (V1 = same-layer sidewall + adjacent-layer overlap only)")
    for kind in ("routed", "cell", "supply"):
        P(f"   {kind:<7} " + stats([rel(n['sampex'], n['true']) for n in nets if n['kind'] == kind]))
    if any(n.get("sampex_ground") is not None for n in nets):
        P("   coupling only (no ground):")
        for kind in ("routed", "cell", "supply"):
            P(f"   {kind:<7} " + stats([rel(n['sampex_coupling'], n['true']) for n in nets if n['kind'] == kind]))
        g = [n for n in nets if n.get("sampex_ground") is not None]
        sg, st, tt = sum(n["sampex_ground"] for n in g), sum(n["true_ground"] for n in g), sum(n["true"] for n in g)
        P(f"   ground: SAMPEX {sg:.3f} fF = {100 * sg / tt:.2f}% of RWCap's totals;  RWCap's 'ground' (total - couplings, "
          f"includes its box walls) {st:.3f} fF = {100 * st / tt:.2f}%")
    ro = [n for n in nets if n["openrcx"] is not None]
    if ro:
        P("\nC  same nets (routed nets with OpenRCX labels):")
        P("   SAMPEX  " + stats([rel(n['sampex'], n['true']) for n in ro]))
        P("   OpenRCX " + stats([rel(n['openrcx'], n['true']) for n in ro]))
    rp = [n for n in nets if n["raphael"] is not None]
    if rp:
        P("   (Raphael vs RWCap, all nets with both: " + stats([rel(n['raphael'], n['true']) for n in rp]) + ")")
    P("\nA  COUPLING per net pair, SAMPEX vs RWCap")
    both = [p for p in prs if p["true"] > 0 and p["sampex"] > 0]
    side_only = [p for p in both if p["overlap"] == 0]
    P(f"   pairs in RWCap: {sum(1 for p in prs if p['true'] > 0)},  found by SAMPEX too: {len(both)},  "
      f"SAMPEX only (not in RWCap): {sum(1 for p in prs if p['true'] == 0 and p['sampex'] > 0)}")
    P("   both, sidewall only " + stats([rel(p['sampex'], p['true']) for p in side_only]))
    P("   both, inter-layer   " + stats([rel(p['sampex'], p['true']) for p in both if p["overlap"] > 0]))
    P("   both, any           " + stats([rel(p['sampex'], p['true']) for p in both]))
    ts, to = sum(p["side"] for p in prs), sum(p["overlap"] for p in prs)
    P(f"   SAMPEX total coupling: sidewall {ts:.3f} fF, inter-layer {to:.3f} fF;  RWCap total {sum(p['true'] for p in prs):.3f} fF")
    tt = sum(p["true"] for p in prs)
    P(f"   share of RWCap's total coupling in pairs SAMPEX finds: {100 * sum(p['true'] for p in both) / tt:.1f}%")
    txt = "\n".join(out)
    print("\n" + txt)
    open(os.path.join(a.out, "summary.txt"), "w").write(txt + "\n")
    print(f"\nwrote {a.out}/nets.csv, pairs.csv, summary.txt")
