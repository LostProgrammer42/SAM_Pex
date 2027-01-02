# SAMPEX

![version](https://img.shields.io/badge/version-2.0-blue)
![status](https://img.shields.io/badge/status-V2-green)
![C++](https://img.shields.io/badge/C%2B%2B-17-00599C)
![Python](https://img.shields.io/badge/python-3.11-3776AB)
![CapBench routed nets](https://img.shields.io/badge/CapBench%20routed%20nets-7.8%25%20mean%20error-brightgreen)
![speed](https://img.shields.io/badge/speed-13%20ms%20per%20window-informational)

SAMPEX is a fast parasitic capacitance extractor. It reads a DEF layout and a tech file, and writes the
capacitance between every pair of nets and from every net to the substrate.

The models come from tables that are built with the free field solver FastCap2. No commercial tool is needed,
and no training data. Tables for another process are made with one command (see Calibration).

## Results

These are on CapBench (Sky130HD), compared against the RWCap field solver, with `Tables/Tech_Capbench.cfg` as in the
repository on Dec 31 (`SAMELAYER_OUTER ON` with `Outer_Capbench.cfg`, `GROUND_UNCOUNTED ON`, `CAP_ENV OFF`).

| Nets | Windows | Mean error | Median | Within 5% | Within 20% |
|---|---|---|---|---|---|
| Routed nets | all 17,668 | 7.8% | 5.8% | 45% | 93% |
| Cell nets | all 17,668 | 10.8% | 8.2% | 33% | 85% |
| Supply nets | all 17,668 | 7.3% | 4.8% | 51% | 94% |
| Routed nets, SAMPEX | 1,552 with OpenRCX labels (15,177 nets) | 9.4% | 7.5% | 36% | 90% |
| Routed nets, OpenRCX | same 1,552 | 38.5% | 32.3% | 11% | 34% |

`SAMELAYER_OUTER` (metal on the outer sides of a same-layer pair takes part of its field; Dec 31 on CapBench, its
table from `Same_Layer/Outer_Study.py` on the CapBench stack) took these from routed 9.1% / 7.6% / 34% / 92%, cell
11.8% / 9.8% / 27% / 83%, supply 7.6% / 5.3% / 48% / 94%, SAMPEX on the OpenRCX nets 10.7% / 9.1% / 29% / 87%.
Same-layer pairs alone: mean error 26.8% -> 23.5%, median 17.8% -> 14.3%, signed +2.6% -> -5.8%. SAMPEX's total
coupling went from 1.4% above RWCap's to 3.9% below, and its ground is 10.4% of RWCap's totals against RWCap's 6.7%
(which includes its box walls), so part of the gain in totals is the two offsetting each other.
`GROUND_SECTION` (Dec 31) changes nothing on CapBench: its windows are at most 5.4 µm and no piece is long enough.

Before `SAMELAYER_OUTER`, with `--ground-uncounted=off` (the default before Dec 29), they were routed 9.9% / 7.4% / 90%, cell 12.5%,
supply 11.5%, SAMPEX on the OpenRCX nets 11.2%. The new setting adds about 6% to routed totals on average
(signed error −2.1% → +4.4%): part of what it keeps as ground is, in RWCap, coupling to a neighbouring signal net
that SAMPEX has no term for.

Since Dec 27 (v1.1) same-layer neighbours are looked for as far as each layer sits above the substrate (met1 3 µm ..
met4 / met5 8 µm), with table rows out to that distance; before, everything stopped at 2 µm. V1 (all 2 µm) was
routed 10.8%, cell 12.9%, supply 13.7% (`Tables/Capbench_V1/`, or `--halo=2.0`). On windows cut out of a sparse
whole chip (caravel `user_proj_example`, checked against FastCap2) long wires went from 13.5% to 12.4% mean error.

- **Speed:** about 13 ms per window, including the CAP3D-to-DEF conversion.
- **Pair coverage:** the net pairs SAMPEX reports hold 96.5% of RWCap's total coupling (all windows, Dec 31; V1 tables
  95.9%).

## Build

pex is a unity build: compile only `Pex_Test.cpp`, which includes the other sources.

```
g++ -O2 -std=c++17 -o pex Pex_Test.cpp
```

### Dependencies

| What | Needed for | Install |
|---|---|---|
| g++ with C++17 | pex itself (nothing else: no libraries) | `sudo apt install build-essential` |
| Python 3.9 or newer | The tools in `Tools/` | usually already there |
| gdstk | Reading GDS (`Tools/Gds_To_Def.py`, `Run_Capbench.py --gds-mode`) | `pip install gdstk` |
| git | Downloading the SKY130 cells (`Tools/Get_Sky130_Hd.sh`) | `sudo apt install git` |

The other tools use only Python's standard library. The calibration (Cap_Table_Generator) has its own install
script for FastCap2, numpy and scipy; see Calibration.

## Run

```
./pex design.def Tables/Tech_Capbench.cfg out.sampex [options]
```

The three positional arguments default to `test.def`, `tech.cfg` and `out.sampex`.

## Options

Every option overrides the matching line in the tech file for this run only.

| Option | Tech file line | What it does |
|---|---|---|
| `--model=table\|analytic` | `COUPLING_MODEL` | Where same-layer coupling comes from. `table` uses the captable (`CAPTABLE_FILE`); `analytic` uses a simple parallel-plate formula with a fringe factor. |
| `--halo=<um>` | `HALO` | How far sideways pex looks for same-layer neighbours. Default 2.0 µm. Pairs farther apart get no coupling. |
| `--interlayer=on\|off` | `INTERLAYER` | Coupling between adjacent layers from the FastCap2 table (`INTERLAYER_FILE`): wires that cross and wires that run on top of each other. `off` uses a plain ε·area/gap formula. |
| `--arm=on\|off` | `INTERLAYER_ARM` | Scales each crossing by how far the wires continue on each side of it ("arm length"). A short stub crossing a wire couples less than two long wires. Needs `INTERLAYER ON`. |
| `--parallel-width-at-edge=on\|off` | `PARALLEL_WIDTH_AT_EDGE` | On by default (since Dec 29). Wires on adjacent layers that run side by side without overlapping: the table's correction for wider wires is taken at zero edge gap. Off: it is taken at the run's own gap, where the table's values are close to zero, so a wide wire 0.5 µm away (e.g. li1 power plates of decap cells beside a met1 wire) could get several times too much coupling. Needs `INTERLAYER ON`. |
| `--samelayer-outer=on\|off` | `SAMELAYER_OUTER` | Off unless the tech file turns it on (tech files made by Cap_Table_Generator's Calibrate.py from Dec 30 do). Same-layer pairs scaled down for metal on the wires' outer sides; see *Same-layer outer sides* below. Needs `SAMELAYER_OUTER_FILE` (from `Same_Layer/Outer_Study.py`). |
| `--dedup=on\|off` | `INTERLAYER_DEDUP` | Counts each crossing spot once. Without it, a via pad on a wire end or a sliver of overlapping shapes can be counted several times. Needs `INTERLAYER ON`. |
| `--ends=on\|off` | `SAMELAYER_END` | Adds the extra coupling at the two ends of a same-layer facing stretch. The field wraps around the end of the shorter wire, so the coupling there is more than the per-µm value. |
| `--end-env=on\|off` | `SAMELAYER_END_ENV` | Scales each end by its surroundings: metal continuing past the end, and a neighbour on the far side. Only matters with `SAMELAYER_END ON`. |
| `--end-facing=on\|off` | `SAMELAYER_END_FACING` | V2. The end term also shrinks for metal of the longer wire's own net in front of the shorter wire's tip, as in comb-shaped cells. Needs `SAMELAYER_END_ENV ON`. Off when the line is missing. |
| `--third-layer=on\|off` | `INTERLAYER_THIRD` | V2. Crossings reduced for metal on the layer below the lower wire or above the upper wire; see *Metal below and above a crossing*. Needs `INTERLAYER_THIRD_FILE`. Off when the line is missing. |
| `--long-arm=on\|off` | `INTERLAYER_LONGARM` | V2. Crossings of wires longer than the crossing table's 8 µm couple more. Needs `INTERLAYER_LONGARM_FILE`. Past the table's longest wire (32 µm) the last row is kept; `--long-arm-extend=on` (`INTERLAYER_LONGARM_EXTEND`) continues it in log(length). Off when the line is missing. |
| `--ground-lone=on\|off` | `GROUND_LONE` | After V2, fix 1. Ground of a lone wire corrected for its width and length from the `LONE` rows of the ground file (`Ground_Lone_Study.py`). Off when missing. |
| `--tip=on\|off` | `INTERLAYER_TIP` | After V2, fix 2. A wire whose tip points at a wire on the next layer, without crossing it, couples to it. Needs `INTERLAYER_NEAR_FILE`. Off when missing. |
| `--ground-near=on\|off` | `GROUND_NEAR` | After V2, fix 3. The share of a near wire's coupling (next layer, not overlapping) that came out of the ground is taken out of it. Needs `INTERLAYER_NEAR_FILE`. Off when missing. |
| `--end-planes=on\|off` | `SAMELAYER_END_PLANES` | After V2, fix 4. The end term also shrinks for metal below or above the shorter wire's tip. Needs `--cap-env=on`. Off when missing. |
| `--far=on\|off` | `SAMELAYER_FAR` | After V2, fix 5. Same-layer wires seen through an opening between other wires, or hidden behind one, couple less. Needs `--cap-env=on`. Off when missing. |
| `--cap-env=on\|off` | `CAP_ENV` | Older same-layer model that also looks at metal above and below and at metal in the gap. Off by default: on CapBench it is less accurate than the default. |
| `--end-capenv=local\|none` | `SAMELAYER_END_CAPENV` | Only with `CAP_ENV ON`: the end term uses CAP_ENV's per-µm value at each end (`local`) or the unshielded value (`none`). |
| `--ground=on\|off` | `GROUND` | Capacitance from each net to the substrate (`GROUND_V3_FILE`). It is worked out per connected piece of metal from its area, outline and corners, then reduced by the other metal around and below it. |
| `--ground-uncounted=on\|off` | `GROUND_UNCOUNTED` | On by default (since Dec 29; a tech file without the line gets ON). On: the ground model only lets metal that SAMPEX counts coupling to (the layer just below or above, near the wire, and same-layer metal) reduce a wire's capacitance to the substrate. Metal it has no coupling term for (two or more layers away, or on the next layer but beside the wire) then no longer makes that capacitance disappear; it is kept as ground. Helps short wires near power rails, e.g. I/O stubs at the chip edge, on stacks with closely spaced layers (see "Sky130 stack" below). |
| `--ground-section=<um>` | `GROUND_SECTION` | Off by default (0). A connected piece longer than 1.5 × this gets its shielding (how much of its substrate capacitance the metal around it removes) from sections of itself this long, instead of from its surroundings averaged over the whole piece. The ground model is fitted on 1-3 µm wires; on a long wire, a little metal at one place would otherwise reduce the ground of the whole wire. On the Sky130 tables, 3 (see "Sky130 stack"). CapBench windows are at most 5.4 µm, so it changes little there. |
| `--ground-mirror=on\|off` | `GROUND_MIRROR` | What the ground model assumes lies past the edge of the layout. `on` treats it as mirror images of the layout, which suits a small window cut out of a bigger chip (like CapBench). `off` treats it as empty, which suits a whole chip. |
| `--merge=on\|off` | `MERGE_FRAGMENTS` | Merges touching fragments of the same net's wire into one shape before extraction, so a wire split into pieces is treated as one. |
| `--min-run=<um>` | `MIN_RUN` | Facing stretches shorter than this get no resistor cuts of their own (RC network only). 0 = off. |
| `--spef=<file>` | — | Also write the RC network as a SPEF file for timing tools (see SPEF output). Without it nothing changes. |
| `--pins=<file>` | — | Pins file from the converters (`<out>.def.pins`): where each cell pin and port is, and which nets are not in the netlist. Only used with `--spef`. |
| `--check=on\|off` | — | `off` skips the brute-force double checks (every shape against every other). Needed for a whole chip; the results are the same. |

## Tech file (`.cfg`)

A plain text file, one setting per line. `#` starts a comment. All lengths are in µm. Table files are found
relative to the tech file's own folder, so the tables can sit next to it.

**Metal stack**

```
# LAYER  name   z_bottom  thickness  min_spacing  default_width
LAYER li1     2.2261    0.17       0.17         0.17
LAYER met1    3.0261    0.36       0.14         0.14
...
EPS_R 3.9            # one dielectric constant, only for the analytic formulas (the tables carry the real stack)
FRINGE_FACTOR 1.0    # fringe multiplier for the analytic model
```

**Same-layer coupling**

```
COUPLING_MODEL TABLE                  # TABLE or ANALYTIC
CAPTABLE_FILE Captable_Capbench.cfg   # per-um coupling by layer, width and spacing
HALO 2.0                              # neighbour search distance
HALO met3 6                           # optional: one layer's own reach (its captable rows must reach it)
CAP_ENV OFF                           # older model with metal above/below and blockers
DENSITY_WINDOW 1.0                    # CAP_ENV only: length over which metal density is measured
SAMELAYER_END_FILE Endtable_Capbench.cfg
SAMELAYER_END ON                      # extra coupling at stretch ends
SAMELAYER_END_ENV ON                  # ends scaled by their surroundings
SAMELAYER_END_FACING ON               # V2: also by the longer wire's own net in front of the tip; off when missing
SAMELAYER_OUTER_FILE Outer_Sky130.cfg # factors for metal on the wires' outer sides (Outer_Study.py)
SAMELAYER_OUTER ON                    # off when the line is missing
```

**Same-layer outer sides (`SAMELAYER_OUTER`, Dec 30)**

The captable is solved on two wires with nothing else on their layer. In a bus, a wire on A's far side (away from B)
takes part of A's field, so less of it reaches B. FastCap2-style solvers (fsv, Sky130 ITF stack, minimum met1 wires)
show C_AB down 7% with one wire at minimum gap beside A when A and B are at minimum spacing, and down 13–15% when A
and B are 4× apart. Without this, a clean 5-wire met1 bus came out 12.5% high per adjacent pair. Metal on the layer
just below or above takes most of the effect away (met1: 0.929 alone, 0.960 over a plane, 0.971 under one, 0.996
between two).

With `SAMELAYER_OUTER ON`, for every same-layer pair A–B:

1. For each wire, the run facing the other wire is split by the nearest same-layer shape of another net on the
   wire's far side, within 2× the table's largest gap. Each piece takes the factor f(s / min spacing, g / min spacing)
   from the table (interpolated in log s and log g; past the largest gap the factor goes back to 1, reaching it at 2×
   that gap); the wire's factor is the length-weighted mean, so a run with nothing beside it keeps 1.
2. The reduction (1 − f) is scaled by (1 − KBELOW · e_below)(1 − KABOVE · e_above), where e = 1 − exp(−6.6 d) and d
   is the metal density on the layer below / above over the strip from A's far edge to B's far edge along the run.
3. C_AB (sidewall and its pieces) is multiplied by f_A · f_B.

The table (`OUTER <layer>`, `KBELOW`, `KABOVE`, rows `<s/smin> <g/smin> <factor>`, `END`) comes from
`Cap_Table_Generator/Same_Layer/Outer_Study.py`, which `Calibrate.py` runs. Layers without an `OUTER` block keep
factor 1. Off: output identical to before.

**Adjacent-layer coupling**

```
INTERLAYER_FILE Interlayer_Capbench.cfg          # crossing and parallel-overlap tables
INTERLAYER ON
INTERLAYER_ARM_FILE Interlayer_Arm_Capbench.cfg  # arm-length factors
INTERLAYER_ARM ON
INTERLAYER_DEDUP ON
PARALLEL_WIDTH_AT_EDGE ON  # default; side-by-side runs: width correction at zero gap
INTERLAYER_THIRD_FILE Third_Layer_Sky130.cfg     # V2: metal below / above a crossing; off when missing
INTERLAYER_THIRD ON
INTERLAYER_LONGARM_FILE Long_Arm_Sky130.cfg      # V2: crossings of wires longer than 8 um; off when missing
INTERLAYER_LONGARM ON
```

**Metal below and above a crossing (`INTERLAYER_THIRD`, V2)**

The crossing table is solved with nothing below the lower wire (A) or above the upper wire (B). Metal there takes part
of the crossing's field. How much depends mostly on whether the wires already have same-layer neighbours: for met1-met2
over a li1 plane, a lone crossing loses 37%, one with neighbours 4 spacings away beside met2 only 26%, beside met1 only
8%, and on all sides 5%. Short wires lose less too. For each of the two sides pex takes off

`KX × (C_open − C0) × a(A's neighbours) × b(B's neighbours) × r(A's arms) × r(B's arms) × E(metal density within 2 µm)`

after the crossing's arm factor. Every factor comes from the table: `SIDEA` / `SIDEB` rows (gap in minimum spacings),
`ARMA` / `ARMB` rows (arm length in µm) and `E` rows (density). The table comes from `Crossings/Third_Layer_Env_Study.py`
(264 FastCap2 solves) and `Third_Layer_Study.py`. On the 84 solved settings it does not use, it is 2.5% off on average (worst 7%).

**Ground (substrate)**

```
GROUND_V3_FILE Ground_V3_Capbench.cfg
GROUND ON
GROUND_MIRROR ON     # ON for windows cut from a chip, OFF for a whole chip
GROUND_UNCOUNTED ON  # default; only metal SAMPEX counts coupling to reduces the substrate capacitance
GROUND_SECTION 0     # default (off); um: long pieces get their shielding per section (Sky130 tables: 3)
```

**Resistance and wire handling**

```
RSHEET met1 0.125    # sheet resistance per layer, ohm/square
CUT_R mcon 9.3       # resistance per via cut, ohm (a cut layer without a CUT_R line joins its layers with 0 ohm)
MAX_SEG_LEN 0        # if > 0, wires are cut so no resistor is longer than this
MERGE_FRAGMENTS ON
MIN_RUN 0.0
```

**Per-layer reach and far rows**

```
HALO 2.0                              # the reach of a layer without its own line
HALO met3 6                           # one layer's own reach; its captable rows must reach that far
```

Captable rows past `HALO` (the far rows) come with a `RUNFACTOR` block: a facing run of length L at spacing s couples
per-µm(s) × L × f(L/s), because a far row's per-µm value comes from long lines (two short lines are 23% low at 4 µm).
The line-end term stops at the end table's last spacing. `Calibrate.py` makes all of this from a stack file with
`FAR_SPACINGS <layer> ...`, `FAR_LENGTHS`, `FAR_RUNS` and per-layer `HALO` lines (see `Stacks/Stack_Capbench.cfg`).
Without per-layer `HALO` lines and far rows pex works exactly as V1.

`Tables/Tech_Capbench.cfg` is the complete file used for the CapBench results.

## Input: what goes into the DEF

pex always reads DEF. Results depend on how much of the layout's metal is in it.

| Mode | What is in the DEF | How to make it | Accuracy on CapBench (routed nets) |
|---|---|---|---|
| **Full geometry, complete GDS** | Every piece of metal of a finished layout; nets found from the metal and named from its labels | `Tools/Gds_To_Def.py --gds chip.gds` | — |
| **Full geometry, routed DEF + cell GDS** | The router's wires and vias, and inside every cell its real metal: pins, internal wiring, rails | `Tools/Gds_To_Def.py --def routed.def --cells ...` | see below |
| **Full geometry, CAP3D** | Every piece of metal of a 3-D layout (CapBench's windows) | `Tools/Cap3d_To_Def.py` | 9.1% |
| **Post-route** | Routed DEF plus each cell's LEF view (pins and obstructions): the same input OpenRCX gets | `Tools/Lef_To_Def.py window.def tech.lef cells.lef out.def` | about 22% |
| **Routing only** | The routed DEF as it comes from the router | No conversion | about 36% |

The CAP3D figure is the current default on all windows. The post-route and routing-only figures were measured on
the 15,177 routed nets that have OpenRCX labels, before the ground model was added.

Full geometry is the most accurate, because cell interiors couple strongly to the routing above them.

### From GDS

```
pip install gdstk                    # reads GDS (once; see Dependencies)
bash Tools/Get_Sky130_Hd.sh          # SKY130 HD cells (GDS, LEF, tech LEF) into Libraries/ -- about 8 MB
L=Libraries/Sky130_Fd_Sc_Hd

# routed DEF + cell GDS
python3 Tools/Gds_To_Def.py --layers Tools/Layer_Maps/Gds_Sky130.cfg --def routed.def \
    --tech-lef $L/tech/sky130_fd_sc_hd.tlef --cells $L/cells --cell-lef $L/Cells.lef --out full.def
# complete GDS
python3 Tools/Gds_To_Def.py --layers Tools/Layer_Maps/Gds_Sky130.cfg --gds chip.gds --out full.def

./pex full.def Tables/Tech_Capbench.cfg out.sampex
```

How a cell's metal gets its net: touching metal on one layer is one piece; a contact or via that overlaps metal on
its two layers joins them. A piece with a pin label (A, Y, ...) gets the DEF net connected to that pin; a power
label (VPWR, VGND) gets the supply net; a piece without a label is a cell-internal net, `<instance>/n1`, `n2`, ...
That is what LEF cannot give (`Lef_To_Def.py` lumps a cell's inside into one `<instance>/OBS` net).

`--tech-lef` gives the default wire widths and the via definitions (their pads are added). `--cells` takes one
merged library GDS, several files or a folder. `--cell-lef` (optional) gives the pin directions for the pins file.

Every contact and via (the cells' contacts, the layout's vias, the DEF's route vias) is also written as a DEF via
whose pads are the cut itself, so that pex joins the two layers through the cut's resistance. Such a pad lies inside
metal that is already there, so pex gives it no capacitance of its own: the capacitance is exactly the same as
without vias (checked on 13 CapBench windows and the test layouts). `--no-vias` writes the old metal-only DEF. Supply nets' cuts are left out by default (they add no
capacitance, the SPEF has no supply nets, and on a whole chip they are millions of filler-cell contacts);
`--supply-vias` writes them too. In complete-GDS mode, a top-level label names its net; a net with
only cell-pin labels is named `X<k>_<cell>/<pin>`, one with none `n<k>`. Another PDK needs its own layer map
(`Tools/Layer_Maps/Gds_<PDK>.cfg`: metal, label and contact layer numbers, cell outline, power labels).

**On CapBench (50 windows, routed nets):** CAP3D geometry 10.1%, routed DEF + cell GDS 13.8%, routed DEF + cell
LEF 13.9%. The cell metal from GDS matches CapBench's CAP3D almost exactly (routed nets and pins 99–100% of the
area, power 99–100%), but CapBench's window DEFs leave out the vias and some pin connections, and CapBench names
nets by what is connected inside each window. Adding back only the metal the window DEFs cannot provide gives
11.2%. A design's own routed DEF has all of its vias and connections.

## CapBench comparison

```
python3 Tools/Run_Capbench.py --dir <capbench>/small --jobs 4 --out Runs/My_Run
```

| Option | What it does |
|---|---|
| `--dir` | CapBench folder (with the CAP3D windows and labels) |
| `--jobs N` | Windows run in parallel |
| `--limit N` | Only the first N windows |
| `--openrcx-only` | Only windows that also have OpenRCX labels |
| `--pex`, `--tech` | pex binary and tech file (default: `../pex`, `../Tables/Tech_Capbench.cfg`) |
| `--window-def` | Routing-only mode: run on the window's routed DEF |
| `--lef-mode TECH_LEF CELL_LEF` | Post-route mode: routed DEF plus cell LEFs |
| `--gds-mode LAYER_MAP TECH_LEF CELL_GDS ...` | Full geometry from the routed DEF plus cell GDS (`Gds_To_Def.py`), e.g. `--gds-mode Tools/Layer_Maps/Gds_Sky130.cfg Libraries/Sky130_Fd_Sc_Hd/tech/sky130_fd_sc_hd.tlef Libraries/Sky130_Fd_Sc_Hd/cells` |
| `--keep` | Keep each window's DEF and `.sampex` |
| `--interlayer`, `--arm`, `--dedup`, `--halo`, `--ends`, `--end-env`, `--cap-env`, `--end-capenv`, `--ground`, `--ground-mirror`, `--ground-uncounted`, `--ground-section`, `--parallel-width-at-edge`, `--samelayer-outer`, `--end-facing`, `--third-layer`, `--long-arm` | Passed on to pex, as in Options |
| `--out` | Output folder |

- **Output:** `<out>/summary.txt`, `nets.csv` (one row per net) and `pairs.csv` (one row per net pair).
- **Reruns:** finished windows are skipped, so delete `<out>` after changing the tech file or a table.

## Sky130 stack (work in progress)

Tables for the real SkyWater 130 stack (`Tables/Sky130`, made from OpenROAD's `sky130.itf` with
`Cap_Table_Generator/Solver_Setup/Itf_To_Stack.py`, conformal dielectrics included) are checked net by net against
OpenROAD's field solver (fsv) on the caravel `user_proj_example` chip (`Cap_Table_Generator/Validation/Window_Vs_Fsv.py`).
Every number below gives its settings; the work and the reasons are in the project notes.

On this stack the metal layers sit 2-3x closer together than in CapBench's windows, which changes what matters:
- metal above and below takes a much larger share of a wire's field, so `CAP_ENV ON` (side coupling that sees it)
  helps here while it does not on CapBench;
- metal on other layers next to a wire takes field that SAMPEX has no coupling term for (near misses, two layers
  apart); `GROUND_UNCOUNTED ON` keeps that share as ground instead of losing it.
`GROUND_UNCOUNTED` is on by default (it is better on CapBench too, see Results). `CAP_ENV` is off by default, as on
CapBench it is not better; it is given on the command line for Sky130 runs until a per-stack default is decided.

Caravel `user_proj_example`, 200 nets against fsv (fsv tolerance 1%, halo 10 µm, pins in the net, no vias), Dec 29
tables (anchored ground fit with square-root features, crossing corner terms):

| Settings | Within 5% or 0.1 fF | Within 5% | Median | 90th pct | Mean error | Couplings within 20% |
|---|---|---|---|---|---|---|
| `CAP_ENV OFF`, `GROUND_UNCOUNTED OFF` | 26.0% | 13.5% | +3.3% | 33.7% | 18.9% | 46.5% |
| `CAP_ENV ON`, `GROUND_UNCOUNTED OFF` | 38.0% | 23.5% | −2.4% | 40.8% | 14.5% | 64.0% |
| `CAP_ENV ON`, `GROUND_UNCOUNTED ON`, `PARALLEL_WIDTH_AT_EDGE OFF` | 45.0% | 19.0% | +0.7% | 22.0% | 11.2% | 64.0% |
| `CAP_ENV ON`, `GROUND_UNCOUNTED ON`, `PARALLEL_WIDTH_AT_EDGE ON` | 51.5% | 26.0% | −0.4% | 22.0% | 10.1% | 64.2% |
| + `SAMELAYER_OUTER ON` (Dec 30), scorer fix below | 69.5% | 43.0% | −3.8% | 22.0% | 8.8% | 80.7% |
| + ground table from a big substrate plate (Dec 31, `Ground_V3_Fit.py --big-box`) | 70.0% | 43.5% | −3.5% | 20.9% | 7.5% | 80.7% |
| + `GROUND_SECTION 3` (Dec 31) | 75.0% | 48.0% | −0.4% | 11.7% | 5.9% | 80.7% |
| + `INTERLAYER_THIRD ON` (V2) | 77.5% | 50.5% | −3.1% | 11.5% | 5.5% | 82.1% |
| + `SAMELAYER_END_FACING ON` (V2) | 82.5% | 54.0% | −3.5% | 11.5% | 5.4% | 82.1% |
| + `INTERLAYER_LONGARM ON` (V2: current Sky130 tables + `--cap-env=on`) | 83.0% | 55.0% | −2.1% | 8.4% | 4.9% | 82.1% |

Couplings: signal couplings above 5% of the net's total (n = 609). The tables made before the Dec 29 recalibration
gave 15.0% / 15.0% / +1.6% / 51.6% / 25.6% / 36.9%.
The rows from `SAMELAYER_OUTER` on are scored after the Dec 30 scorer fix (`Window_Vs_Fsv.py` now maps pin and port nodes of the SPEF
to their nets); the rows above it were scored before. Dec 31: the ground model's isolated wire (the part of the
substrate capacitance before any shielding) came from FastCap2 runs whose substrate plate was too small, so field past
its edge was lost and isolated wires were 3-8% low against fsv; the Sky130 ground table now takes it from runs with a
48 µm plate (`Ground/Ground_Iso_Big.py`). `GROUND_SECTION 3` mostly helps long wires and small nets (nets under 2 fF
within 5%: 14.6% -> 32.3%; over 50 fF: 76.5% -> 88.2%); nets of 2-10 fF go from 64.2% to 49.3% within 5%: many are
cell nets whose crossings are counted too high (+8-13%), which the missing ground hid (V2 brings them to 76.1%).

These 200 nets are also the ones the problems were found on, so V2 was scored on fresh ones too (Jan 1: seed 2, the 164 of
200 sampled nets that are not in the table above, same settings): within 5% or 0.1 fF 70.7% -> 79.9%, within 5% 42.1% -> 50.0%,
90th percentile 11.8% -> 8.4%, mean error 6.2% -> 5.0% (before V2 -> V2).
After V2, five more fixes (all ON in `Tables/Sky130/Tech_Sky130.cfg`; Jan 1). On all 364 different nets of both samples, port
stubs included: within 5% or 0.1 fF 81.6% -> 83.2%, within 5% 52.7% -> 76.6%, mean error 5.0% -> 3.7%. 16 of the 364 nets were
also used to find the errors. The constants of fixes 3, 4 and 5 are fsv values from test cases and still have to be replaced by
FastCap2 ones.

Still open in V2: nets under 2 fF are mostly 5-13% low (27% within 5%; 32% before V2), and nets of comb-shaped output cells 5-9%
high (wires seen through the narrow slots between fingers are counted too strongly).

## SPEF output (for timing)

```
python3 Tools/Gds_To_Def.py ... --cell-lef $L/Cells.lef --out full.def     # also writes full.def.pins
./pex full.def Tables/Tech_Capbench.cfg out.sampex --pins=full.def.pins --spef=out.spef
python3 Tools/Check_Spef.py out.spef out.sampex --pins full.def.pins      # optional self-check
```

`Lef_To_Def.py routed.def tech.lef cells.lef out.def --vias` writes a pins file too (`--vias` adds the DEF's
route vias; without it the layers are not joined and every net is split at its vias).

The file follows IEEE 1481 as OpenROAD writes it, so OpenSTA (`read_spef`), PrimeTime and Tempus read it:
`*DESIGN_FLOW "NAME_SCOPE LOCAL" "PIN_CAP NONE"`, `*DIVIDER /`, `*DELIMITER :`, units 1 PF, 1 OHM, 1 NS; a
`*NAME_MAP` of the nets; `*PORTS`; one `*D_NET` per net with `*CONN` (`*I inst:pin dir *C x y *D cell`,
`*P port dir`, `*N` internal nodes), `*CAP` and `*RES`. Checked by reading a small sky130 design into OpenSTA
(the SPEF annotates every net, and the driver sees the RC network as a pi model).

What goes in:
- **Nets:** one `*D_NET` per netlist signal net. Supply nets (VDD/VSS and the DEF's power nets) and cell-local nets
  (cell-internal `<inst>/n<k>`, unconnected `<inst>/<pin>`, LEF `<inst>/OBS`) are not written, because they are not
  nets of the Verilog netlist. A signal net's coupling to them becomes capacitance to ground at that node.
- **Resistors:** pex's RC network: wire stretches (`RSHEET` × length / width) and via cuts (`CUT_R` / number of cuts).
- **Coupling capacitors:** pex's coupling between two written nets, spread over the nodes of the facing stretch;
  each is listed in both nets, as SPEF requires.
- **Ground:** each net's substrate capacitance, spread over its nodes by wire length.
- **Pins:** each cell pin is the node of its net that lies on the pin's metal, nearest its middle. Two pins on one
  node are joined by 0.001 ohm. Net and instance names come from the DEF, so they match the Verilog netlist of the
  same design. In complete-GDS mode the instance names are the converter's tags `X<k>_<cell>`.

pex warns about nets whose pieces are not joined (a missing via or contact: CapBench's window DEFs have no vias, so
most of their nets are split). A cut layer without a `CUT_R` line joins its two layers with no resistor, as if
shorted. For SKY130, add the other via layers to the tech file, with the values OpenROAD uses
(`flow/platforms/sky130hd/setRC.tcl` in OpenROAD-flow-scripts): `CUT_R via 4.5`, `CUT_R via2 3.368786`,
`CUT_R via3 0.376635`, `CUT_R via4 0.0058` (mcon 9.3 is already there).

Whole chip: `./pex full.def tech.cfg out.sampex --ground-mirror=off --check=off --pins=full.def.pins --spef=out.spef`.
The SUPPLY nets of the pins file get no ground value of their own (their metal still shields the others).
`Tools/Compare_Spef.py ours.spef other.spef` compares two SPEFs of a design net by net (totals, ground, coupling,
driver-to-load resistance).

## Folders

| Folder | What is in it |
|---|---|
| (root) | C++ sources |
| `Tables/` | The tech file `Tech_Capbench.cfg` and the tables it lists |
| `Tools/` | `Run_Capbench.py`, `Cap3d_To_Def.py`, `Lef_To_Def.py`, `Gds_To_Def.py`, `Get_Sky130_Hd.sh`, `Check_Spef.py` (SPEF self-check), `Spef_Lite.py` (net name helpers); `Layer_Maps/` (GDS layer numbers per PDK) |
| `Visualizers/` | 2-D and 3-D viewers for `.sampex` results |
| `Runs/` | Run results (not in git) |
| `Libraries/` | Downloaded cell libraries (`Tools/Get_Sky130_Hd.sh`; not in git) |

The table generator and calibration is a separate repository, [Cap_Table_Generator](https://github.com/LostProgrammer42/Cap_Table_Generator), that sits next to
this folder; see Calibration.

## Sources

| File | Role |
|---|---|
| `Pex_Test.cpp` | Main program: command line, the extraction steps, the brute-force check, the report and the `.sampex` file |
| `Helpers.cpp` | DEF and tech file readers, shared helpers |
| `Pair_Types.cpp` | Types shared by the extractor, line ends, inter-layer table and RC network: a pair's coupling and geometry |
| `Quad_Trees.cpp` | Spatial index for finding neighbours |
| `Connectivity.cpp` | Which shapes belong to which net |
| `Merge.cpp` | Merges touching fragments of a wire |
| `Interlayer.cpp` | Coupling between adjacent layers: crossings, parallel overlap, arm factor |
| `Ends.cpp` | Extra coupling at the ends of same-layer facing stretches |
| `GroundV3.cpp` | Capacitance to the substrate |
| `RCNet.cpp` | RC network per net |

## Tables

The tables in `Tables/` are for the CapBench Sky130HD metal stack; those in `Tables/Sky130/` are for the real SkyWater 130
stack (see *Sky130 stack*). For another process, make your own with the
calibration below.

## Calibration: tables for your own process

[Cap_Table_Generator](https://github.com/LostProgrammer42/Cap_Table_Generator), a separate repository, turns a description of the process stack into every
table pex needs and a tech file, by solving small test layouts with FastCap2. This is the same job as OpenRCX's
rules generation. No commercial solver is needed.

Clone both repositories into the same folder; the generator finds `SAM_PEX` next to it:

```
mkdir -p PEX_Tool && cd PEX_Tool
git clone https://github.com/LostProgrammer42/SAM_PEX.git
git clone https://github.com/LostProgrammer42/Cap_Table_Generator.git
```

```
PEX_Tool/
  SAM_PEX/
  Cap_Table_Generator/
```

### 1. Install

```
bash Cap_Table_Generator/Solver_Setup/Install_Fastcap2.sh
source ~/sampex_env/bin/activate
```

The script installs a C++ compiler and Python headers (with `sudo apt-get`), makes a Python environment in
`~/sampex_env`, installs numpy, scipy and FastCap2 2.1, runs a small test solve and builds `SAM_PEX/pex`.

| Option | What it does |
|---|---|
| `--venv DIR` | Put the Python environment somewhere else |
| `--no-venv` | Install into the Python that is active now (conda, an existing venv) |
| `--no-apt` | Skip the system packages (no sudo, or already installed) |
| `--patched` | FastCap2 with a small patch that can write the panel charges to a file. The tables do not need it; only some research scripts do. |

### 2. Describe the stack

Copy `Stacks/Stack_Capbench.cfg` to `Stacks/Stack_<Name>.cfg` and edit it. All lengths are in µm; z is measured
from the same origin for every line.

```
NAME My Process
DIELECTRIC FOX   3.9  0.4462        # name  eps_r  z_top; bottom to top, each starts where the one below ends
DIELECTRIC NILD3 4.5  3.0261
...
SUBSTRATE -0.01 0.09                # the grounded substrate plate: z_bottom  z_top
LAYER met1  3.0261  0.36  0.14  0.14    # name  z_bottom  thickness  min_spacing  min_width (as in the tech file)
...
HALO 2.0                            # how far pex looks sideways; the tables reach this far
RSHEET met1 0.125                   # optional, copied into the tech file
```

Everything else is optional. Leave it out and it is worked out from each layer's minimum width and spacing:

| Line | Default |
|---|---|
| `CAPTABLE_LAYERS` | Every layer whose minimum spacing leaves room for a grid within `HALO` |
| `SPACINGS <layer> ...` | 1, 1.25, 1.5, 2, 3, 4, 5 × minimum spacing, up to `HALO`/2 |
| `WIDTHS <layer> ...` | 1, 2, 4, 8 × minimum width |
| `FAR_SPACINGS ...` | 0.75 × `HALO` and `HALO` |
| `FAR_ONLY <layer> ...` | Wide-rule top layers: only their minimum spacing and `HALO` |
| `HALO <layer> <um>` | None: every layer uses `HALO`. CapBench: met1 3, met2 4, met3 6, met4 / met5 8 µm |
| `FAR_SPACINGS <layer> ...` | None. More far rows for one layer, out to its own `HALO` |
| `FAR_LENGTHS <a> <b>`, `FAR_RUNS ...` | None. Rows past `HALO` from lines a × and b × the spacing long, plus the short-run factor at these run / spacing ratios (CapBench: 4 8 and 0.25 0.5 1 2) |
| `INTERLAYER_PAIRS` | Every pair of neighbouring captable layers |
| `END_LAYERS` | The captable layers |
| `GROUND_LAYERS` | All but the top two layers |
| `GROUND_BORROW <layer> <from>` | The other layers use the nearest studied layer below |
| `PEX_EPS_R` | The stack's effective dielectric constant between the lowest and highest metal |

Check what was read:

```
python3 Solver_Setup/Stack.py Stacks/Stack_<Name>.cfg
```

### 3. Run

From `Cap_Table_Generator`:

```
python3 Calibrate.py --stack Stacks/Stack_<Name>.cfg --list                 # solves left, rough time
python3 Calibrate.py --stack Stacks/Stack_<Name>.cfg --jobs 4               # solve, write, self-check, cost
```

The run can be stopped at any time (Ctrl-C) and started again with the same command: finished solves are kept.

| Option | What it does |
|---|---|
| `--jobs N` | FastCap2 solves at a time. About 3–4 per 16 GB of memory. |
| `--ground-jobs N` | Solves at a time in the two ground steps only. Their densest cases need several GB each, so use fewer here on a big machine. |
| `--list` | Only show how many solves are left per step and a rough time |
| `--solve`, `--write`, `--check`, `--cost` | Only that part. With none of them, all four run in turn. |
| `--out DIR` | Where the tables and tech file go. Default `SAM_PEX/Tables/<Name>/`. |
| `--results DIR` | Where the solves are kept. Default `Cap_Table_Generator/Results/<Name>/`. |
| `--ground-mirror on\|off` | `GROUND_MIRROR` in the tech file: `on` for windows cut out of a chip, `off` (default) for a whole chip |
| `--pex PATH` | pex binary for the self-check. Default `SAM_PEX/pex`. |

What happens, in order:

1. **Solve.** Eleven FastCap2 studies: same-layer pairs, far spacings, same-layer outer sides, crossings and
   parallel runs, crossings with open sides (corners), crossing arms, line ends (three studies) and ground (two
   studies). Logs go to `Results/<Name>/Logs/`.
2. **Write.** `Captable_<Name>.cfg`, `Interlayer_<Name>.cfg`, `Interlayer_Arm_<Name>.cfg`, `Endtable_<Name>.cfg`,
   `Outer_<Name>.cfg`, `Ground_V3_<Name>.cfg` and `Tech_<Name>.cfg`.
   Four more studies are run by hand, because they are only needed for V2's extra terms: `Crossings/Third_Layer_Study.py`
   and `Third_Layer_Env_Study.py` (`Third_Layer_<Name>.cfg`), `Crossings/Long_Arm_Study.py` (`Long_Arm_<Name>.cfg`), and
   `Ground/Ground_Iso_Big.py` for a better ground table. When their results are in `Results/<Name>/`, this step uses them and turns their
   terms on in the tech file; otherwise it says which one is left out.
3. **Self-check.** Cases that are not table points (widths and spacings between the grid points) are solved in
   FastCap2 and extracted by pex with the new tech file. The result is in `Results/<Name>/Self_Check.txt`.
4. **Cost.** Solves and solver CPU hours spent.

Then use the new tech file:

```
./pex design.def Tables/<Name>/Tech_<Name>.cfg out.sampex
```

### Cost

With the default grids a stack needs about 7,500 FastCap2 solves, roughly 34 CPU hours: about 8–9 hours with
`--jobs 4`, or 1–2 hours on a 32-core machine.

For CapBench Sky130HD the tables took 7,404 solves and 33.2 CPU hours.

### Self-check on CapBench

| What | Mean error | Max error |
|---|---|---|
| Same-layer coupling per µm, between grid points | 0.5% | 1.7% |
| Same-layer, 3 µm wires with their ends | 3.7% | 6.9% |
| Crossings, 3× minimum width | 2.8% | 7.5% |

The 3 µm totals come out low because the line-end table is solved for minimum-width wires, and the ends of
wider wires that both stop couple more.

### Cases that cannot be solved

A solve that runs out of memory can be skipped. Put its name, as the log shows it, in
`Stacks/Stack_<Name>_Skip.txt`, one per line, and run again. The tables are then made without it.
`Stack_Capbench_Skip.txt` lists the 35 dense ground cases the CapBench tables were made without.

### Checking the CapBench tables

The CapBench results are kept in the study folders, so the tables can be rebuilt without solving anything:

```
python3 Validation/Check_Tables.py                                  # rebuild and compare with SAM_PEX/Tables
python3 Calibrate.py --stack Stacks/Stack_Capbench.cfg --results studies --ground-mirror on --out /tmp/Cb
python3 Validation/Check_Tables.py --compare ../SAM_PEX/Tables /tmp/Cb    # two table folders, largest difference
```
