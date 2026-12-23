# SAMPEX

![Version](https://img.shields.io/badge/version-1.0-blue)
![C++](https://img.shields.io/badge/C%2B%2B-17-00599C)
![Python](https://img.shields.io/badge/python-3.11-3776AB)

SAMPEX is a fast parasitic capacitance extractor. It reads a DEF layout and a tech file, and writes the
capacitance between every pair of nets and from every net to the substrate.

The models come from tables that are built with the free field solver FastCap2. No commercial tool is needed,
and no training data.

## Results

These are on CapBench (Sky130HD), compared against the RWCap field solver.

| Nets | Windows | Mean error | Median | Within 20% |
|---|---|---|---|---|
| Routed nets | all 17,668 | 10.8% | 7.6% | 88% |
| Cell nets | all 17,668 | 12.9% | 9.6% | 81% |
| Supply nets | all 17,668 | 13.7% | 8.9% | 79% |
| Routed nets, SAMPEX | 1,552 with OpenRCX labels | 11.6% | 8.9% | 85% |
| Routed nets, OpenRCX | same 1,552 | 38.5% | 32.3% | 34% |

- **Speed:** about 13 ms per window, including the CAP3D-to-DEF conversion.
- **Pair coverage:** the net pairs SAMPEX reports hold 95.9% of RWCap's total coupling.

## Build

pex is a unity build: compile only `Pex_Test.cpp`, which includes the other sources.

```
g++ -O2 -std=c++17 -o pex Pex_Test.cpp
```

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
| `--dedup=on\|off` | `INTERLAYER_DEDUP` | Counts each crossing spot once. Without it, a via pad on a wire end or a sliver of overlapping shapes can be counted several times. Needs `INTERLAYER ON`. |
| `--ends=on\|off` | `SAMELAYER_END` | Adds the extra coupling at the two ends of a same-layer facing stretch. The field wraps around the end of the shorter wire, so the coupling there is more than the per-µm value. |
| `--end-env=on\|off` | `SAMELAYER_END_ENV` | Scales each end by its surroundings: metal continuing past the end, and a neighbour on the far side. Only matters with `SAMELAYER_END ON`. |
| `--cap-env=on\|off` | `CAP_ENV` | Older same-layer model that also looks at metal above and below and at metal in the gap. Off by default: on CapBench it is less accurate than the default. |
| `--end-capenv=local\|none` | `SAMELAYER_END_CAPENV` | Only with `CAP_ENV ON`: the end term uses CAP_ENV's per-µm value at each end (`local`) or the unshielded value (`none`). |
| `--ground=on\|off` | `GROUND` | Capacitance from each net to the substrate (`GROUND_V3_FILE`). It is worked out per connected piece of metal from its area, outline and corners, then reduced by the other metal around and below it. |
| `--ground-mirror=on\|off` | `GROUND_MIRROR` | What the ground model assumes lies past the edge of the layout. `on` treats it as mirror images of the layout, which suits a small window cut out of a bigger chip (like CapBench). `off` treats it as empty, which suits a whole chip. |
| `--merge=on\|off` | `MERGE_FRAGMENTS` | Merges touching fragments of the same net's wire into one shape before extraction, so a wire split into pieces is treated as one. |
| `--min-run=<um>` | `MIN_RUN` | Facing stretches shorter than this get no resistor cuts of their own (RC network only). 0 = off. |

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
CAP_ENV OFF                           # older model with metal above/below and blockers
DENSITY_WINDOW 1.0                    # CAP_ENV only: length over which metal density is measured
SAMELAYER_END_FILE Endtable_Capbench.cfg
SAMELAYER_END ON                      # extra coupling at stretch ends
SAMELAYER_END_ENV ON                  # ends scaled by their surroundings
```

**Adjacent-layer coupling**

```
INTERLAYER_FILE Interlayer_Capbench.cfg          # crossing and parallel-overlap tables
INTERLAYER ON
INTERLAYER_ARM_FILE Interlayer_Arm_Capbench.cfg  # arm-length factors
INTERLAYER_ARM ON
INTERLAYER_DEDUP ON
```

**Ground (substrate)**

```
GROUND_V3_FILE Ground_V3_Capbench.cfg
GROUND ON
GROUND_MIRROR ON     # ON for windows cut from a chip, OFF for a whole chip
```

**Resistance and wire handling**

```
RSHEET met1 0.125    # sheet resistance per layer, ohm/square
CUT_R mcon 9.3       # resistance per via cut, ohm
MAX_SEG_LEN 0        # if > 0, wires are cut so no resistor is longer than this
MERGE_FRAGMENTS ON
MIN_RUN 0.0
```

`Tables/Tech_Capbench.cfg` is the complete file used for the CapBench results.

## Input: what goes into the DEF

pex always reads DEF. Results depend on how much of the layout's metal is in it.

| Mode | What is in the DEF | How to make it | Accuracy on CapBench (routed nets) |
|---|---|---|---|
| **Full geometry** | Every piece of metal: routing, cell pins, wiring inside the cells, VDD/VSS | From a 3-D layout: `Tools/Cap3d_To_Def.py` | 10.8% |
| **Post-route** | Routed DEF plus each cell's LEF view (pins and obstructions): the same input OpenRCX gets | `Tools/Lef_To_Def.py window.def tech.lef cells.lef out.def` | about 22% |
| **Routing only** | The routed DEF as it comes from the router | No conversion | about 36% |

The full-geometry figure is the current default on all windows. The post-route and routing-only figures were
measured on the 15,177 routed nets that have OpenRCX labels, before the ground model was added.

Full geometry is the most accurate, because cell interiors couple strongly to the routing above them.

**Coming later:** routed DEF plus cell GDS as input, so full-geometry extraction works directly in a normal
design flow.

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
| `--keep` | Keep each window's DEF and `.sampex` |
| `--interlayer`, `--arm`, `--dedup`, `--halo`, `--ends`, `--end-env`, `--cap-env`, `--end-capenv`, `--ground`, `--ground-mirror` | Passed on to pex, as in Options |
| `--out` | Output folder |

- **Output:** `<out>/summary.txt`, `nets.csv` (one row per net) and `pairs.csv` (one row per net pair).
- **Reruns:** finished windows are skipped, so delete `<out>` after changing the tech file or a table.

## Folders

| Folder | What is in it |
|---|---|
| (root) | C++ sources |
| `Tables/` | The tech file `Tech_Capbench.cfg` and the tables it lists |
| `Tools/` | `Run_Capbench.py`, `Cap3d_To_Def.py`, `Lef_To_Def.py`, `Spef_Lite.py` (net name helpers) |
| `Visualizers/` | 2-D and 3-D viewers for `.sampex` results |
| `Runs/` | Run results (not in git) |

## Sources

| File | Role |
|---|---|
| `Pex_Test.cpp` | Main program: reads the inputs, runs the models, writes the results |
| `Helpers.cpp` | DEF and tech file readers, shared helpers |
| `Quad_Trees.cpp` | Spatial index for finding neighbours |
| `Connectivity.cpp` | Which shapes belong to which net |
| `Merge.cpp` | Merges touching fragments of a wire |
| `Interlayer.cpp` | Coupling between adjacent layers: crossings, parallel overlap, arm factor |
| `Ends.cpp` | Extra coupling at the ends of same-layer facing stretches |
| `GroundV3.cpp` | Capacitance to the substrate |
| `RCNet.cpp` | RC network per net |

## Tables

The tables in `Tables/` are for the CapBench Sky130HD metal stack. Custom captable generation for your own
process will be added later.