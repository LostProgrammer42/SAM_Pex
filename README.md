# SAMPEX

![version](https://img.shields.io/badge/version-1.0-blue)
![C++](https://img.shields.io/badge/C%2B%2B-17-00599C)
![Python](https://img.shields.io/badge/python-3.11-3776AB)
![CapBench routed nets](https://img.shields.io/badge/CapBench%20routed%20nets-10.8%25%20mean%20error-brightgreen)
![speed](https://img.shields.io/badge/speed-13%20ms%20per%20window-informational)

SAMPEX is a fast parasitic capacitance extractor. It reads a DEF layout and a tech file, and writes the
capacitance between every pair of nets and from every net to the substrate.

The models come from tables that are built with the free field solver FastCap2. No commercial tool is needed,
and no training data. Tables for another process are made with one command (see Calibration).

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

The table generator and calibration (`Cap_Table_Generator`) is a separate repository that sits next to this
folder; see Calibration.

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

The tables in `Tables/` are for the CapBench Sky130HD metal stack. For another process, make your own with the
calibration below.

## Calibration: tables for your own process

`Cap_Table_Generator` (a separate repository) turns a description of the process stack into every table pex
needs and a tech file, by solving small test layouts with FastCap2. This is the same job as OpenRCX's rules
generation. No commercial solver is needed.

It must sit next to this folder:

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

1. **Solve.** Nine FastCap2 studies: same-layer pairs, far spacings, crossings and parallel runs, crossing arms,
   line ends (three studies) and ground (two studies). Logs go to `Results/<Name>/Logs/`.
2. **Write.** `Captable_<Name>.cfg`, `Interlayer_<Name>.cfg`, `Interlayer_Arm_<Name>.cfg`, `Endtable_<Name>.cfg`,
   `Ground_V3_<Name>.cfg` and `Tech_<Name>.cfg`.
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