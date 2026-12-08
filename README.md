# Soft Sphere Impacts

## Problem

An axisymmetric sphere impacts a solid wall. The three impact drivers describe a
Newtonian drop, a viscoelastic drop with finite relaxation time and a
Kelvin–Voigt sphere in the infinite-relaxation limit. A fourth driver,
`takeoff-kv.c`, measures the contact time and the take-off of a Kelvin–Voigt
sphere.

## Published work

Jana, Kolinski, Lohse and Sanjay, "Impacting spheres: from liquid drops to
elastic beads", *Soft Matter* **22**, 2226–2236 (2026),
[doi:10.1039/D5SM01078K](https://doi.org/10.1039/D5SM01078K). The peak-force
data and the unified Wagner–Hertz scaling notebook are in
[`SM-DOI-D5SM01078K/`](SM-DOI-D5SM01078K/README.md). The release
`sm-2026-D5SM01078K` marks the repository state for the paper.

## Layout

```
src-local/twoPhase.h - filtered two-phase flow and momentum-conserving advection
src-local/twoPhase-ve.h - log-conformation update and stress coupling
src-local/takeoff-detect.h - contact and take-off state machine
simulationCases/bounce.c - Newtonian drop
simulationCases/bounce-ve.c - finite-relaxation viscoelastic drop
simulationCases/bounce-kv.c - Kelvin–Voigt sphere
simulationCases/takeoff-kv.c - Kelvin–Voigt contact time and take-off
simulationCases/runSimulation.sh - compile and run a driver
postProcess/ - snapshot extraction, force, footprint, take-off and video tools
tests/ - unit tests for the take-off detector and takeoff.py
SM-DOI-D5SM01078K/ - Soft Matter (2026) force-scaling data and notebook
```

## Method

The drivers use Basilisk's centred Navier–Stokes solver on an adaptive
axisymmetric grid. The volume fraction tracks the interface. Mesh adaptation
uses volume fraction, velocity and curvature, with conformation components
added for the viscoelastic and Kelvin–Voigt cases. Each driver can restore
from `dump` in its working directory.

Reproducing a published figure requires rerunning the simulations with the
solver commit and the release in `basilisk.ref` that produced it.

## Running

From the repository root, download and inspect the installer at the pinned
release, then install Basilisk into the checkout.

```sh
tag=$(cat basilisk.ref)
curl -fsSLO "https://raw.githubusercontent.com/comphy-lab/basilisk-C/$tag/reset_install_basilisk-ref-locked.sh"
# Inspect the downloaded script before running it.
bash reset_install_basilisk-ref-locked.sh --ref="$tag"
```

From a separate output directory for each run, call the runner using its
absolute path. It passes the positional arguments directly to the driver.

```sh
/path/to/Soft-Sphere-Impacts/simulationCases/runSimulation.sh bounce 20
/path/to/Soft-Sphere-Impacts/simulationCases/runSimulation.sh bounce-ve 20 0.1 1.0
/path/to/Soft-Sphere-Impacts/simulationCases/runSimulation.sh bounce-kv 20 0.1
/path/to/Soft-Sphere-Impacts/simulationCases/runSimulation.sh bounce-ve-wi 100 0.1 0.1
```

The drivers take `We` (Weber number), followed by `Ec` (elastocapillary
number) for Kelvin–Voigt or `Ec De` (Deborah number last) for finite relaxation.
Both viscoelastic drivers use `Ec/We` for the modulus. The finite-relaxation
driver uses `sqrt(We)*De` for the relaxation time in solver units. The `bounce-ve-wi` runner builds the same finite-relaxation
source with `BOUNCE_VE_EL_WI` and takes the dimensionless modulus
`El = G/(rho*V^2)` and relaxation time `Wi = lambda*V/R` directly. The runner defaults to a serial build. Set `OPENMP=1` with a
compiler that supports `-fopenmp` to use the eight threads of the earlier
launchers. Override the count with `OMP_NUM_THREADS`.

Run the post-processing scripts from the simulation output directory. They
read `intermediate/` and `log`. Force extraction replaces the per-run
pressure and footprint tables and appends to case-specific summary files in
the parent directory (for example, `force_max_bounce-ve.dat`). The Python tools use NumPy, pandas, Matplotlib and
SciPy. Video generation also uses LaTeX and FFmpeg.

```sh
/path/to/Soft-Sphere-Impacts/postProcess/pforce.sh bounce 20
/path/to/Soft-Sphere-Impacts/postProcess/video.sh 4 512 20 0.01
```

For force extraction, `bounce-ve` takes `We`, `bounce-kv` takes `We Ec`,
and `bounce-ve-wi` takes `We El`. A final video argument sets the output
filename, for example `elastic_We20.mp4` for the Kelvin–Voigt case.

## Contact time and take-off

`takeoff-kv.c` takes the sphere Ohnesorge number `Oh` and the
elastocapillary number `Ec = GR/gamma`, with optional maximum level
(default 12), end time (default 10) and gap threshold `hstar` (default
`0.004R`). The Weber number is 1, so the solver units are capillary units.
The gas has Ohnesorge number `1e-5` and density ratio `1e-3`, and gravity is
absent. The elastic modulus and the viscosity are set independently.

```sh
MPI=1 NP=4 /path/to/Soft-Sphere-Impacts/simulationCases/runSimulation.sh takeoff-kv 1.75 0
MPI=1 NP=4 /path/to/Soft-Sphere-Impacts/simulationCases/runSimulation.sh takeoff-newtonian 1.75 0
```

`MPI=1` builds with `mpicc` and runs `NP` ranks. `CPUSET` pins the launch
with `taskset`. The `takeoff-newtonian` build removes the elastic stress.
At `Ec = 0` it reproduces the `takeoff-kv` log exactly, because both builds
then use the same adaptation criteria.

Each step of `tlog = 5e-4` adds to `log` the kinetic energy, the
centre-of-mass velocity and position, the minimum gap `hmin` between the
interface and the wall, the footprint radius, the cell count and the
wall-clock time. Contact starts when `hmin < hstar`. Take-off is the first
later time with `hmin > hstar` and a centre-of-mass velocity away from the
wall. The run stops 0.5 time units after take-off, when the kinetic energy
falls below `1e-5` of its initial value during contact, or at the end time.
The detector is a plain C state machine in `src-local/takeoff-detect.h`.
The run then writes `takeoff-summary.dat` with the contact and take-off times,
the take-off velocity and the gap at take-off in units of the smallest cell.
A band of cells within `0.0125R` of the wall is kept at the maximum level
under the footprint, so that the gas film stays resolved.

Each run directory must be new. The runner writes `manifest.json` with the
component commit, the Basilisk ref, the compile command and the executable
hash. `RESTART=1` continues a run from `dump` and `takeoff-state` in the
current directory and writes a separate restart manifest.

`postProcess/takeoff_criteria.py` compares contact and take-off times
from `log` under a fixed gap threshold, thresholds of 2.5, 3 and 4 smallest
cells, the centre-of-mass force and the footprint within three cells.

`postProcess/takeoff.py` collects the summaries from several run
directories. For each `Ec` and level it brackets the threshold Ohnesorge
number between the largest bouncing and the smallest non-bouncing `Oh`.
Runs that reach the end time still in contact count as non-bouncing and
mark the bracket provisional. Runs whose gap never fell below `hstar` are
skipped. A take-off with fewer than four cells across the film is flagged.
`--compare-levels` gives the contact and take-off times of the same case at
each level, relative to the finest. `--alpha-fit` fits
`Oh_c = Oh_c0 sqrt(1 + alpha Ec)` to the bracket midpoints of one level,
which `--level` selects. The script needs only the Python standard library.

```sh
python3 /path/to/Soft-Sphere-Impacts/postProcess/takeoff.py runs/* --alpha-fit
```

The unit tests drive the detector with synthetic gap and velocity traces
and check `takeoff.py` on synthetic summaries.

```sh
gcc -std=c99 -Wall -Wextra -I src-local tests/test_takeoff_detect.c -o /tmp/test_takeoff_detect -lm
/tmp/test_takeoff_detect
python3 -m unittest discover -s tests -p 'test_takeoff_py.py'
```
