# Soft Matter (2026): impacting spheres, from liquid drops to elastic beads

This folder stores the peak-force data and the analysis notebook behind the
unified Wagner–Hertz force scaling in

> S. Jana, J. Kolinski, D. Lohse and V. Sanjay, "Impacting spheres: from
> liquid drops to elastic beads", *Soft Matter* **22**, 2226–2236 (2026).
> [doi:10.1039/D5SM01078K](https://doi.org/10.1039/D5SM01078K)

The folder name uses the DOI suffix `D5SM01078K`, because the full DOI contains
a slash. The GitHub release `sm-2026-D5SM01078K` marks the repository state
for the paper.

## Contents

| File | Description |
| --- | --- |
| `all_data.dat` | Peak impact force for 1052 Kelvin–Voigt sphere simulations. The file is space-separated with a header and a leading row index. The columns are `We`, `force_max`, `Ec` and `El`. |
| `unifiedForceScaling.ipynb` | Reads `all_data.dat`, fits the tanh-weighted transition between the Wagner and Hertz limits and plots the force against `El` for each `We`. |

Dimensionless groups, with sphere radius $R_0$, impact velocity $V_0$, sphere
density $\rho_l$, shear modulus $G$ and surface tension $\gamma$:

- $We = \rho_l V_0^2 R_0/\gamma$ ranges from 1 to 1000.
- $Ec = G R_0/\gamma$ is the elastocapillary number.
- $El = G/(\rho_l V_0^2) = Ec/We$ ranges from $10^{-4}$ to $10^{4}$.
- `force_max` is $F_{\max}/(\rho_l V_0^2 R_0^2)$.

The notebook uses these limits:

- Hertz: $F_{\max} = 5.3\,El^{0.4}$.
- Wagner: $F_{\max} = 3.2$.
- Capillary-corrected Wagner, for $We < 20$: $F_{\max} = 3.24 + 3.2/We$.

The weight between them is $\tfrac{1}{2}\{1 + \tanh[a(El - El_0)]\}$. For
$We \ge 20$, the fit gives $a \approx 4.63$ and $El_0 \approx 0.41$. Fits at
$We = 1, 2, 4$ and $10$ follow in the notebook.

## Reproducing the figures

Run the notebook from this folder. It reads `all_data.dat` through a relative
path. It needs NumPy, pandas, Matplotlib and SciPy. The plots render text with
LaTeX (`text.usetex`), so either install LaTeX or set that option to `False`.

```sh
cd SM-DOI-D5SM01078K
jupyter notebook unifiedForceScaling.ipynb
```

## Simulation provenance

Each row of `all_data.dat` is one axisymmetric Basilisk simulation of a
Kelvin–Voigt sphere hitting a rigid, non-wetting wall through a gas. The
present driver is `simulationCases/bounce-kv.c`, which inherits
`INFINITE_RELAXATION` from `src-local/twoPhase-ve.h`. The settings were:

- sphere Ohnesorge number $10^{-2}$ and gas Ohnesorge number $10^{-4}$;
- gas-to-sphere density ratio $10^{-3}$;
- no gravity;
- domain size $4R_0$;
- maximum refinement level 10.

The data were added in commit `91e042b` and were produced with the legacy
driver `kelvinVoigt/bounceElastic.c`, which has the same physical settings.
The drivers were later consolidated into `simulationCases/`. The Basilisk
version used for the original runs was not recorded. `basilisk.ref` pins the
release for current runs, so a rerun with it is a reproduction, not a
bit-for-bit regeneration of these data.

To compute a new peak force, run
`simulationCases/runSimulation.sh bounce-kv We Ec` and then
`postProcess/pforce.sh bounce-kv We Ec` from a separate output directory, as
described in the top-level `README.md`.
