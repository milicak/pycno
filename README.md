# pycno

Idealized models of the Atlantic overturning circulation, written in Python. The
aim is to study paleoclimate variability such as Dansgaard–Oeschger events.

There are two models:

- **`pycno.nv`: channel-basin model** in the spirit of Nikurashin & Vallis (2011,
  2012). It has a vertically resolved basin column, a Southern Ocean channel with
  residual-mean (Ekman − eddy) overturning, and a northern convective column
  coupled by thermal wind. It produces the NADW cell, the Southern Ocean upper
  cell and the AABW cell. See [`docs/nv_model.md`](docs/nv_model.md).
- **`pycno.box`: pycnocline box model** (Gnanadesikan 1999; Ehlert & Levermann
  2014). It is a Python port of the original MATLAB scripts, which are kept in
  [`matlab_legacy/`](matlab_legacy/). See
  [`docs/model_description.md`](docs/model_description.md).

## Installation

```bash
pip install -e .          # needs numpy (>= 1.26), scipy and matplotlib
```

## Quick start: channel-basin model

```python
from pycno.nv import ChannelBasinModel, NVParameters, buoyancy_from_temperature
from pycno.nv.forcing import Constant, Sinusoid, RedNoise
from pycno.nv.plotting import plot_overview

model = ChannelBasinModel(NVParameters())
spinup = model.run(3000)                  # about 15 s; reaches a steady state
print(spinup.amoc[-1] / 1e6, "Sv")         # ~15 Sv

# The model keeps its state: change the forcing and continue.
# Any forcing parameter can be a number or a function of time (years).
b0 = model.p.b_north_surface
model.p = model.p.copy(
    b_north_surface=Constant(b0) + Sinusoid(buoyancy_from_temperature(1.0), period=1500)
                    + RedNoise(std=buoyancy_from_temperature(0.2), tau=20, seed=1)
)
res = model.run(6000)
plot_overview(res)
```

## Quick start: box model

```python
from pycno import BoxModel, ehlert_levermann_2014, southern_sinking_aabw, PulseHosing, SV
from pycno.box.plotting import plot_overview

# Original 4-box configuration, with one 2 Sv hosing pulse in years 501-549
res = BoxModel(ehlert_levermann_2014()).run()
print(res.phi_N[-1] / SV, "Sv")
plot_overview(res)

# Change any parameter with .copy()
p = southern_sinking_aabw().copy(
    tau=0.12,
    hosing=PulseHosing([(200, 300)], amplitude=0.5 * SV),
    on_reversal="clip",
)
res = BoxModel(p).run(1000)
res.save("run.npz")          # or res.to_dataframe()
```

Examples (figures are written to the given folder):

```bash
python examples/nv_setup_plots.py figures/ts_spinup_control  # T/S set-up: diffusivity, spin-up surface forcing and fluxes
python examples/nv_sensitivity.py figures/sensitivity          # kappa_basin; tau with constant K, Visbeck K, flux channel surface (25 runs, ~5 min)
python examples/nv_sensitivity_plots.py figures/sensitivity    # figures and summary tables for the above
python examples/nv_so_options.py figures/so_options          # SO wind-stress profile and Ekman tapers (5 runs)
python examples/compare_pymoc.py figures/pymoc_comparison    # single-basin comparison with PyMOC (needs PyMOC)
python examples/simple_do_model.py figures/simple_do          # port of the Nadeau et al. (2025) simple D-O model (Fig. 7)
python examples/nv_do_sweep.py figures/do_sweep              # global-cooling sweep with northern sea ice (args: noise factor, EOS, cooling list, exchange)
python examples/nv_spinup_and_forcing.py figures/   # channel-basin (buoyancy): spin-up, periodic forcing
python examples/nv_hosing_experiments.py hosing/          # channel-basin (T/S): pulses, hysteresis, noise (~15 min)
python examples/nv_hosing_experiments.py hosing_ex/ 5 300 # same, with 5 Sv surface-intensified basin-north exchange
python examples/nv_hosing_plots.py hosing/          # figures for the above
python examples/box_presets.py figures/             # the two MATLAB configurations
```

## Package layout

| File | Contents |
|---|---|
| `pycno/nv/parameters.py` | Channel-basin parameters, buoyancy/freshwater conversion helpers |
| `pycno/nv/forcing.py` | Forcing building blocks: `Constant`, `Sinusoid`, `Pulses`, `Ramp`, `RedNoise` |
| `pycno/nv/column.py` | Vertical grid, upwind advection, implicit mixing, convective adjustment |
| `pycno/nv/overturning.py` | Southern Ocean residual streamfunction; northern thermal wind |
| `pycno/nv/model.py` | `ChannelBasinModel`: coupling, time stepping, output |
| `pycno/nv/plotting.py` | Overview figure |
| `pycno/box/` | Box model: parameters/presets, physics, model, forcing, plotting |
| `docs/` | Equations and assumptions of both models |
| `tests/` | Numerics, conservation, analytic and regression tests (incl. MATLAB comparison) |

## Tests

```bash
python -m unittest discover tests
```

The box model reproduces both MATLAB scripts to a relative error of 1e-10 (compared
against a line-by-line transliteration in `tests/matlab_reference.py`). The
channel-basin tests check conservation, the analytic thermal-wind solution,
streamfunction signs and the spin-up state.

## Roadmap

1. ~~Port the MATLAB code to Python~~ (done)
2. ~~Channel-basin model in the Nikurashin & Vallis framework, buoyancy only~~ (done)
3. ~~Separate temperature and salinity, with mixed boundary conditions~~
   (done: `tracers="ts"`, see `docs/nv_model.md` §4)
4. D–O experiments: freshwater pulses, hysteresis, noise-induced transitions
   (first set in `examples/nv_hosing_experiments.py`); next, Southern Ocean
   wind and buoyancy changes, and sea-ice-like northern forcing
5. Fix the issues in the box model (`docs/model_description.md` §5)
