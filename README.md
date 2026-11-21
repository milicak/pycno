# pycno

An idealized pycnocline box model of the Atlantic overturning circulation, written in Python.

The model predicts the pycnocline depth and the temperature and salinity of a few
well-mixed boxes (upper, deep, northern and Southern Ocean, plus an optional abyssal
AABW layer). The overturning comes from northern sinking, Southern Ocean Ekman and
eddy transports, and diffusive upwelling. It follows Gnanadesikan (1999) and
Ehlert & Levermann (2014). It is a Python port of the original MATLAB scripts,
which are kept in [`matlab_legacy/`](matlab_legacy/).

The long-term aim is a Nikurashin & Vallis (2011, 2012)-style setup (Southern Ocean
channel and basin), with buoyancy forcing for Dansgaard–Oeschger-type variability.
See the roadmap below.

## Installation

```bash
pip install -e .          # needs numpy and matplotlib
```

## Quick start

```python
from pycno import BoxModel, ehlert_levermann_2014, southern_sinking_aabw, PulseHosing, SV
from pycno.plotting import plot_overview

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

Run both MATLAB configurations and make their figures:

```bash
python examples/run_presets.py figures/
```

## Package layout

| File | Contents |
|---|---|
| `pycno/parameters.py` | All parameters with units and MATLAB names; presets |
| `pycno/physics.py` | Equation of state, diffusivity closures, transports |
| `pycno/model.py` | State, tendencies, forward-Euler time stepping, output |
| `pycno/forcing.py` | Freshwater hosing scenarios |
| `pycno/plotting.py` | Standard overview figure |
| `docs/model_description.md` | Equations, MATLAB → Python name map, issues in the original code |
| `tests/` | Comparison with a literal port of the MATLAB scripts; conservation tests |

## Tests

```bash
python -m unittest discover tests
```

The refactored model reproduces both MATLAB scripts to a relative error of 1e-10
(compared against a line-by-line transliteration in `tests/matlab_reference.py`).

## Roadmap

1. ~~Port the MATLAB code to Python~~ (done)
2. Fix the issues listed in `docs/model_description.md` §5 (salt-conserving
   hosing, abyssal layer bounds, AMOC-collapse handling)
3. Move towards the Nikurashin & Vallis framework: a vertically resolved basin
   column and a Southern Ocean channel with residual-mean (Ekman − eddy) circulation
4. Buoyancy and freshwater forcing for D–O-type oscillations (periodic,
   stochastic and threshold forcing)
