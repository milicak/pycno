"""
Run the two configurations of the original MATLAB scripts and plot them.

    python examples/run_presets.py [output_dir]

Writes ``four_box.png`` and ``aabw.png`` (and the .npz output) to
``output_dir`` (default: current directory).
"""

import sys
import warnings
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

from pycno import SV, BoxModel, ehlert_levermann_2014, southern_sinking_aabw  # noqa: E402
from pycno.box.plotting import plot_overview  # noqa: E402

outdir = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(".")
outdir.mkdir(parents=True, exist_ok=True)

cases = {
    "four_box": ("4-box model (Ehlert & Levermann 2014)", ehlert_levermann_2014()),
    "aabw": ("5-layer model with Southern Ocean sinking (AABW)", southern_sinking_aabw()),
}

for name, (title, params) in cases.items():
    with warnings.catch_warnings():
        warnings.simplefilter("once", RuntimeWarning)
        res = BoxModel(params).run()
    print(f"{name:9s}: {len(res.time)} years, final AMOC = {res.phi_N[-1] / SV:.2f} Sv, "
          f"H_pyc = {res.H_pyc[-1]:.0f} m")
    res.save(outdir / f"{name}.npz")
    fig = plot_overview(res, title=title)
    fig.savefig(outdir / f"{name}.png", dpi=120)
