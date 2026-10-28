# Sensitivity analysis for stochastic chemical systems

Estimate sensitivities of expected simulation outputs using forward finite differences. Repeated stochastic simulations provide estimates of sampling uncertainty, expressed as angular widths.

## Paper material

`paper/` contains the source code, experimental results, and figures before refactoring. See `paper/ARCHIVE.md` for provenance and `paper/README.md` for the original instructions.

## Setup

Requires Python 3.10+ and a separate MØD installation with `mod.stochsim`.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -e ".[dev]"
```

If MØD is installed in `$HOME/.local/lib`, expose it once per terminal
session:

```bash
export PYTHONPATH="$HOME/.local/lib${PYTHONPATH:+:$PYTHONPATH}"
```

Adjust that directory if MØD is installed elsewhere.

## Run the demo

From the repository root:

```bash
python examples/michaelis_menten_demo.py --output results/mm_demo.json
```

The demo estimates how product count at a fixed simulation horizon responds to binding, unbinding, and catalysis rates.

Options:

```bash
python examples/michaelis_menten_demo.py --help
```

Results include gradient estimates, angular uncertainty widths, sample counts, and whether every direction met the requested precision.
`target_met: false` means the sampling budget was exhausted before all directions met that target.

## Tests

```bash
python -m pytest -v
```

The tests use numerical examples and artificial simulation outputs; they do not require MØD.