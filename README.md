# Sensitivity analysis for stochastic chemical systems

Estimate sensitivities of expected simulation outputs using forward finite differences. Repeated stochastic simulations provide estimates of sampling uncertainty, expressed as angular widths.

## Paper material

`paper/` is the untouched archive of the paper's source code, experimental results, and figures. See `paper/ARCHIVE.md` for provenance and `paper/README.md` for the original instructions. The maintained code is in `src/`, with a small example in `examples/`.

## Setup

Requires Python 3.10+ and a separate MØD installation with `mod.stochsim`.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -e .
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

The demo estimates how product count at a fixed simulation horizon responds to binding, unbinding, and catalysis rates. It uses one nominal point and three neighbors, a short horizon of one model time unit, and one worker.

Options:

```bash
python examples/michaelis_menten_demo.py --help
```

Results include gradient estimates, angular widths, sample counts, margins of error, timing, and a stop reason. `target_met: false` means the requested precision was not achieved; check `stop_reason` for a sampling limit or invalid simulation output. Unavailable estimates are saved as JSON `null`.

## Run either system

After setup, run from the repository root:

```bash
python -m systems.michaelis_menten.main 4 product_yield simplex_filtered
python -m systems.formose_cycle.main 4 size_dg simplex_filtered
```

The arguments are points per coordinate, output measure, and sampling method. These examples each select one interior simplex point. Formose uses a longer model horizon and can be substantially slower than the demo. Use `--help` to list all measures and options. Sampling methods are `grid`, `simplex`, and `simplex_filtered`; the filtered simplex omits points with zero coordinates. In three dimensions, `grid` has `n³` points and the unfiltered simplex has `n(n+1)/2` points.

Results go into a new experiment folder under `results/`, relative to the working directory. Set `--output-dir PATH` to change the parent folder. Outputs include `data_complete.json`, sampling statistics in `statistical_data.csv`, vector-field plots, and sensitivity coefficients.

## Configuration and interpretation

Edit the selected model's `parameters.py` in `src/systems/michaelis_menten/` or `src/systems/formose_cycle/`. It holds initial molecule counts, the simulation horizon (`sim_length` or `duration`), input limits, neighbor spacing `h`, confidence level, target angular width, batch size, sampling limits, workers, and optional histograms. The demo overrides the horizon and sampling settings through its existing command-line options; it uses that model's confidence level and time limit.

Both systems share nominal samples across coordinate directions and refine uncertain neighbors in batches. Michaelis–Menten defaults to at most ten rounds; Formose has no round limit. Both use a 300-second time limit per neighborhood. This limit is checked after a complete sampling round, including the initial round, and does not interrupt a running simulation. Elapsed time can therefore exceed it. A sampling limit returns the estimates collected so far; check `valid`, `target_met`, and `stop_reason` before using them. Invalid simulation outputs leave the estimates unavailable.

Gradients use forward coordinate differences with the actual neighbor displacement. Simplex sampling chooses the nominal points; the coordinate perturbations do not stay on the simplex and can exceed the nominal input limits. Angular widths describe sampling uncertainty in those differences, not finite-difference approximation error or a simultaneous confidence guarantee. Repeated runs are stochastic.

For compatibility, Michaelis–Menten's `avg_complex` measure reports the maximum complex count along the trace. `time_create_product` measures the time to reach 500 product molecules; keep that fixed target in mind if changing the initial substrate count. A time-based observable returns an invalid result when its event is not reached within the simulation horizon.

## Tests

```bash
python -m pip install -e ".[dev]"
python -m pytest -v
```

The tests use numerical examples and artificial simulation outputs; they do not require MØD.
