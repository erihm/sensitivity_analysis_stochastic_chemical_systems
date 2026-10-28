"""Repeated simulations with shared nominal samples and angular uncertainty."""

import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

from sensitivity_analysis.common.utils import margin_of_error, append_row_to_csv
from sensitivity_analysis.common.uncertainty import angle_uncertainty as calculate_angle_uncertainty


def simulate_batch(point, output_measure, size, workers=1, diagnostics=None):
    """Return observations; optionally collect simulation time and iterations.

    Without diagnostics, an invalid observation raises ValueError. The adaptive
    sampler supplies a dictionary so it can record failure without dropping data.
    """
    if size < 1 or workers < 1:
        raise ValueError("size and workers must be positive.")

    inputs = [point] * size
    if workers == 1:
        results = [output_measure(item) for item in inputs]
    else:
        with Pool(workers) as pool:
            results = pool.map(output_measure, inputs)

    values = []
    for value, iterations, simulation_time in results:
        valid = np.isfinite(value) and value != -1
        if diagnostics is not None:
            diagnostics.setdefault("iterations", []).append(iterations)
            diagnostics.setdefault("simulation_times", []).append(simulation_time)
            if not valid:
                diagnostics["failed"] = True
        elif not valid:
            raise ValueError("A simulation did not return a valid output.")
        # Keep failure sentinels; use None for nonfinite values in JSON output.
        values.append(float(value) if np.isfinite(value) else None)
    return values


def sample_neighborhood(point, neighbors, output_measure, size=50, workers=1,
                        diagnostics=None):
    """Collect one batch at the nominal point and each neighbor."""
    samples = []
    for i, coordinates in enumerate([point, *neighbors]):
        details = diagnostics[i] if diagnostics is not None else None
        samples.append(simulate_batch(coordinates, output_measure, size, workers, details))
    return samples[0], samples[1:]


def summarize_neighborhood(point, neighbors, nominal_samples, neighbor_samples,
                           confidence_level=0.95):
    """Calculate means, gradient, and angular widths from shared samples."""
    dimension = len(point)
    if len(neighbors) != dimension or len(neighbor_samples) != dimension:
        raise ValueError("Provide one neighbor and sample list per coordinate.")
    if any(len(samples) < 2 for samples in [nominal_samples, *neighbor_samples]):
        raise ValueError("Each point needs at least two observations.")

    nominal_mean = float(np.mean(nominal_samples))
    nominal_moe = float(margin_of_error(nominal_samples, confidence_level))
    neighbor_means, neighbor_moes, gradient, angles = [], [], [], []

    for i, (neighbor, samples) in enumerate(zip(neighbors, neighbor_samples)):
        displacement = np.asarray(neighbor) - np.asarray(point)
        changed = np.flatnonzero(displacement)
        if len(changed) != 1 or changed[0] != i:
            raise ValueError("Neighbors must follow coordinate order.")
        step = float(displacement[i])
        neighbor_mean = float(np.mean(samples))
        neighbor_moe = float(margin_of_error(samples, confidence_level))
        angle = calculate_angle_uncertainty(
            mean_nominal=nominal_mean, mean_neighbor=neighbor_mean,
            moe_nominal=nominal_moe, moe_neighbor=neighbor_moe, step=step,
        )
        neighbor_means.append(neighbor_mean)
        neighbor_moes.append(neighbor_moe)
        gradient.append((neighbor_mean - nominal_mean) / step)
        angles.append(angle)

    return {
        "nominal_mean": nominal_mean,
        "neighbor_means": neighbor_means,
        "gradient": gradient,
        "angle_uncertainties": angles,
        "margin_of_error": nominal_moe,
        "neighbor_margins_of_error": neighbor_moes,
    }


def sample_until_precise(point, neighbors, output_measure, suggested_angle=5.0,
                         batch_size=50, max_batches=10, workers=1,
                         confidence_level=0.95, time_limit=300,
                         histo_path=None, histograms=False):
    """Refine shared samples until precision, a budget, or an invalid output.

    Budgets are checked after complete sampling rounds, so the wall-clock limit
    is soft. max_batches=None retains time-only stopping. A failed observable
    invalidates the estimate instead of averaging only its successful runs.
    """
    if batch_size < 2 or workers < 1:
        raise ValueError("batch_size must be at least two and workers positive.")
    if max_batches is not None and max_batches < 1:
        raise ValueError("max_batches must be positive or None.")
    if time_limit is not None and (not np.isfinite(time_limit) or time_limit <= 0):
        raise ValueError("time_limit must be positive and finite, or None.")
    if max_batches is None and time_limit is None:
        raise ValueError("Provide a batch limit or a time limit.")
    if not np.isfinite(suggested_angle) or suggested_angle < 0:
        raise ValueError("suggested_angle must be finite and non-negative.")
    if not 0 < confidence_level < 1:
        raise ValueError("confidence_level must be between zero and one.")
    if histograms and histo_path is None:
        raise ValueError("Provide histo_path to save histograms.")

    # Validate neighbor geometry before running any simulations.
    if len(point) == 0 or len(neighbors) != len(point):
        raise ValueError("Provide one neighbor per coordinate.")
    for i, neighbor in enumerate(neighbors):
        if len(neighbor) != len(point):
            raise ValueError("Point and neighbors must have the same dimension.")
        displacement = np.asarray(neighbor) - np.asarray(point)
        changed = np.flatnonzero(displacement)
        if (not np.all(np.isfinite(point)) or not np.all(np.isfinite(neighbor))
                or len(changed) != 1 or changed[0] != i or displacement[i] <= 0):
            raise ValueError("Neighbors must take positive steps in coordinate order.")

    diagnostics = [{} for _ in range(len(neighbors) + 1)]
    start_time = time.monotonic()
    nominal_samples, neighbor_samples = sample_neighborhood(
        point, neighbors, output_measure, batch_size, workers, diagnostics
    )
    batch_number = 1

    while True:
        valid = not any(details.get("failed", False) for details in diagnostics)
        if valid:
            summary = summarize_neighborhood(
                point, neighbors, nominal_samples, neighbor_samples, confidence_level
            )
            needs_more = [angle > suggested_angle for angle in summary["angle_uncertainties"]]
            target_met = not any(needs_more)
        else:
            summary = {
                "nominal_mean": None,
                "neighbor_means": [None] * len(neighbors),
                "gradient": [None] * len(neighbors),
                "angle_uncertainties": [None] * len(neighbors),
                "margin_of_error": None,
                "neighbor_margins_of_error": [None] * len(neighbors),
            }
            target_met = False

        elapsed = time.monotonic() - start_time
        if not valid:
            stop_reason = "invalid_output"
        elif target_met:
            stop_reason = "target_met"
        elif time_limit is not None and elapsed >= time_limit:
            stop_reason = "time_limit"
        elif max_batches is not None and batch_number >= max_batches:
            stop_reason = "max_batches"
        else:
            nominal_samples.extend(simulate_batch(
                point, output_measure, batch_size, workers, diagnostics[0]
            ))
            for i, needs_sampling in enumerate(needs_more):
                if needs_sampling:
                    neighbor_samples[i].extend(simulate_batch(
                        neighbors[i], output_measure, batch_size, workers, diagnostics[i + 1]
                    ))
            batch_number += 1
            continue
        break

    # Historical first-50 diagnostics remain available even with other batch sizes.
    first_50_moes = []
    for samples in [nominal_samples, *neighbor_samples]:
        first_50 = samples[:50]
        if len(first_50) == 50 and all(value is not None and value != -1 for value in first_50):
            first_50_moes.append(float(margin_of_error(first_50, confidence_level)))
        else:
            first_50_moes.append(None)

    result = {
        **summary,
        "valid": valid,
        "target_met": target_met,
        "stop_reason": stop_reason,
        "nominal_samples": nominal_samples,
        "neighbor_samples": neighbor_samples,
        "simulation_time": float(np.mean(diagnostics[0]["simulation_times"])),
        "iterations_per_simulation": float(np.mean(diagnostics[0]["iterations"])),
        "total_sim_time": elapsed,
        "moe_nominal_50": first_50_moes[0],
        "moe_neighbor_50": first_50_moes[1:],
    }
    if histo_path is not None:
        save_sampling_diagnostics(point, neighbors, result, histo_path, suggested_angle, histograms)
    return result


def save_sampling_diagnostics(point, neighbors, result, folder, suggested_angle,
                              histograms=False):
    """Keep the original per-direction CSV and optional nominal histogram."""
    Path(folder).mkdir(parents=True, exist_ok=True)
    for i, neighbor in enumerate(neighbors):
        samples = result["neighbor_samples"][i]
        case = 0
        nominal_std = neighbor_std = None
        if result["valid"]:
            difference = result["neighbor_means"][i] - result["nominal_mean"]
            uncertainty = result["margin_of_error"] + result["neighbor_margins_of_error"][i]
            if uncertainty == 0:
                case = 4
            elif difference > uncertainty:
                case = 1
            elif difference < -uncertainty:
                case = 2
            else:
                case = 3
            nominal_std = float(np.std(result["nominal_samples"]))
            neighbor_std = float(np.std(samples))
        append_row_to_csv(
            folder, np.asarray(point), len(result["nominal_samples"]),
            result["nominal_mean"], nominal_std, result["margin_of_error"],
            neighbor, len(samples), result["neighbor_means"][i], neighbor_std,
            result["neighbor_margins_of_error"][i], result["angle_uncertainties"][i],
            suggested_angle, case, result["total_sim_time"],
            target_met=result["target_met"], stop_reason=result["stop_reason"],
            moe_nominal_50=result["moe_nominal_50"], moe_neighbor_50=result["moe_neighbor_50"][i],
            iterations_per_simulation=result["iterations_per_simulation"],
            simulation_time=result["simulation_time"],
        )
    if histograms and result["valid"]:
        import matplotlib.pyplot as plt

        plt.hist(result["nominal_samples"], bins="auto", edgecolor="black")
        plt.title(f"Histogram for point {point}, avg={result['nominal_mean']:.2f}")
        plt.xlabel("Values")
        plt.ylabel("Frequency")
        plt.grid(True)
        prefix = "good_angle_u" if result["target_met"] else "no_angle_u"
        plt.savefig(Path(folder) / f"{prefix}_{point}.png")
        plt.close()
