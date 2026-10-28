"""Small result containers and statistics/file helpers."""

import csv
import json
from datetime import datetime
from math import sqrt
from pathlib import Path

import numpy as np
from scipy import stats


class Point:
    """Results for one nominal parameter point."""

    def __init__(self, coordinates):
        self.id = None
        self.coordinates = coordinates
        self.objective_value = None
        self.gradient_vector = None
        self.terminal_point_gradient_vector = None
        self.iterations_per_simulation = None
        self.margin_of_error = None
        self.vertical_simulations = None
        self.simulation_time = None
        self.neighbor_means = None
        self.neighbor_simulations = None
        self.angle_uncertainties = None
        self.target_met = None
        self.valid = None
        self.stop_reason = None
        self.total_sim_time = None
        self.neighbor_margins_of_error = None
        self.moe_nominal_50 = None
        self.moe_neighbor_50 = None


def margin_of_error(data, confidence_level):
    """Student-t margin of error for the sample mean."""
    if len(data) < 2:
        raise ValueError("At least two observations are required.")
    if not 0 < confidence_level < 1:
        raise ValueError("confidence_level must be between zero and one.")
    t_score = stats.t.ppf(1 - (1 - confidence_level) / 2, len(data) - 1)
    return t_score * np.std(data, ddof=1) / sqrt(len(data))


def scale_vectors(data, max_length):
    """Scale vectors together, preserving an empty or all-zero field."""
    if not data:
        return {}
    largest = max(abs(value) for vector in data.values() for value in vector)
    if largest == 0:
        return {point: list(vector) for point, vector in data.items()}
    factor = largest / max_length
    return {
        point: [component / factor for component in vector]
        for point, vector in data.items()
    }


def folder_results(experiment, measure, sampling_method, output_dir="results"):
    """Create a fresh result folder without deleting existing results."""
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S_%f")
    folder = Path(output_dir) / f"{experiment}_{measure}_{sampling_method}_{timestamp}"
    folder.mkdir(parents=True)
    return str(folder)


def save_to_json(data_complete, folder_path):
    """Save point records using the existing data_complete.json format."""
    folder = Path(folder_path)
    folder.mkdir(parents=True, exist_ok=True)
    with (folder / "data_complete.json").open("w") as file:
        json.dump([point.__dict__ for point in data_complete], file, indent=4, allow_nan=False)
    print(f"Data saved to {folder / 'data_complete.json'}")


def append_row_to_csv(folder_path, x, num_simulations, avg_y, std_dev_y, moe_y,
                      neighbor, sims_neighbor, avg_y_neighbor, std_dev_y_neighbor,
                      moe_neighbor, angle_uncertainty, suggested_uncertainty,
                      case, total_sim_time, target_met=None, stop_reason=None,
                      moe_nominal_50=None, moe_neighbor_50=None,
                      iterations_per_simulation=None, simulation_time=None):
    """Append diagnostics, keeping the original columns before the new fields."""
    headers = [
        "Point x", "Number of Simulations", "Average Output Value",
        "Standard Deviation Output", "MoE", "Neighbor", "Sims Neighbor",
        "Average Output Value Neighbor", "Standard Deviation Output Neighbor",
        "MoE Neighbor", "Angle Uncertainty", "Suggested Uncertainty", "Case",
        "Total Sim Time", "Target Met", "Stop Reason", "MoE Nominal 50",
        "MoE Neighbor 50", "Iterations per Simulation", "Simulation Time",
    ]
    row = [
        x, num_simulations, avg_y, std_dev_y, moe_y, neighbor, sims_neighbor,
        avg_y_neighbor, std_dev_y_neighbor, moe_neighbor, angle_uncertainty,
        suggested_uncertainty, case, total_sim_time, target_met, stop_reason,
        moe_nominal_50, moe_neighbor_50, iterations_per_simulation, simulation_time,
    ]
    file_path = Path(folder_path) / "statistical_data.csv"
    file_exists = file_path.exists() and file_path.stat().st_size > 0
    with file_path.open("a", newline="") as file:
        writer = csv.writer(file)
        if not file_exists:
            writer.writerow(headers)
        writer.writerow(row)
