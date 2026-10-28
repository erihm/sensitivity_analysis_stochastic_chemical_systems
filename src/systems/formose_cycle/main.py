"""Run the Formose sensitivity experiment."""

import argparse

import numpy as np

from systems.formose_cycle import output_measures, parameters
from sensitivity_analysis.common.algorithm import sample_until_precise
from sensitivity_analysis.common.gradient import neighbors, sensitivity_coefficient
from sensitivity_analysis.common.plotting import vector_field_2d
from sensitivity_analysis.common.sampling import generate_grid_points, generate_simplex_points
from sensitivity_analysis.common.utils import Point, folder_results, save_to_json, scale_vectors


def main():
    measures = {
        "c_c_mol": output_measures.output_measure_cycle_closing_molecules,
        "formaldehyde_count": output_measures.output_measure_formaldehyde,
        "glycolaldehyde_count": output_measures.output_measure_glycolaldehyde,
        "size_dg": output_measures.output_measure_size_dg,
        "count_pentoses": output_measures.output_measure_count_pentoses,
        "count_pattern": output_measures.output_measure_pattern,
    }
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n_points", type=int, help="Number of grid points per dimension, or simplex lattice resolution (at least 2).")
    parser.add_argument("measure", choices=measures)
    parser.add_argument("sampling_method", choices=["grid", "simplex", "simplex_filtered"])
    parser.add_argument("--output-dir", default="results", help="Directory for result folders (default: results).")
    args = parser.parse_args()
    if args.n_points < 2:
        parser.error("n_points must be at least 2.")

    if args.sampling_method == "grid":
        sampled_points, spacing = generate_grid_points(
            parameters.dim, parameters.ip_lower_limit, parameters.ip_upper_limit,
            args.n_points,
        )
    else:
        sampled_points, spacing = generate_simplex_points(
            parameters.dim - 1, args.n_points,
            lower_limit=parameters.ip_lower_limit,
            upper_limit=parameters.ip_upper_limit,
            filter_points=args.sampling_method == "simplex_filtered",
        )
    if len(sampled_points) == 0:
        parser.error("No points were sampled; increase n_points or choose another sampling method.")
    sampled_points = np.round(sampled_points, parameters.decimal_digits)

    result_path = folder_results(
        experiment=parameters.folder_name, measure=args.measure,
        sampling_method=args.sampling_method, output_dir=args.output_dir,
    )
    data_complete = []
    data_vectors = {}
    valid_vectors = {}

    for i, coord in enumerate(sampled_points):
        point = coord.tolist()
        neighbor_points = neighbors(
            point, distance_between_points=parameters.h * spacing,
        )
        result = sample_until_precise(
            point=point,
            neighbors=neighbor_points,
            output_measure=measures[args.measure],
            suggested_angle=parameters.suggested_angle,
            batch_size=parameters.batch_size,
            max_batches=parameters.max_batches,
            workers=parameters.workers,
            confidence_level=parameters.confidence_level,
            time_limit=parameters.time_limit,
            histo_path=result_path,
            histograms=parameters.histograms,
        )

        record = Point(coordinates=point)
        record.id = i
        record.valid = result["valid"]
        record.objective_value = result["nominal_mean"] if record.valid else -1
        record.gradient_vector = result["gradient"] if record.valid else None
        record.simulation_time = result["simulation_time"]
        record.iterations_per_simulation = result["iterations_per_simulation"]
        record.total_sim_time = result["total_sim_time"]
        record.margin_of_error = result["margin_of_error"]
        record.neighbor_margins_of_error = result["neighbor_margins_of_error"]
        record.moe_nominal_50 = result["moe_nominal_50"]
        record.moe_neighbor_50 = result["moe_neighbor_50"]
        record.vertical_simulations = len(result["nominal_samples"])
        record.neighbor_means = result["neighbor_means"]
        record.neighbor_simulations = [
            len(samples) for samples in result["neighbor_samples"]
        ]
        record.angle_uncertainties = result["angle_uncertainties"]
        record.target_met = result["target_met"]
        record.stop_reason = result["stop_reason"]
        data_complete.append(record)

        if record.valid:
            valid_vectors[tuple(point)] = record.gradient_vector
            data_vectors[tuple(point)] = record.gradient_vector
        else:
            # A zero vector only positions the invalid-point marker in the plot.
            data_vectors[tuple(point)] = [0.0] * parameters.dim

        print(
            f"Point {i}: gradient={record.gradient_vector}, "
            f"angular widths={record.angle_uncertainties}, "
            f"stop={record.stop_reason}"
        )

    if any(not record.target_met for record in data_complete):
        print(
            "Some points did not meet the precision target. Valid estimates "
            "are included in plots and sensitivity coefficients; invalid points "
            "are marked. Check target_met, valid, and stop_reason in data_complete.json."
        )

    scaled_data = scale_vectors(data_vectors, max_length=spacing)
    for record in data_complete:
        if record.valid:
            vector = scaled_data[tuple(record.coordinates)]
            record.terminal_point_gradient_vector = [
                coordinate + component
                for coordinate, component in zip(record.coordinates, vector)
            ]

    save_to_json(data_complete, result_path)
    vector_field_2d(scaled_data, result_path, data_complete, parameters.input_names)
    sensitivity_coefficient(valid_vectors, parameters.input_names, result_path)


if __name__ == "__main__":
    main()
