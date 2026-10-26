import sys
import os
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '../../..')))
from systems.michaelis_menten.parameters import *
from systems.michaelis_menten.grammar import *
from systems.michaelis_menten.output_measures import *
from systems.michaelis_menten.utils import save_to_json
from sensitivity_analysis.common.sampling import *
from sensitivity_analysis.common.utils import *
from sensitivity_analysis.common.gradient import *
from sensitivity_analysis.common.algorithm import *
from sensitivity_analysis.common.plotting import *

if __name__ == "__main__":

    # Number of points to sample approximately
    n_points = int(sys.argv[1])

    # Measure
    measure = str(sys.argv[2])

    # Sampling mode
    sampling_method = str(sys.argv[3])

    # Create folder for results of experiments
    histo_path = folder_results(experiment="michaelis_menten", measure=measure, sampling_method=sampling_method)

    # Sample points for input space
    if sampling_method == "grid":
        sampled_points, distance_between_points = generate_grid_points(dim, ip_lower_limit, ip_upper_limit, n_points)
        sampled_points = np.round(sampled_points, decimal_digits)

    elif sampling_method == "simplex":
        sampled_points, distance_between_points = generate_simplex_points(dim-1, n_points, lower_limit=ip_lower_limit, upper_limit=ip_upper_limit)
        sampled_points = np.round(sampled_points, decimal_digits)

    elif sampling_method == "simplex_filtered":
        sampled_points, distance_between_points = generate_simplex_points(dim-1, n_points, lower_limit=ip_lower_limit, upper_limit=ip_upper_limit, filter_points=True)
        sampled_points = np.round(sampled_points, decimal_digits)

    else: print("Wrong sampling method")

    # Output measure
    if measure == "product_yield":
        output_measure = output_measure_product_yield

    elif measure == "ratio":
        output_measure = output_measure_ratio

    elif measure == "avg_complex":
        output_measure = output_measure_avg_C

    elif measure == "time_consume_substrate":
        output_measure = output_measure_time_consume_substrate

    elif measure == "time_create_product":
        output_measure = output_measure_time_create_product

    else: print("Wrong measure")


    ########## HERE STARTS THE MAIN WORKFLOW ##########
    data_complete = []
    data_vectors = {}

    for i, coord in enumerate(sampled_points):
        point = coord.tolist()
        neighbor_points = neighbors(
            point,
            distance_between_points=h * distance_between_points,
        )

        result = sample_until_precise(
            point=point,
            neighbors=neighbor_points,
            output_measure=output_measure,
            suggested_angle=suggested_angle,
            batch_size=batch_size,
            max_batches=max_batches,
            workers=workers,
        )

        record = Point(coordinates=point)
        record.id = i
        record.objective_value = result["nominal_mean"]
        record.gradient_vector = [
            float(value) for value in result["gradient"]
        ]
        record.margin_of_error = float(
            margin_of_error(result["nominal_samples"], confidence_level)
        )
        record.vertical_simulations = len(result["nominal_samples"])
        record.neighbor_means = result["neighbor_means"]
        record.neighbor_simulations = [
            len(samples) for samples in result["neighbor_samples"]
        ]
        record.angle_uncertainties = result["angle_uncertainties"]
        record.target_met = result["target_met"]

        data_complete.append(record)
        data_vectors[tuple(point)] = record.gradient_vector

        print(
            f"Point {i}: gradient={record.gradient_vector}, "
            f"angular widths={record.angle_uncertainties}, "
            f"target met={record.target_met}"
        )

    if any(not record.target_met for record in data_complete):
        print(
            "Some points reached the sampling limit before meeting "
            "the precision target. Their estimates are included in "
            "the plots; check target_met in data_complete.json."
        )

    scaled_data = scale_vectors(data_vectors, max_length=distance_between_points)

    # Saving terminal point
    for p in data_complete:
        if tuple(p.coordinates) in scaled_data:
            p.terminal_point_gradient_vector = [p.coordinates[x] + scaled_data[tuple(p.coordinates)][x] for x in range(len(p.coordinates))]

    # Save to files
    save_to_json(data_complete, histo_path)

    # Grid of 2d plots
    vector_field_2d(scaled_data, histo_path, data_complete, input_names)

    # Sensitivity coefficients
    sensitivity_coefficient(data_vectors, input_names, histo_path)
