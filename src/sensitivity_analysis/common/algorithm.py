""" Main logic for the repeated stochastic simulations """

import os
import time
from multiprocessing import Pool
import numpy as np
import matplotlib.pyplot as plt
from sensitivity_analysis.common.utils import *
from sensitivity_analysis.common.uncertainty import angle_uncertainty as calculate_angle_uncertainty

confidence_level = 0.95
simulation_time_limit = 300
initial_vertical_simulation = 50 # initial_vertical_simulation

def subtract_greatest(num1, num2):
    if num1 > num2:
        return num1-num2
    elif num1 < num2:
        return num2-num1
    else:
        print("CHECK")
        return num1-num2


def simulate_batch(point, output_measure, size, workers=1):
    """Run repeated simulations at one parameter point.

    Return the observable values from this batch.
    """
    if size < 1:
        raise ValueError("size must be positive.")
    if workers < 1:
        raise ValueError("workers must be positive.")

    inputs = [point] * size

    if workers == 1:
        results = [output_measure(item) for item in inputs]
    else:
        with Pool(workers) as pool:
            results = pool.map(output_measure, inputs)

    values = []
    for value, iterations, simulation_time in results:
        if not np.isfinite(value) or value == -1:
            raise ValueError("A simulation did not return a valid output.")
        values.append(value)

    return values


def sample_neighborhood(point, neighbors, output_measure, size=50, workers=1):
    """Collect one batch at the nominal point and each neighbor."""
    nominal_samples = simulate_batch(
        point, output_measure, size, workers
    )

    neighbor_samples = [
        simulate_batch(neighbor, output_measure, size, workers)
        for neighbor in neighbors
    ]

    return nominal_samples, neighbor_samples


def summarize_neighborhood(
    point, neighbors, nominal_samples, neighbor_samples
):
    """Calculate means, gradient, and angular widths from shared samples."""
    dimension = len(point)
    if len(neighbors) != dimension or len(neighbor_samples) != dimension:
        raise ValueError("Provide one neighbor and sample list per coordinate.")

    all_samples = [nominal_samples, *neighbor_samples]
    if any(len(samples) < 2 for samples in all_samples):
        raise ValueError("Each point needs at least two observations.")

    nominal_mean = float(np.mean(nominal_samples))
    nominal_moe = margin_of_error(nominal_samples, confidence_level)

    neighbor_means = []
    gradient = []
    angles = []

    for i, (neighbor, samples) in enumerate(zip(neighbors, neighbor_samples)):
        displacement = np.asarray(neighbor) - np.asarray(point)
        changed = np.flatnonzero(displacement)

        if len(changed) != 1 or changed[0] != i:
            raise ValueError("Neighbors must follow coordinate order.")

        step = float(displacement[i])
        neighbor_mean = float(np.mean(samples))
        neighbor_moe = margin_of_error(samples, confidence_level)

        angle = calculate_angle_uncertainty(
            mean_nominal=nominal_mean,
            mean_neighbor=neighbor_mean,
            moe_nominal=nominal_moe,
            moe_neighbor=neighbor_moe,
            step=step,
        )

        neighbor_means.append(neighbor_mean)
        gradient.append((neighbor_mean - nominal_mean) / step)
        angles.append(angle)

    return {
        "nominal_mean": nominal_mean,
        "neighbor_means": neighbor_means,
        "gradient": gradient,
        "angle_uncertainties": angles,
    }


def sample_until_precise(
    point,
    neighbors,
    output_measure,
    suggested_angle=5.0,
    batch_size=50,
    max_batches=10,
    workers=1,
):
    """Refine shared samples until all angular widths meet the target."""
    if batch_size < 2:
        raise ValueError("batch_size must be at least two.")
    if max_batches < 1:
        raise ValueError("max_batches must be positive.")
    if not np.isfinite(suggested_angle) or suggested_angle < 0:
        raise ValueError("suggested_angle must be finite and non-negative.")

    nominal_samples, neighbor_samples = sample_neighborhood(
        point, neighbors, output_measure, batch_size, workers
    )

    for batch_number in range(1, max_batches + 1):
        summary = summarize_neighborhood(
            point, neighbors, nominal_samples, neighbor_samples
        )

        needs_more = [
            angle > suggested_angle
            for angle in summary["angle_uncertainties"]
        ]
        target_met = not any(needs_more)

        if target_met or batch_number == max_batches:
            return {
                **summary,
                "target_met": target_met,
                "nominal_samples": nominal_samples,
                "neighbor_samples": neighbor_samples,
            }

        nominal_samples.extend(
            simulate_batch(point, output_measure, batch_size, workers)
        )

        for i, needs_sampling in enumerate(needs_more):
            if needs_sampling:
                neighbor_samples[i].extend(
                    simulate_batch(
                        neighbors[i], output_measure, batch_size, workers
                    )
                )


def vertical_simulation(suggested_angle, point, neighbor, output_measure, list_values_nominal_point, histo_path=None, histograms:bool=False): #, graphDatabase, histograms:bool=False):
    """
	Calculates vertical simulations.

	Input: point with reaction rates values.
	Output: average time to objective, average amount of molecules, # iterations, margin of error, # vertical simulations
	"""

    current_sim_size = initial_vertical_simulation
    start_time = time.time()
    check = False

    list_values = [] + list_values_nominal_point
    avg_iterations = []
    avg_sim_time = []

    list_values_neighbor = []

    while True:

        while not check:
            # Generate simulation data for the current group
            simulation_data = [point] * current_sim_size
            simulation_data_neighbor = [neighbor] * current_sim_size

            print("Simulating...")
            with Pool(20) as pool:
                results = pool.map(output_measure, simulation_data)
            print("Simulating neighbor...")
            with Pool(20) as pool:
                results_neighbor = pool.map(output_measure, simulation_data_neighbor)

            # Process the simulation results
            print("Collecting neighbor results...")
            for r in results_neighbor:
                value, iterations, sim_time = r
                if np.isnan(value) or value == -1:
                    print("Didn't converge")
                    return -1, -1, np.mean(avg_sim_time), np.mean(avg_iterations), -1, current_sim_size, [-1], -500, -500
                list_values_neighbor.append(value)

            print("Collecting results...")
            for r in results:
                value, iterations, sim_time = r
                avg_iterations.append(iterations)
                avg_sim_time.append(sim_time)
                if np.isnan(value) or value == -1:
                    print("Didn't converge")
                    return -1, -1, np.mean(avg_sim_time), np.mean(avg_iterations), -1, current_sim_size, [-1], -500, -500
                list_values.append(value)
            else:
                check = True
                print("Check to True")

        if np.mean(list_values) == 0 or np.mean(list_values_neighbor) == 0:
            print("Something's wrong")
            return -1, -1, np.mean(avg_sim_time), np.mean(avg_iterations), -1, current_sim_size, [-1], -500, -500

        mean_nominal = np.mean(list_values)
        mean_neighbor = np.mean(list_values_neighbor)
        moe = margin_of_error(list_values, confidence_level)
        moe_neighbor = margin_of_error(list_values_neighbor, confidence_level)

        point_array = np.asarray(point, dtype=float)
        neighbor_array = np.asarray(neighbor, dtype=float)
        displacement = neighbor_array - point_array

        changed_coordinates = np.flatnonzero(displacement)
        if len(changed_coordinates) != 1:
            raise ValueError("The neighbor must differ in exactly one coordinate.")

        step = float(displacement[changed_coordinates[0]])

        angle_uncertainty = calculate_angle_uncertainty(
            mean_nominal=mean_nominal,
            mean_neighbor=mean_neighbor,
            moe_nominal=moe,
            moe_neighbor=moe_neighbor,
            step=step,
        )

        difference = mean_neighbor - mean_nominal
        uncertainty = moe + moe_neighbor

        if uncertainty == 0:
            case = 4
        elif difference > uncertainty:
            case = 1
        elif difference < -uncertainty:
            case = 2
        else:
            case = 3


        if len(list_values) == 50:
            moe_nominal_50 = moe
            moe_neighbor_50 = moe_neighbor

        if (angle_uncertainty > suggested_angle):
            # If there is no more time, we return what we have so far
            if time.time() - start_time >= simulation_time_limit:
                print("OUT OF TIME!")

                append_row_to_csv(histo_path, point, len(list_values), np.mean(list_values), np.std(list_values), moe, neighbor, len(list_values_neighbor), np.mean(list_values_neighbor), np.std(list_values_neighbor), moe_neighbor, angle_uncertainty, suggested_angle, case, total_sim_time = time.time() - start_time)

                if histograms:
                    plt.hist(list_values, bins='auto', edgecolor='black')
                    plt.title(f'Histogram for point {point}, avg={round(np.mean(list_values),2)}, moe={round(moe,2)}')
                    plt.xlabel('Values')
                    plt.ylabel('Frequency')
                    plt.grid(True)

                    file_name = f'no_angle_u_{point}.png'
                    json_file_path = os.path.join(histo_path, file_name)
                    plt.savefig(json_file_path)
                    plt.close()

                return np.mean(list_values), np.mean(list_values_neighbor), np.mean(avg_sim_time), np.mean(avg_iterations), moe, len(list_values), list_values, moe_nominal_50, moe_neighbor_50
            else:
                # Increase number of vertical simulations
                # current_sim_size += 10
                print(f"Vertical sim rn: {len(list_values)}")
                check = False
                print("Check to False")
                print("Time by now: ", time.time() - start_time)

        else:
            print("ALL GOOD")

            append_row_to_csv(histo_path, point, len(list_values), np.mean(list_values), np.std(list_values), moe, neighbor, len(list_values_neighbor), np.mean(list_values_neighbor), np.std(list_values_neighbor), moe_neighbor, angle_uncertainty, suggested_angle, case, total_sim_time = time.time() - start_time)

            if histograms:

                plt.hist(list_values, bins='auto', edgecolor='black')
                plt.title(f'Histogram for point {point}, avg={round(np.mean(list_values),2)}, moe={round(moe,2)}')
                plt.xlabel('Values')
                plt.ylabel('Frequency')
                plt.grid(True)

                file_name = f'good_angle_u_{point}.png'
                json_file_path = os.path.join(histo_path, file_name)
                plt.savefig(json_file_path)
                plt.close()
            return np.mean(list_values), np.mean(list_values_neighbor), np.mean(avg_sim_time), np.mean(avg_iterations), moe, len(list_values), list_values, moe_nominal_50, moe_neighbor_50

