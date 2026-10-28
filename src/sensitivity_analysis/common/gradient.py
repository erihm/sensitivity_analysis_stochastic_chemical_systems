"""
Calculating neighbors of a given point and gradient vectors with the values associated to each of them.
"""

import csv
from pathlib import Path
import numpy as np

def neighbors(base:list, distance_between_points):
    """Return one forward coordinate neighbor, rounded to three decimals."""

    # Set the dimension
    dim = len(base)

    neighbor_points = []

    # Loop throug each dimension and create neighboring points
    for i in range(dim):
        perturbation = [0] * dim
        perturbation[i] = distance_between_points # perturb in the i-th dimension
        neighbor = list(np.round(base[j] + perturbation[j],3) for j in range(dim))
        neighbor_points.append(neighbor)

    return neighbor_points


def gradient_vector(values:list, points:list):
    """
	Calculate the gradient at a given point using forward differences.

	Input: values and points.
	Output: gradient vector assuming origin in (0,0,...,0)
	"""

    if len(values) < 2:
        raise ValueError("The 'values' list must contain at least two elements for gradient calculation.")

    # First, we separate the base point x and its value f(x)
    base_point = points[0].coordinates
    base_value = values[0]

    gradient_list = []

    # Compute the differences along the axes
    for i, value in enumerate(values[1:]):
        delta = (value - base_value) / (points[1][i][i] - base_point[i])
        gradient_list.append(delta)

    return gradient_list


def sensitivity_coefficient(data_vectors: dict, input_names, folder_path):
    """
    Given the gradient vectors, compute a numerical sensitivity coefficient based on the average of the absolute values of the gradient components.
    """
    if not data_vectors:
        print("No valid gradients; sensitivity coefficients were not calculated.")
        return
    dimension_sums = None
    num_points = len(data_vectors)
    file_path = Path(folder_path) / 'sensitivity_coefficients.csv'
    
    for gradient_vector in data_vectors.values():
        if dimension_sums is None:
            dimension_sums = [0] * len(gradient_vector)
        
        for i, gradient_component in enumerate(gradient_vector):
            dimension_sums[i] += abs(gradient_component)
    
    averages = [sum_val / num_points for sum_val in dimension_sums]
    
    file_exists = file_path.exists() and file_path.stat().st_size > 0
    with file_path.open('a', newline='') as file:
        writer = csv.writer(file)
        if not file_exists:
            writer.writerow(['Dimension', 'Sensitivity Coefficient'])
        for i, name in enumerate(input_names):
            writer.writerow([name, averages[i]])
