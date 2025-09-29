""" Functions for sampling points from input space """

import numpy as np
from itertools import combinations

def generate_simplex_points(num_dims, samples_per_dim, lower_limit=0, upper_limit=100, filter_points=False):
    """
    Generates lattice points on an n-simplex and returns them as a list.
    
    Parameters:
    - num_dims: Number of dimensions of the simplex.
    - samples_per_dim: Number of sample points per dimension.
    - lower_limit: The lower limit of the simplex values.
    - upper_limit: The upper limit of the simplex values.
    - filter_points: If True, filters out points where any coordinate is not positive.
    """
    max_ = samples_per_dim + num_dims - 1
    points = []
    scaling_factor = (upper_limit - lower_limit) / (samples_per_dim - 1)
    
    for c in combinations(range(max_), num_dims):
        c = list(c)
        point = [(y - x - 1) * scaling_factor + lower_limit
                 for x, y in zip([-1] + c, c + [max_])]
        if not filter_points or (filter_points and all(coord > 0 for coord in point)):
            points.append(point)
    
    distance_between_points = scaling_factor
    return points, distance_between_points

# def generate_simplex_points(num_dims, samples_per_dim, filter_points=False):
#     """
#     Generates lattice points on an n-simplex and returns them as a list.
#     """
#     max_ = samples_per_dim + num_dims - 1
#     points = []
#     for c in combinations(range(max_), num_dims):
#         c = list(c)
#         point = [(y - x - 1) / (samples_per_dim - 1) * 100
#                  for x, y in zip([-1] + c, c + [max_])]
#         if not filter_points or (filter_points and all(coord > 0 for coord in point)):
#             points.append(point)
        
#     distance_between_points = 1 / (samples_per_dim - 1)
    
#     return points, distance_between_points

def generate_grid_points(n_dims, lower_bound, upper_bound, num_points_per_dim):

    # Generate 1D grid points for each dimension
    if isinstance(lower_bound, (int, float)):
        lower_bound = np.full(n_dims, lower_bound)
    if isinstance(upper_bound, (int, float)):
        upper_bound = np.full(n_dims, upper_bound)

    distance_between_points = (upper_bound - lower_bound) / (num_points_per_dim - 1)

    # Generate n-dimensional grid points using meshgrid
    grid_points = np.meshgrid(*[np.linspace(lower_bound[i], upper_bound[i], num_points_per_dim) for i in range(n_dims)])
    grid_points = np.vstack([x.flatten() for x in grid_points]).T

    return grid_points, distance_between_points[0]#/100
