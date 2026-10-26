""" Utils """

from math import sqrt, pi
import scipy.stats as stats
import os
import shutil
import numpy as np
import csv
from datetime import datetime
import matplotlib.pyplot as plt
from collections import defaultdict

# Defining a class for the input points to store complete information
class Point:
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

    def __str__(self):
        return f"Input values {self.coordinates}"


# Function to suggest a margin of error per point and neighbor
def calculate_suggested_moe(mean_nominal, mean_neighbor, h, angle_precision):
    print(mean_nominal, mean_neighbor, h, angle_precision)
    suggested_moe = (1/2)*(1+((mean_neighbor-mean_nominal)/h)**2)*pi/180*angle_precision*h
    return suggested_moe

def suggested_moe_lower_limit(h, angle_precision):
    suggested_moe = (1/2)*(1)*pi/180*angle_precision*h
    return suggested_moe


# Margin of error function
def margin_of_error(data, confidence_level):
    """ 
    Calculate the margin of error for the current sample size
    """
    # 1. Find the critical valye. We will use a t-score since we don't know the population standard deviation.
    t_score = stats.t.ppf(1 - (1 - confidence_level) / 2, len(data) - 1)
    # 2. Calculate the standard deviation.
    sigma = np.std(data, ddof=1) # estimated standard deviation from the sample
    # 3. Divide by the square root of the number of samples
    margin_of_error = t_score * sigma / sqrt(len(data))
    
    return margin_of_error

# Relative margin of error
def relative_margin_of_error(data, confidence_level):
    """
    Calculate the relative margin of error for the current sample size
    """
    # Calculate the sample mean
    mean = np.mean(data)
    
    # Calculate the margin of error using the previously defined function
    moe = margin_of_error(data, confidence_level)
    
    # Calculate the relative margin of error
    relative_moe = (moe / mean) * 100
    
    return relative_moe

# Function to scale the vectors and represent nicely
def scale_vectors(data, max_length):    
    """
    Function to scale down the gradients.
    """
    
    factor = max(abs(val) for vector in data.values() for val in vector) / max_length

    scaled_vectors = {}
    for origin, destination in data.items():
        scaled_vector = [destination[i] / factor for i in range(len(destination))] # multiply by 100 due to python quiver built in function
        # scaled_vector = [destination[i] / factor * 100 for i in range(len(destination))] # multiply by 100 due to python quiver built in function
        scaled_vectors[origin] = scaled_vector

    return scaled_vectors

# Create folder for results
def folder_results(experiment, measure, sampling_method):
    current_working_dir = os.getcwd()  # Get the current working directory
    project_root = os.path.abspath(os.path.join(current_working_dir, os.pardir))  # Go one level up to the project root
    
    # Get the current date and time
    now = datetime.now()
    # Format the date and time
    date_time_str = now.strftime("%Y%m%d_%H%M%S")
    
    # Construct the new folder path with the current date and time
    folder_path = os.path.join(project_root, f"{experiment}_{measure}_{sampling_method}_{date_time_str}")
    
    if os.path.exists(folder_path):  # Check if the folder exists
        shutil.rmtree(folder_path)  # Remove the folder if it exists
    os.makedirs(folder_path)  # Create the new folder

    return folder_path  # Return the path to the created folder

# Function to store the statistics of each point
def append_row_to_csv(folder_path, x, num_simulations, avg_y, std_dev_y, moe_y, neighbor, sims_neighbor, avg_y_neighbor, std_dev_y_neighbor, moe_neighbor, angle_uncertainty, suggested_uncertainty, case, total_sim_time):
    """
    Appends a new row of data to a CSV file.

    Parameters:
        file_path (str): Path to the CSV file.
        x (float): Point x.
        num_simulations (int): Number of simulations.
        avg_y (float): Average Y value.
        std_dev_y (float): Standard deviation of Y.
        margin_error (float): Margin of error.
        suggested_moe (float): Suggested margin of error.
    """
    row = [x, num_simulations, avg_y, std_dev_y, moe_y, neighbor, sims_neighbor, avg_y_neighbor, std_dev_y_neighbor, moe_neighbor, angle_uncertainty, suggested_uncertainty, case, total_sim_time]
    
    file_path = folder_path + '/statistical_data.csv'
    
    # Check if file exists
    try:
        with open(file_path, 'r', newline='') as file:
            pass
        file_exists = True
    except FileNotFoundError:
        file_exists = False

    # Open file in append mode and write the row
    with open(file_path, 'a', newline='') as file:
        writer = csv.writer(file)
        if not file_exists:
            # Write header only if file does not exist
            writer.writerow(['Point x', 'Number of Simulations', 'Average Output Value', 'Standard Deviation Output', 'MoE', 'Neighbor', 'Sims Neighbor', 'Average Output Value Neighbor', 'Standard Deviation Output Neighbor', 'MoE Neighbor', 'Angle Uncertainty', 'Suggested Uncertainty', 'Case', 'Total Sim Time'])
        writer.writerow(row)
        
def average_and_plot_histogram(dictionaries, point, path):
    total_counts = defaultdict(int)
    all_keys = set()  # To collect all keys across dictionaries
    num_dictionaries = len(dictionaries)
    
    # Collect all unique keys from all dictionaries
    for dictionary in dictionaries:
        all_keys.update(dictionary.keys())
    
    # Sum up counts from all dictionaries, treating missing keys as 0
    for dictionary in dictionaries:
        for key in all_keys:
            total_counts[key] += dictionary.get(key, 0)  # If key is missing, count as 0
    
    # Compute the average for each key
    averaged_counts = {str(key): float(total) / num_dictionaries for key, total in total_counts.items()}
    
    # Create the folder if it doesn't exist
    folder_name = path + "/compounds_histograms"
    if not os.path.exists(folder_name):
        os.makedirs(folder_name)
    
    file_name = f"averaged_histogram_{point}.png"
    file_path = os.path.join(folder_name, file_name)
    
    # Save the averaged dictionary as a histogram in the specified folder
    plt.bar(averaged_counts.keys(), averaged_counts.values())
    plt.xlabel('Element')
    plt.ylabel('Average Count')
    plt.title(f'Average Count of Elements (Point: {point})')
    plt.xticks(rotation=45)
    
    # Save the plot with the modified filename
    plt.savefig(file_path)
    plt.close()  # Close the plot after saving to avoid display during execution

    print(f"Histogram saved to {file_path}")

    return averaged_counts