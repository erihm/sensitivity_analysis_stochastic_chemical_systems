from systems.michaelis_menten.grammar import *
import numpy as np

# Notice more user input parameters in output_measures.py and in /sensitivity_analysis/common/algorithm

# Input dimensions
dim = 3

# Just decimal digits
decimal_digits = 3

# Initial concentrations
initial_state = {S: 500, E: 10}

# For plotting
input_names = {
	"binding": 0,
	"unbinding": 1,
	"catalysis": 2
}

# Define input space limits
ip_lower_limit = 0
ip_upper_limit = 1

# Distance to neighbors (h)
h = 0.5

# Name for experiment folder
folder_name = "michaelis_menten"

# Sampling precision and computational budget
suggested_angle = 5  # Angular width in degrees
batch_size = 50
max_batches = 10
workers = 1
