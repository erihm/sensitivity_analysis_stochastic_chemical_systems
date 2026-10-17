from systems.formose_cycle.grammar import *

# Notice more user input parameters in output_measures.py and in /sensitivity_analysis/common/algorithm

from systems.michaelis_menten.grammar import *
import numpy as np

# Notice more user input parameters in output_measures.py and in /sensitivity_analysis/common/algorithm

# Input dimensions
dim = 3

# Just decimal digits
decimal_digits = 3

# Initial concentrations
initial_state = {formaldehyde: 500, glycolaldehyde: 50}

# For plotting
input_names = {
	"Aldol-add-forward": 0,
	"Aldol-add-backwards": 1,
	"Keto-enol": 2
}

# Define input space limits
ip_lower_limit = 0
ip_upper_limit = 1

# Distance to neighbors (h)
h = 0.5

# Margin of Error
suggested_angle = 5

# Name for experiment folder
folder_name = "formose_cycle"
