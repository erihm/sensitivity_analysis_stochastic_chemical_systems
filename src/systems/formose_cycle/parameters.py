"""Settings for the Formose experiment."""

from systems.formose_cycle.grammar import formaldehyde, glycolaldehyde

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

# Neighbor displacement as a fraction of the sampling-grid spacing
h = 0.5

# Horizon of each stochastic simulation, in model time units
duration = 20

# Sampling precision and computational budget
suggested_angle = 5  # Angular width in degrees
confidence_level = 0.95
batch_size = 50
max_batches = None  # Stop by precision or wall-clock time, as in the original
time_limit = 300  # Wall-clock seconds per nominal point and its neighbors
workers = 1
histograms = False

# Name for experiment folder
folder_name = "formose_cycle"
