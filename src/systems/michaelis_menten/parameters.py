"""Settings for the Michaelis–Menten experiment."""

from systems.michaelis_menten.grammar import S, E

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

# Neighbor displacement as a fraction of the sampling-grid spacing
h = 0.5

# Horizon of each stochastic simulation, in model time units
sim_length = 1000

# Name for experiment folder
folder_name = "michaelis_menten"

# Sampling precision and computational budget
suggested_angle = 5  # Angular width in degrees
confidence_level = 0.95
batch_size = 50
max_batches = 10
time_limit = 300  # Wall-clock seconds per nominal point and its neighbors
workers = 1
histograms = False
