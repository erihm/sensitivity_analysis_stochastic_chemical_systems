import sys
import os
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '../../..')))
from systems.formose_cycle.parameters import *
from systems.formose_cycle.grammar import *
from systems.formose_cycle.output_measures import *
from systems.formose_cycle.utils import save_to_json
from sensitivity_analysis.common.sampling import *
from sensitivity_analysis.common.utils import *
from sensitivity_analysis.common.gradient import *
from sensitivity_analysis.common.algorithm import *
from sensitivity_analysis.common.plotting import vector_field_2d

if __name__ == "__main__":
    
    # Number of points to sample approximately
	n_points = int(sys.argv[1])
 
	# Measure
	measure = str(sys.argv[2])
 
	# Sampling mode 
	sampling_method = str(sys.argv[3])
    
    # Create folder for results of experiments
	histo_path = folder_results(experiment=folder_name, measure=measure, sampling_method=sampling_method)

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
	if measure == "c_c_mol":
		output_measure = output_measure_cycle_closing_molecules
  
	elif measure == "formaldehyde_count":
		output_measure = output_measure_formaldehyde
  
	elif measure == "glycolaldehyde_count":
		output_measure = output_measure_glycolaldehyde
  
	elif measure == "size_dg":
		output_measure = output_measure_size_dg
  
	elif measure == "count_pentoses":
		output_measure = output_measure_count_pentoses
  
	elif measure == "count_pattern":
		output_measure = output_measure_pattern
 
	else: print("Wrong measure")
 
  
	########## HERE STARTS THE MAIN WORKFLOW ##########
  
  
	# To store all the information
	data_complete = []
	# To store only the gradient vectors
	data_vectors = {}
 	# To store the sample points
	samples = []
	# To store angle uncertainties
	moe_uncertainty_regions = {}
 
	# For each sampled point, we run the vertical simulations and store the results
	for i, coord in enumerate(sampled_points):

		# Instantiate to save all the information related to this point
		P_instance = Point(coordinates=coord.tolist())
		P_instance.id = i
  
		moe_uncertainty_regions[tuple(P_instance.coordinates)] = [0]
		avg_moe_nominal = []
    
		neighbor_points = neighbors(P_instance.coordinates, distance_between_points=h*distance_between_points)

		list_values_nominal_point = []
	
		neighbor_values = []

		c = 1
		for neighbor in neighbor_points:
			value, value_neighbor, simulation_time, iterations, moe, v_simulations, list_values, moe_nominal_50, moe_neighbor_50 = vertical_simulation(suggested_angle, coord, neighbor, output_measure, h, list_values_nominal_point, histo_path=histo_path)
			#list_values_nominal_point += list_values
			neighbor_values.append(value_neighbor)
			avg_moe_nominal.append(moe_nominal_50)
			moe_uncertainty_regions[tuple(neighbor)] = [moe_neighbor_50,c]
			c+= 1
   
		moe_uncertainty_regions[tuple(P_instance.coordinates)] = [np.mean(avg_moe_nominal),0] 
		values = []
		values.append(value)
		values += neighbor_values
		print("OUTPUT VALUES", values)
  
		P_instance.objective_value = value
		P_instance.simulation_time = simulation_time
		P_instance.iterations_per_simulation = iterations
		P_instance.margin_of_error = moe
		P_instance.vertical_simulations = v_simulations

		# Save
		samples.append(P_instance)
  
		# Initiate data to plot
		data_vectors[tuple(coord)] = [0]*dim
  
		# Save points that didn't produce a valid result
		if value < 0:
			data_complete.append(P_instance)
			continue

		vector = gradient_vector(values, [P_instance]+[neighbor_points])
		P_instance.gradient_vector = vector
		P_instance.terminal_point_gradient_vector = [P_instance.coordinates[x] + vector[x] for x in range(len(vector))] 

		data_complete.append(P_instance)

		data_vectors[tuple(P_instance.coordinates)] = vector
  
	# Scaling the vectors 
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