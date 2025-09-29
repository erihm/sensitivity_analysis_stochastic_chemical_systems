import os
import json
import numpy as np

# Function to save information 
def save_to_json(data_complete, folder_path):
    
	# Data from the simulation
	instances_as_dicts = [instance.__dict__ for instance in data_complete]

	file_name = "data_complete.json"
	json_file_path = os.path.join(folder_path, file_name)

	# Create the folder if it doesn't exist
	if not os.path.exists(folder_path):
		os.makedirs(folder_path)

	# Save the combined data to a JSON file
	with open(json_file_path, 'w') as json_file:
		json.dump(instances_as_dicts, json_file, indent=4, default=lambda o: o.__dict__)

	print(f'Data saved successfully to {json_file_path}')
 
 
def max_consecutive_diff(points):
    # Convert the list of points to a NumPy array
    print(points)
    points = np.array(list(points))
    print(points)
    # Number of coordinates per point (inferred from the length of the first point)
    num_coords = points.shape[1]

    # Initialize a list to store the maximum differences for each coordinate
    max_diffs = np.zeros(num_coords)
    
    # Iterate over consecutive pairs of points
    for i in range(len(points) - 1):
        # Calculate the absolute differences for each coordinate between consecutive points
        diff = np.abs(points[i + 1] - points[i])
        
        # Update the maximum differences for each coordinate
        max_diffs = np.maximum(max_diffs, diff)
    
    # Find the maximum of the maximum differences across all coordinates
    max_of_max_diffs = np.max(max_diffs)
    
    return max_of_max_diffs