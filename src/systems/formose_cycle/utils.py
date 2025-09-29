import os
import json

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