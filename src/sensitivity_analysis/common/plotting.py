import os
import json
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from datetime import datetime
import itertools
import numpy as np
import ternary  

def grid_ternary_plots(data, histo_path, data_complete, input_names):
    values_dict = {}
    # Retrieve the values for the heat map
    for d in data.keys():
        for p in data_complete:
            if d == tuple(p.coordinates):
                values_dict[d] = p.objective_value

    min_positive_value = min((value for value in values_dict.values() if value > 0), default=0)
    max_value = max(values_dict.values())

    folder_path = histo_path
    file_name = "ternary_plot.png"
    file_path = os.path.join(folder_path, file_name)
    
    scale = sum(next(iter(data.keys())))

    # Create figure and ternary plot
    fig, ax = plt.subplots(figsize=(10.8, 4.8))
    ax = ternary.TernaryAxesSubplot(scale=1, ax=ax)
    ax.set_title("Ternary Plot")

    # Set axis labels using input_names dictionary
    ax.left_axis_label(list(input_names.keys())[0], offset=0.16)
    ax.right_axis_label(list(input_names.keys())[1], offset=0.16)
    ax.bottom_axis_label(list(input_names.keys())[2], offset=0.04)

    # Define a colormap
    cmap = plt.cm.viridis

    # Normalize the values to fit within the colormap range
    norm = plt.Normalize(vmin=min_positive_value, vmax=max_value)
    for key in data:
        origin = key
        destination = [k + d for k, d in zip(key, data[key])]
        value = values_dict[key]
        if value < 0:
            ax.scatter([origin], marker='x', color='k', s=10)
        else:
            ax.scatter([origin], marker='o', color=cmap(norm(value)), s=10)
            ax.line(origin, destination, color=cmap(norm(value)), lw=1)

    cb = plt.colorbar(plt.cm.ScalarMappable(norm=plt.Normalize(vmin=min_positive_value, vmax=max_value), cmap=cmap), ax=ax.ax)
    cb.set_label('Values')

    plt.savefig(file_path, bbox_inches='tight')

    plt.close(fig)  # Close the figure to free up memory

# def vector_field_2d(data, histo_path, data_complete, input_names):
#     values_dict = {}
#     for d in data.keys():
#         for p in data_complete:
#             if d == tuple(p.coordinates):
#                 values_dict[d] = p.objective_value

#     min_positive_value = min((value for value in values_dict.values() if value > 0), default=0)
#     max_value = max(values_dict.values())

#     folder_path = histo_path
#     file_name_vectors = "scaled_vectors.json"
#     file_path_vectors = os.path.join(folder_path, file_name_vectors)
    
#     axis_upper_limit = float('-inf')
#     axis_lower_limit = float('inf')

#     for key, value in data.items():
#         axis_upper_limit = max(axis_upper_limit, max(abs(i + j) for i, j in zip(key, value))) 
#         axis_lower_limit = min(axis_lower_limit, min((i + j) for i, j in zip(key, value))) 
        
#     axis_upper_limit += 10
#     axis_lower_limit -= 10

#     with open(file_path_vectors, 'w') as f:
#         string_keys_data = {str(key): value for key, value in data.items()}
#         json.dump(string_keys_data, f, indent=4)

#     num_dimensions = len(list(data.keys())[0])
#     num_plots = num_dimensions * (num_dimensions - 1) // 2

#     # Create a figure with GridSpec
#     fig = plt.figure(figsize=(15, 5))
#     gs = GridSpec(2, num_plots, height_ratios=[1, 0.05], hspace=0.5)  # Two rows, colorbar row and plot row

#     # Create subplots
#     axes = [fig.add_subplot(gs[0, i]) for i in range(num_plots)]
#     cbar_axes = [fig.add_subplot(gs[1, i]) for i in range(num_plots)]

#     axis_pairs = list(itertools.combinations(range(num_dimensions), 2))

#     for idx, (i, j) in enumerate(axis_pairs):
#         ax = axes[idx]
#         cbar_ax = cbar_axes[idx]
#         label1 = list(input_names.keys())[i]
#         label2 = list(input_names.keys())[j]

#         ax.set_title(f'{label1} vs. {label2}', pad=20)
#         ax.set_aspect('equal')
#         ax.set_xlabel(label1)
#         ax.set_ylabel(label2)
#         ax.set_xlim([axis_lower_limit, axis_upper_limit])
#         ax.set_ylim([axis_lower_limit, axis_upper_limit])

#         cmap = plt.cm.viridis
#         norm = plt.Normalize(vmin=min_positive_value, vmax=max_value)

#         for key in data:
#             origin = key
#             destination = data[key]
#             value = values_dict[key]
#             if value < 0:
#                 ax.scatter(origin[i], origin[j], c='k', marker='x', s=10)
#             else:
#                 ax.scatter(origin[i], origin[j], marker='o', s=10, color=cmap(norm(value)))
#                 ax.quiver(
#                     origin[i],
#                     origin[j],
#                     destination[i],
#                     destination[j],
#                     color=cmap(norm(value)),
#                     angles='xy',
#                     scale_units='xy',
#                     scale=1,
#                 )

#         # Add colorbar
#         sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
#         cbar = fig.colorbar(sm, cax=cbar_ax, orientation='vertical')
#         cbar.set_label('Values')

#     # Adjust layout
#     plt.subplots_adjust(left=0.05, right=0.95, top=0.85, bottom=0.1)
    
#     now = datetime.now()
#     date_time_str = now.strftime("%Y%m%d_%H%M%S")
#     file_name = "2d_grid_vector_field_" + date_time_str + ".png"
#     file_path = os.path.join(folder_path, file_name)
#     plt.savefig(file_path, bbox_inches='tight')
#     # plt.show()


def vector_field_2d(data, histo_path, data_complete, input_names):
    values_dict = {}
    for d in data.keys():
        for p in data_complete:
            if d == tuple(p.coordinates):
                values_dict[d] = p.objective_value

    min_positive_value = min((value for value in values_dict.values() if value > 0), default=0)
    max_value = max(values_dict.values())

    folder_path = histo_path
    file_name_vectors = "scaled_vectors.json"
    file_path_vectors = os.path.join(folder_path, file_name_vectors)
    
    axis_upper_limit = float('-100')
    axis_lower_limit = float('100')
    
    for key, value in data.items():
    # Convert key and value to numpy arrays to handle multidimensional lists
        key_array = np.array(key)
        value_array = np.array(value)

        # Calculate the element-wise sum of key and value
        sum_array = key_array + value_array

        # Update axis_upper_limit
        axis_upper_limit = max(
            np.max(key_array),  # Maximum of the key elements
            axis_upper_limit,   # Current axis upper limit
            np.max(sum_array)   # Maximum of the element-wise sum
        )

        # Update axis_lower_limit
        axis_lower_limit = min(
            np.min(key_array),  # Minimum of the key elements
            axis_lower_limit,   # Current axis lower limit
            np.min(sum_array)   # Minimum of the element-wise sum
        )

    # for key, value in data.items():
    #     for i, j in zip(key, value):
    #         print(i+j)
    #     axis_upper_limit = max(max(i for i in key), max(axis_upper_limit, max((i + j) for i, j in zip(key, value)))) 
    #     axis_lower_limit = min(min(i for i in key), min(axis_lower_limit, min((i + j) for i, j in zip(key, value)))) 
        
    axis_upper_limit += 0.1 * axis_upper_limit
    axis_lower_limit -= 0.1 * axis_upper_limit

    with open(file_path_vectors, 'w') as f:
        string_keys_data = {str(key): value for key, value in data.items()}
        json.dump(string_keys_data, f, indent=4)

    num_dimensions = len(list(data.keys())[0])
    num_plots = num_dimensions * (num_dimensions - 1) // 2

    # Create a figure with GridSpec
    fig = plt.figure(figsize=(15, 5))
    gs = GridSpec(1, num_plots * 3, width_ratios=[1, 0.05, 0.15] * num_plots, wspace=0.4)  # Updated width ratios and wspace

    axes = []
    cbar_axes = []

    for i in range(num_plots):
        axes.append(fig.add_subplot(gs[0, 3*i]))  # Main plot
        cbar_axes.append(fig.add_subplot(gs[0, 3*i + 1]))  # Color bar

    axis_pairs = list(itertools.combinations(range(num_dimensions), 2))

    for idx, (i, j) in enumerate(axis_pairs):
        ax = axes[idx]
        cbar_ax = cbar_axes[idx]
        label1 = list(input_names.keys())[i]
        label2 = list(input_names.keys())[j]
        ax.set_title(f'{label1} vs. {label2}', pad=20)
        ax.set_aspect('equal')
        ax.set_xlabel(label1)
        ax.set_ylabel(label2)
        #ax.set_xlim([axis_lower_limit, axis_upper_limit])
        #ax.set_ylim([axis_lower_limit, axis_upper_limit])
        ax.set_xlim([0, 1])
        ax.set_ylim([0, 1])

        cmap = plt.cm.viridis
        norm = plt.Normalize(vmin=min_positive_value, vmax=max_value)

        for key in data:
            origin = key
            destination = data[key]
            value = values_dict[key]
            if value < 0:
                ax.scatter(origin[i], origin[j], c='k', marker='x', s=30)
            else:
                ax.scatter(origin[i], origin[j], marker='o', s=30, color=cmap(norm(value)))
                ax.quiver(
                    origin[i],
                    origin[j],
                    destination[i],
                    destination[j],
                    color=cmap(norm(value)),
                    angles='xy',
                    scale_units='xy',
                    scale=1,
                    width=0.013,
                    alpha=1#0.3
                )

        # Add colorbar
        sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
        cbar = fig.colorbar(sm, cax=cbar_ax, orientation='vertical')
        cbar.set_label('Values')

    # Adjust layout
    plt.subplots_adjust(left=0.05, right=0.95, top=0.85, bottom=0.1)
    
    now = datetime.now()
    date_time_str = now.strftime("%Y%m%d_%H%M%S")
    file_name = "2d_grid_vector_field_" + date_time_str + ".png"
    file_path = os.path.join(folder_path, file_name)
    plt.savefig(file_path, bbox_inches='tight')
    # plt.show()

# def vector_field_2d(data, histo_path, data_complete, input_names):
    
#     values_dict = {}
#     # Retrieve the values for the heat map
#     for d in data.keys():
#         for p in data_complete:
#             if d == tuple(p.coordinates):
#                 values_dict[d] = p.objective_value
                
#     min_positive_value = min((value for value in values_dict.values() if value > 0), default=0)
#     max_value = max(values_dict.values())

#     # To save the results
#     folder_path = histo_path
#     file_name_vectors = "scaled_vectors.json"
#     file_path_vectors = os.path.join(folder_path, file_name_vectors)
    
#     axis_limit = float('-inf')

#     for key, value in data.items():
#         axis_limit = max(axis_limit, max(abs(i + j) for i, j in zip(key, value))) 
        
#     axis_limit += 0.1
    
#     # Save scaled data to a file for later use
#     with open(file_path_vectors, 'w') as f:
#         string_keys_data = {str(key): value for key, value in data.items()}
#         json.dump(string_keys_data, f, indent=4)
        
#     # Get the number of dimensions
#     num_dimensions = len(list(data.values())[0])

#     # Generate vector field plots for all combinations of dimensions
#     combinations_2d = list(combinations(range(num_dimensions), 2))
#     num_combinations = len(combinations_2d)

#     # Determine the number of rows and columns for the subplot matrix
#     num_cols = int(np.ceil(np.sqrt(num_combinations)))
#     num_rows = int(np.ceil(num_combinations / num_cols))

#     # Create subplots with determined number of rows and columns
#     fig, axes = plt.subplots(num_rows, num_cols, figsize=(12, 8))
#     plt.subplots_adjust(wspace=0.5, hspace=0.5)

#     # Convert axes to 2D array when num_combinations > 1
#     if num_combinations > 1:
#         axes = axes.reshape((num_rows, num_cols))

#     for i, (dim1, dim2) in enumerate(combinations_2d):
#         row, col = divmod(i, num_cols)
#         ax = axes[row, col]
        
#         label1 = list(input_names.keys())[dim1]
#         label2 = list(input_names.keys())[dim2]

#         ax.set_title(f'{label1} vs. {label2}')
#         ax.set_aspect('equal')
#         ax.set_xlabel(label1)
#         ax.set_ylabel(label2)
#         ax.set_xlim([-30, axis_limit])
#         ax.set_ylim([-30, axis_limit])
        
#         # Define a colormap 
#         cmap = plt.cm.viridis
        
#         # Normalize the values to fit within the colormap range
#         norm = plt.Normalize(vmin=min_positive_value, vmax=max_value)
#         for key in data:
#             origin = key
#             destination = data[key]
#             value = values_dict[key]
#             if value < 0:
#                 ax.scatter(origin[dim1], origin[dim2], c='k', marker='x', s=10)
#             else:
#                 ax.scatter(origin[dim1], origin[dim2], marker='o', s=10, color=cmap(norm(value)))
#                 ax.quiver(
#                     origin[dim1],
#                     origin[dim2],
#                     destination[dim1],
#                     destination[dim2],
#                     color=cmap(norm(value)),
#                     angles='xy',
#                     scale_units='xy',
#                     scale=1,
#                     )
            
#         cb = plt.colorbar(plt.cm.ScalarMappable(norm=plt.Normalize(vmin=min_positive_value, vmax=max_value), cmap=cmap), ax=ax)
#         cb.set_label('Values')

#     now = datetime.now()
#     date_time_str = now.strftime("%Y%m%d_%H%M%S")
#     file_name = "2d_grid_vector_field_" + date_time_str + ".png"
#     file_path = os.path.join(folder_path, file_name)
#     plt.savefig(file_path, bbox_inches='tight')
    
