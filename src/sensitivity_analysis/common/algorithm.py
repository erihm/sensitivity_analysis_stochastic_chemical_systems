""" Main logic for the repeated stochastic simulations """

import os
import time
from multiprocessing import Pool
import numpy as np
import matplotlib.pyplot as plt
from sensitivity_analysis.common.utils import *

confidence_level = 0.95
simulation_time_limit = 300
initial_vertical_simulation = 50 # initial_vertical_simulation

def subtract_greatest(num1, num2):
    if num1 > num2:
        return num1-num2
    elif num1 < num2:
        return num2-num1
    else:
        print("CHECK")
        return num1-num2

def vertical_simulation(suggested_angle, point, neighbor, output_measure, h, list_values_nominal_point, histo_path=None, histograms:bool=False): #, graphDatabase, histograms:bool=False):
    """
	Calculates vertical simulations.

	Input: point with reaction rates values.
	Output: average time to objective, average amount of molecules, # iterations, margin of error, # vertical simulations
	"""  
              
    current_sim_size = initial_vertical_simulation
    start_time = time.time() 
    check = False
    
    list_values = [] + list_values_nominal_point
    avg_iterations = []
    avg_sim_time = []
    
    list_values_neighbor = []
        
    while True:
        
        while not check:
            # Generate simulation data for the current group
            simulation_data = [point] * current_sim_size
            simulation_data_neighbor = [neighbor] * current_sim_size
           
            print("Simulating...")
            with Pool(20) as pool:
                results = pool.map(output_measure, simulation_data)
            print("Simulating neighbor...")
            with Pool(20) as pool:
                results_neighbor = pool.map(output_measure, simulation_data_neighbor)
                
            # Process the simulation results
            print("Collecting neighbor results...")
            for r in results_neighbor:
                value, iterations, sim_time = r
                if np.isnan(value) or value == -1:
                    print("Didn't converge")
                    return -1, -1, np.mean(avg_sim_time), np.mean(avg_iterations), -1, current_sim_size, [-1], -500, -500
                list_values_neighbor.append(value)
                
            print("Collecting results...")
            for r in results:
                value, iterations, sim_time = r
                avg_iterations.append(iterations)
                avg_sim_time.append(sim_time)
                if np.isnan(value) or value == -1:
                    print("Didn't converge")
                    return -1, -1, np.mean(avg_sim_time), np.mean(avg_iterations), -1, current_sim_size, [-1], -500, -500
                list_values.append(value)
            else:                    
                check = True  
                print("Check to True")    
        
        if np.mean(list_values) == 0 or np.mean(list_values_neighbor) == 0:
            print("Something's wrong")
            return -1, -1, np.mean(avg_sim_time), np.mean(avg_iterations), -1, current_sim_size, [-1], -500, -500
        
        mean_nominal = np.mean(list_values)
        mean_neighbor = np.mean(list_values_neighbor)
        moe = margin_of_error(list_values, confidence_level)
        moe_neighbor = margin_of_error(list_values_neighbor, confidence_level)
        
        ref1 = mean_neighbor + moe + moe_neighbor
        ref2 = mean_neighbor - moe - moe_neighbor
                
        case = 0
        
        # First case
        if ref1 > mean_nominal and ref2 > mean_nominal:
            print("We are in case 1")
            one_extreme_angle = np.degrees(np.arctan((ref1 - mean_nominal)/h))
            another_extreme_angle = np.degrees(np.arctan((ref2 - mean_nominal)/h))
            
            angle_uncertainty = subtract_greatest(one_extreme_angle,another_extreme_angle)
            case = 1
            
        # Second case    
        elif ref1 < mean_nominal and ref2 < mean_nominal:
            print("We are in case 2")
            one_extreme_angle = np.degrees(np.arctan((mean_nominal - ref2)/h))
            another_extreme_angle = np.degrees(np.arctan((mean_nominal - ref1)/h))
            
            angle_uncertainty = subtract_greatest(one_extreme_angle,another_extreme_angle)
            case = 2
        
        # Third case    
        elif ref1 > mean_nominal and ref2 < mean_nominal:
            print("We are in case 3")
            one_extreme_angle = np.degrees(np.arctan((ref1 - mean_nominal)/h))
            another_extreme_angle = np.degrees(np.arctan((mean_nominal - ref2)/h))
                
            angle_uncertainty = one_extreme_angle + another_extreme_angle
            case = 3
            
        # Fourth case
        elif ref1 == ref2:   
            one_extreme_angle = 0
            another_extreme_angle = 0
            angle_uncertainty = 0
            case = 4
            
        else:
            print("CASE NOT INCLUDED")
            break
            
        print("Mean nominal", mean_nominal, "Mean neighbor", mean_neighbor, "MoE nominal", moe, "Moe neighbor", moe_neighbor)
        print("Ref1", ref1, "Ref2", ref2)
        print("One extreme angle", one_extreme_angle, "Another extreme angle", another_extreme_angle)
        print("Angle uncertainty", angle_uncertainty)
                
        print(len(list_values) == len(list_values_neighbor))        
                
        if len(list_values) == 50:
            moe_nominal_50 = moe
            moe_neighbor_50 = moe_neighbor

        if (angle_uncertainty > suggested_angle):
            # If there is no more time, we return what we have so far
            if time.time() - start_time >= simulation_time_limit:
                print("OUT OF TIME!")
                
                append_row_to_csv(histo_path, point, len(list_values), np.mean(list_values), np.std(list_values), moe, neighbor, len(list_values_neighbor), np.mean(list_values_neighbor), np.std(list_values_neighbor), moe_neighbor, angle_uncertainty, suggested_angle, case, total_sim_time = time.time() - start_time)
                
                if histograms: 
                    plt.hist(list_values, bins='auto', edgecolor='black')
                    plt.title(f'Histogram for point {point}, avg={round(np.mean(list_values),2)}, moe={round(moe,2)}')
                    plt.xlabel('Values')
                    plt.ylabel('Frequency')
                    plt.grid(True)

                    file_name = f'no_angle_u_{point}.png'
                    json_file_path = os.path.join(histo_path, file_name)
                    plt.savefig(json_file_path)
                    plt.close()   
                
                return np.mean(list_values), np.mean(list_values_neighbor), np.mean(avg_sim_time), np.mean(avg_iterations), moe, len(list_values), list_values, moe_nominal_50, moe_neighbor_50
            else:
                # Increase number of vertical simulations
                # current_sim_size += 10
                print(f"Vertical sim rn: {len(list_values)}")
                check = False
                print("Check to False")
                print("Time by now: ", time.time() - start_time)
        
        else:
            print("ALL GOOD")
            
            append_row_to_csv(histo_path, point, len(list_values), np.mean(list_values), np.std(list_values), moe, neighbor, len(list_values_neighbor), np.mean(list_values_neighbor), np.std(list_values_neighbor), moe_neighbor, angle_uncertainty, suggested_angle, case, total_sim_time = time.time() - start_time)
            
            if histograms: 
                            
                plt.hist(list_values, bins='auto', edgecolor='black')
                plt.title(f'Histogram for point {point}, avg={round(np.mean(list_values),2)}, moe={round(moe,2)}')
                plt.xlabel('Values')
                plt.ylabel('Frequency')
                plt.grid(True)
                
                file_name = f'good_angle_u_{point}.png'
                json_file_path = os.path.join(histo_path, file_name)
                plt.savefig(json_file_path)
                plt.close()  
            return np.mean(list_values), np.mean(list_values_neighbor), np.mean(avg_sim_time), np.mean(avg_iterations), moe, len(list_values), list_values, moe_nominal_50, moe_neighbor_50
 
