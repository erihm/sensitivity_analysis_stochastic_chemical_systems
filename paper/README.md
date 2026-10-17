Sensitivity Analysis for stochastic systems in chemistry.

Chemical dynamics are often governed by random processes. Our approach is based on gradient estimation via finite differences, averaging simulation outcomes, and analyzing variability under intrinsic noise. We characterize gradient uncertainty as an angular range within which all plausible gradient directions are expected to lie. This uncertainty measure adaptively guides the number of simulations performed for each nominal-perturbation pair of points in order to minimize unnecessary computations while maintaining robustness. 

To run experiments, go to src folder and do:

nice python3 -m systems.system_folder_name.main number_points observable sampling_choice

For example:

nice python3 -m systems.formose_cycle.main 8 size_dg simplex