""" Output measures to analyze """

from systems.formose_cycle.stochsim import run_rr_sim
from systems.formose_cycle.grammar import formaldehyde, glycolaldehyde
from systems.formose_cycle.parameters import duration
from mod import Graph, causality

def is_carbohydrate(molecule_graph):
	total_atoms = molecule_graph.numVertices
	C_atoms = molecule_graph.vLabelCount("C")
	O_atoms = molecule_graph.vLabelCount("O")
	H_atoms = molecule_graph.vLabelCount("H")
	
	if ((C_atoms+O_atoms+H_atoms) == total_atoms) and (C_atoms in [4,5,7]) and (O_atoms == C_atoms) and (H_atoms == 2*O_atoms): 
		return True
	else:
		return False


def amount_carbons(point):
    carbons_formaldehyde = point[0] * 1
    carbons_glycolaldehyde = point[1] * 2
    
    return carbons_formaldehyde + carbons_glycolaldehyde


## COUNTS OF PENTOSES

def output_measure_count_pentoses(point):#, graphDatabase):

    sim = run_rr_sim(point)
    trace = sim.simulate(time=duration)
    # dictionary_compounds = histogram_compounds(trace)
    iterations = len(trace)
    sim_time = trace.time
    value = count_pentoses(trace, duration)
    del sim, trace

    return value, iterations, sim_time# , dictionary_compounds

def count_pentoses(trace, duration):
    
    state = trace.initialState
    aux_num_pentoses = 0
    time_limit = 0.95*duration
  
    for e in trace:
        e.action.applyTo(state)
        
        if e.time <= time_limit:
            continue
        
        if isinstance(e.action, causality.EdgeAction):
            edge = e.action.edge
            for t in edge.targets:
                if is_carbohydrate(t.graph) and t.graph.vLabelCount("C") == 5:
                    aux_num_pentoses += 1

    return aux_num_pentoses



## SIZE OF DERIVATION GRAPH

def output_measure_size_dg(point):#, graphDatabase):

    sim = run_rr_sim(point)
    trace = sim.simulate(time=duration)
    # dictionary_compounds = histogram_compounds(trace)
    iterations = len(trace)
    sim_time = trace.time
    value = size_dg(trace)
    del sim, trace

    return value, iterations, sim_time# , dictionary_compounds

def size_dg(trace):
    
	state = trace.initialState
	aux_total_num_mol_unique = set()

	for v in state.getNonZeroPlaces():
		aux_total_num_mol_unique.add(v)
  
	for e in trace:
		e.action.applyTo(state)
  
		if isinstance(e.action, causality.EdgeAction):
			edge = e.action.edge
			for t in edge.targets:
				aux_total_num_mol_unique.add(t)
    
	return len(aux_total_num_mol_unique)


## COUNT PATTERNS

pattern = Graph.fromSMILES("[C][C]([C])([C])")

def output_measure_pattern(point):#, graphDatabase):
    sim = run_rr_sim(point)
    trace = sim.simulate(time=duration)
    iterations = len(trace)
    sim_time = trace.time
    value = amount_pattern(trace)
    del sim, trace
    
    return value, iterations, sim_time  

def amount_pattern(trace):
             
    state = trace.initialState

    for e in trace:
        e.action.applyTo(state)

    pattern_n = 0
    for v in state.net.dg.vertices:
        if pattern.monomorphism(v.graph) != 0:
            pattern_n += state[v]

    return pattern_n


## COUNT GLYCOLALDEHYDE

def output_measure_glycolaldehyde(point):#, graphDatabase):
    sim = run_rr_sim(point)
    trace = sim.simulate(time=duration)
    iterations = len(trace)
    sim_time = trace.time
    value = amount_glycolaldehyde(trace)
    del sim, trace
    
    return value, iterations, sim_time  

def amount_glycolaldehyde(trace):
    
    state = trace.initialState

    for e in trace:
        e.action.applyTo(state)

    glycolaldehyde_n = 0
    for v in state.net.dg.vertices:
        if glycolaldehyde.isomorphism(v.graph) != 0:
            glycolaldehyde_n += state[v]

    return glycolaldehyde_n


## COUNT FORMALDEHYDE

def output_measure_formaldehyde(point):#, graphDatabase):
    sim = run_rr_sim(point)
    trace = sim.simulate(time=duration)
    iterations = len(trace)
    sim_time = trace.time
    value = amount_formaldehyde(trace)
    del sim, trace
    
    return value, iterations, sim_time  

def amount_formaldehyde(trace):
    
    state = trace.initialState

    for e in trace:
        e.action.applyTo(state)

    formaldehyde_n = 0
    for v in state.net.dg.vertices:
        if formaldehyde.isomorphism(v.graph) != 0:
            formaldehyde_n += state[v]

    return formaldehyde_n #state[state.net.dg.findVertex(formaldehyde)]


## DETECTING FORMOSE CYCLE

cycle_closing_molecule = Graph.fromSMILES("OCC(O)C(O)C=O")

def output_measure_cycle_closing_molecules(point):#, graphDatabase):
    sim = run_rr_sim(point)
    trace = sim.simulate(time=duration)
    iterations = len(trace)
    sim_time = trace.time
    value = cycle_closing_molecules(trace)
    del sim, trace
    
    return value, iterations, sim_time  

def cycle_closing_molecules(trace):
    
    state = trace.initialState

    for e in trace:
        e.action.applyTo(state)

    num_cycle_closing_mol = 0
    for v in state.net.dg.vertices:
        if cycle_closing_molecule.monomorphism(v.graph) != 0:
            num_cycle_closing_mol += state[v]

    return num_cycle_closing_mol
