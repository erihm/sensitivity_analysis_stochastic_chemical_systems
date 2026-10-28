""" Output measures to analyze """

from systems.michaelis_menten.stochsim import run_rr_sim
from systems.michaelis_menten.parameters import sim_length
import numpy as np


## Time to create all product

def output_measure_time_create_product(point):#, graphDatabase):

    sim = run_rr_sim(point)
    trace = sim.simulate(time=sim_length)
    iterations = len(trace)
    sim_time = trace.time
    value = time_create_product(trace)
    del sim, trace

    return value, iterations, sim_time  

def time_create_product(trace):
    state = trace.initialState
    
    if len(trace) == 0:
        return -1

    for e in trace:
        e.action.applyTo(state)
        for v in state.net.dg.vertices:
            # Historical completion target for the default 500 substrate molecules.
            if v.graph.name == "P" and state[v] == 500:
                return e.time
    else: return -1


## Time to consume all substrate

def output_measure_time_consume_substrate(point):#, graphDatabase):

    sim = run_rr_sim(point)
    trace = sim.simulate(time=sim_length)
    iterations = len(trace)
    sim_time = trace.time
    value = time_consume_substrate(trace)
    del sim, trace

    return value, iterations, sim_time  

def time_consume_substrate(trace):
    state = trace.initialState
    
    if len(trace) == 0:
        return -1

    for e in trace:
        e.action.applyTo(state)
        for v in state.net.dg.vertices:
            if v.graph.name == "S" and state[v] == 0:
                return e.time
    else: return -1


## Product yield

def output_measure_product_yield(point):#, graphDatabase):

    sim = run_rr_sim(point)
    trace = sim.simulate(time=sim_length)
    iterations = len(trace)
    sim_time = trace.time
    value = product_yield(trace)
    del sim, trace

    return value, iterations, sim_time  

def product_yield(trace):
    state = trace.initialState
    product_amount = 0

    for e in trace:
        e.action.applyTo(state)
        
    for v in state.net.dg.vertices:
        if v.graph.name == "P":
            product_amount += state[v]
            
    return product_amount


## Ratio product - substrate

def output_measure_ratio(point):#, graphDatabase):

    sim = run_rr_sim(point)
    trace = sim.simulate(time=sim_length)
    iterations = len(trace)
    sim_time = trace.time
    value = ratio_product_substrate(trace)
    del sim, trace

    return value, iterations, sim_time  

def ratio_product_substrate(trace):
    state = trace.initialState
    product_amount = 0
    substrate_amount = 0
    
    for e in trace:
        e.action.applyTo(state)
        
    for v in state.net.dg.vertices:
        if v.graph.name == "P":
            product_amount += state[v]
        if v.graph.name == "S":
            substrate_amount += state[v]
            
    if substrate_amount != 0:            
        return product_amount / substrate_amount
    else: 
        return -1


## Maximum amount of complex C (the historical name avg_C is retained)

def output_measure_avg_C(point):#, graphDatabase):

    sim = run_rr_sim(point)
    trace = sim.simulate(time=sim_length)
    iterations = len(trace)
    sim_time = trace.time
    value = avg_C(trace)
    del sim, trace

    return value, iterations, sim_time  

def avg_C(trace):
    """Return the maximum complex count; preserve the historical observable."""
    state = trace.initialState
    amount_C = []

    for e in trace:
        e.action.applyTo(state)
        
        for v in state.net.dg.vertices:
            if v.graph.name == "C":
                amount_C.append(state[v])
        
    if len(amount_C) == 0:
        return 0    
    else:
        return np.max(amount_C)
