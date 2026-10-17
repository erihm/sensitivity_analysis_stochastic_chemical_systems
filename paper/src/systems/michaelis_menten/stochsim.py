""" Simulation-related functions """

import mod.stochsim as stoch
from systems.michaelis_menten.grammar import *
from systems.michaelis_menten.parameters import initial_state
 
def run_rr_sim(point:list):#,graphDatabase=inputGraphs):
	"""
	Function to run the stochastic simulation.

	Input: list of reaction rates values.
	Output: an instance of Simulator.
	"""
 
	def reactionRate(e):
		if binding in e.rules:
			return point[0], True
		if unbinding in e.rules:
			return point[1], True
		if catalysis in e.rules:
			return point[2], True
		else:
			assert False
 
	sim = stoch.Simulator(
		graphDatabase=inputGraphs,
		expandNetwork=stoch.ExpandByStrategy(
					inputRules
				),
		initialState=initial_state,
		draw=stoch.DrawMassAction(
			reactionRate=reactionRate
   			#outputRate=lambda v: (0.005, True) if v.graph == C else (0, True)
		))

	return sim
