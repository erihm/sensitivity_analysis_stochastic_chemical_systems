""" Simulation-related functions """

import mod.stochsim as stoch
from systems.michaelis_menten.grammar import S, E, P, C, binding, unbinding, catalysis
from systems.michaelis_menten.parameters import initial_state
 
def run_rr_sim(point):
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
		graphDatabase=[S, E, P, C],
		expandNetwork=stoch.ExpandByStrategy(
					[binding, unbinding, catalysis]
				),
		initialState=initial_state,
		draw=stoch.DrawMassAction(
			reactionRate=reactionRate
		))

	return sim
