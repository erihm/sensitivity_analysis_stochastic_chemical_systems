""" Simulation-related functions """

import mod.stochsim as stoch
from mod import rightPredicate
from systems.formose_cycle.grammar import (
	formaldehyde, glycolaldehyde, water,
	aldolAdd_F, aldolAdd_B, ketoEnol_F, ketoEnol_B,
)
from systems.formose_cycle.parameters import initial_state

def run_rr_sim(point):
	"""Build a simulator for the three reaction-rate parameters."""
 
	def reactionRate(e):
		if aldolAdd_F in e.rules:
			return point[0], True
		if aldolAdd_B in e.rules:
			return point[1], True
		if ketoEnol_F in e.rules:
			return point[2], True
		if ketoEnol_B in e.rules:
			return point[2], True
		else:
			assert False
 
	sim = stoch.Simulator(
		graphDatabase=[formaldehyde, glycolaldehyde, water], # graphs that will be passed to DG
		expandNetwork=stoch.ExpandByStrategy(
			rightPredicate[lambda d: all(g.vLabelCount("C") <= 8 for g in d.right)](
				[aldolAdd_F, aldolAdd_B, ketoEnol_F, ketoEnol_B]
			)
		),
		initialState=initial_state,
		draw=stoch.DrawMassAction(reactionRate=reactionRate)
	)

	return sim

