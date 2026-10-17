""" Simulation-related functions """

import mod.stochsim as stoch
from systems.formose_cycle.grammar import *
from systems.formose_cycle.parameters import initial_state
import time

# def setCallbacks(sim):
# 	start_time = time.time()

# 	def timeOut():
# 		return time.time() - start_time >= 10
# 	def onIterationBegin(time, i):
# 		if i % 1000 == 0:
# 			print("Iteration: {}, t={}".format(i, time))
# 	def onRecompute(i):
# 		print("Recompute:", i) 
# 	def onRecomputeAvoided(i):
# 		print("RecomputeAvoided:", i) 
# 	def onDeadlock(time, i, trace):
# 		print("Deadlock: {}, t={}".format(i, time))
# 	def onNewState(time, i, trace, e, tInc):
# 		# print("New state: {}, t={}, delta t={}".format(i, time, tInc))
# 		# print("  e={}".format(e))
# 		if timeOut():
# 			print(">>>")
# 			print(">>> STOCHASTIC SIM TIME OUT")
# 			print(time)
# 			print(">>>")
# 			return False
# 		return True

# 	# sim.onIterationBegin = onIterationBegin
# 	# sim.onRecompute = onRecompute
# 	# sim.onRecomputeAvoided = onRecomputeAvoided
# 	# sim.onDeadlock = onDeadlock
# 	sim.onNewState = onNewState
# 	sim.timeOut = timeOut
 
def run_rr_sim(point:list):#,graphDatabase=inputGraphs):
	"""
	Function to run the stochastic simulation.

	Input: list of reaction rates values.
	Output: an instance of Simulator.
	"""
	# form = int(point[0]*100)
	# drain = point[1]
 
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
		graphDatabase= inputGraphs, # graphs that will be passed to DG
		expandNetwork=stoch.ExpandByStrategy(
			rightPredicate[lambda d: all(g.vLabelCount("C") <= 8 for g in d.right)](
				inputRules
			)
		),
		initialState=initial_state,
		draw=stoch.DrawMassAction(reactionRate=reactionRate
                            # outputRate=(drain, True)
                            )
	)

	# setCallbacks(sim)

	return sim

