from mod import *
import mod.stochsim as stoch
import numpy as np
import time

# Substrate
S = smiles("[S]", name="S", allowAbstract=True)
# Enzyme
E = smiles("[E]", name="E", allowAbstract=True)
# Catalysis
P = smiles("[P]", name="P", allowAbstract=True)
# Represents the complex of substrate and enzyme bound together
C = smiles("[C]", name="C", allowAbstract=True)

binding = ruleGML("rules/binding.gml")
unbinding = ruleGML("rules/unbinding.gml")
catalysis = ruleGML("rules/catalysis.gml")

point = [0.5, 0.5, 0.5]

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
	initialState={S: 500, E: 10},
	draw=stoch.DrawMassAction( # inputRate=lambda v: (5, True) if v.graph == P else (0, True),
			reactionRate=reactionRate)
   			#outputRate=lambda v: (0.005, True) if v.graph == C else (0, True))
			# outputRate=(5.0, True))
	)

trace = sim.simulate(time=200)

styles = {
  S: "Cerulean",  
  E: "Orange,solid",
  C: "LimeGreen,solid",  
  P: "Orchid,solid"
}
p = causality.EventTracePrinter()
p.pushVertexOptions(lambda v: styles[v.graph])
# p.pushOptions(lambda dg: "every axis plot/.append style={very thick}")
# p.pushVertexOptions(lambda dg: "every mark/.append style={solid}")
trace.print(p)


## construct derivation graph from simulation trace
# dg = DG()
# with dg.build() as b:
# 	for t in trace:
# 		if isinstance(t.action, causality.EdgeAction):
# 			b.addHyperEdge(t.action.edge)
# p = DGPrinter()
# p.withRuleName = True
# dg.print(p)