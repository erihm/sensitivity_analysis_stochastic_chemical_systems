from mod import *
import mod.stochsim as stoch

formaldehyde = smiles("C=O", "Formaldehyde")
glycolaldehyde = smiles("OCC=O", "Glycolaldehyde")
water = smiles("O", name="water")

path = "rules/"
ketoEnol_F = ruleGML(path + "keto_enol_forward.gml")
ketoEnol_B = ruleGML(path + "keto_enol_backward.gml")
aldolAdd_F = ruleGML(path + "aldol_addition_forward.gml")
aldolAdd_B = ruleGML(path + "aldol_addition_backward.gml")
 
point = [0,0,1]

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
		graphDatabase=inputGraphs, # graphs that will be passed to DG
		expandNetwork=stoch.ExpandByStrategy(
			rightPredicate[lambda d: all(g.vLabelCount("C") <= 8 for g in d.right)](
				inputRules
			)
		),
		initialState={formaldehyde: 500, glycolaldehyde: 50},
		draw=stoch.DrawMassAction(reactionRate=reactionRate
                            # outputRate=(0, True)
                            )
	)

trace = sim.simulate(time=20)
print("Printing")

p = GraphPrinter()
p.setReactionDefault()
for r in inputRules:
	r.print(p)

trace.print() 

# p = DGPrinter()
# p.withRuleName = True

# dg = sim._dg
# del sim
# dg.print(p)
