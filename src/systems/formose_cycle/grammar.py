from mod import *

formaldehyde = smiles("C=O", "Formaldehyde")
glycolaldehyde = smiles("OCC=O", "Glycolaldehyde")
water = smiles("O", name="water")

path = "systems/formose_cycle/rules/"
aldolAdd_F = ruleGML(path + "aldol_addition_forward.gml")
aldolAdd_B = ruleGML(path + "aldol_addition_backward.gml")
ketoEnol_F = ruleGML(path + "keto_enol_forward.gml")
ketoEnol_B = ruleGML(path + "keto_enol_backward.gml")
