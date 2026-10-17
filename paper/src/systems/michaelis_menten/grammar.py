from mod import *

# Substrate
S = smiles("[S]", name="S", allowAbstract=True)
# Enzyme
E = smiles("[E]", name="E", allowAbstract=True)
# Catalysis
P = smiles("[P]", name="P", allowAbstract=True)
# Represents the complex of substrate and enzyme bound together
C = smiles("[C]", name="C", allowAbstract=True)

path = "systems/michaelis_menten/rules/"

binding = ruleGML(path + "binding.gml")
unbinding = ruleGML(path + "unbinding.gml")
catalysis = ruleGML(path + "catalysis.gml")
