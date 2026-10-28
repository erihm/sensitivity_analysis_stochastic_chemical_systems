from mod import smiles, ruleGML
from pathlib import Path

# Substrate
S = smiles("[S]", name="S", allowAbstract=True)
# Enzyme
E = smiles("[E]", name="E", allowAbstract=True)
# Catalysis
P = smiles("[P]", name="P", allowAbstract=True)
# Represents the complex of substrate and enzyme bound together
C = smiles("[C]", name="C", allowAbstract=True)

rules_path = Path(__file__).resolve().parent / "rules"

binding = ruleGML(str(rules_path / "binding.gml"))
unbinding = ruleGML(str(rules_path / "unbinding.gml"))
catalysis = ruleGML(str(rules_path / "catalysis.gml"))
