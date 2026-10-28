from mod import smiles, ruleGML
from pathlib import Path

formaldehyde = smiles("C=O", "Formaldehyde")
glycolaldehyde = smiles("OCC=O", "Glycolaldehyde")
water = smiles("O", name="water")

rules_path = Path(__file__).resolve().parent / "rules"

aldolAdd_F = ruleGML(str(rules_path / "aldol_addition_forward.gml"))
aldolAdd_B = ruleGML(str(rules_path / "aldol_addition_backward.gml"))
ketoEnol_F = ruleGML(str(rules_path / "keto_enol_forward.gml"))
ketoEnol_B = ruleGML(str(rules_path / "keto_enol_backward.gml"))
