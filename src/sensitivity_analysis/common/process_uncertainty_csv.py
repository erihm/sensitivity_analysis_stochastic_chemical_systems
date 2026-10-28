import pandas as pd

def process_uncertainty_csv(input_csv_path, output_csv_path="processed_points.csv"):
    """
    Reads the simulation csv and produces a file containing:
    - Point x
    - dim (0, 1, 2 depending on row index within each Point x group)
    - Angle Uncertainty
    """

    # Read csv
    df = pd.read_csv(input_csv_path)

    # Group by Point x and enumerate rows within each group
    df["dim"] = df.groupby("Point x").cumcount()

    # Keep only the required columns
    out = df[["Point x", "dim", "Angle Uncertainty"]].copy()

    # Write 
    out.to_csv(output_csv_path, index=False)

    return out

if __name__ == "__main__":
    process_uncertainty_csv("statistical_data.csv")
