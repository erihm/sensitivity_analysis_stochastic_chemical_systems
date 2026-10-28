"""Small Michaelis–Menten sensitivity example."""
import argparse
import json
from pathlib import Path

from sensitivity_analysis.common.algorithm import sample_until_precise
from systems.michaelis_menten import output_measures, parameters


def main():
    parser = argparse.ArgumentParser(
        description="Run a small Michaelis–Menten sensitivity experiment."
    )
    parser.add_argument(
        "--time", type=float, default=1.0,
        help="Simulation horizon in model time units (default: 1).",
    )
    parser.add_argument(
        "--batch-size", type=int, default=50,
        help="Observations per sampling batch (default: 50).",
    )
    parser.add_argument(
        "--max-batches", type=int, default=10,
        help="Maximum sampling rounds, including the initial batch (default: 10).",
    )
    parser.add_argument(
        "--angle", type=float, default=5.0,
        help="Target angular width in degrees (default: 5).",
    )
    parser.add_argument(
        "--output", type=Path,
        help="Optional path for saving settings and results as JSON.",
    )
    args = parser.parse_args()

    if not 0 < args.time < float("inf"):
        parser.error("--time must be positive and finite.")
    if args.batch_size < 2:
        parser.error("--batch-size must be at least 2.")
    if args.max_batches < 1:
        parser.error("--max-batches must be at least 1.")
    if not 0 <= args.angle < float("inf"):
        parser.error("--angle must be non-negative and finite.")

    output_measures.sim_length = args.time

    point = [0.3, 0.3, 0.3]
    neighbors = [
        [0.4, 0.3, 0.3],
        [0.3, 0.4, 0.3],
        [0.3, 0.3, 0.4],
    ]
    names = ["binding", "unbinding", "catalysis"]

    result = sample_until_precise(
        point=point,
        neighbors=neighbors,
        output_measure=output_measures.output_measure_product_yield,
        suggested_angle=args.angle,
        batch_size=args.batch_size,
        max_batches=args.max_batches,
        workers=1,
        confidence_level=parameters.confidence_level,
        time_limit=parameters.time_limit,
    )

    if result["nominal_mean"] is None:
        print("Nominal mean: unavailable")
    else:
        print(f"Nominal mean: {result['nominal_mean']:.3f}")
    print(f"Nominal observations: {len(result['nominal_samples'])}")

    for i, name in enumerate(names):
        observations = len(result['neighbor_samples'][i])
        if result["valid"]:
            print(
                f"{name}: "
                f"gradient={result['gradient'][i]:.3f}, "
                f"angular width={result['angle_uncertainties'][i]:.2f}°, "
                f"observations={observations}"
            )
        else:
            print(f"{name}: estimate unavailable, observations={observations}")

    print(f"All directions within target: {result['target_met']}")
    print(f"Stop reason: {result['stop_reason']}")
    print(f"Wall-clock seconds: {result['total_sim_time']:.3f}")

    if args.output is not None:
        report = {
            "settings": {
                "system": "michaelis_menten",
                "observable": "product_count_at_horizon",
                "initial_molecule_counts": {
                    graph.name: count
                    for graph, count in parameters.initial_state.items()
                },
                "simulation_horizon": args.time,
                "point": point,
                "neighbors": neighbors,
                "parameter_names": names,
                "suggested_angle": args.angle,
                "batch_size": args.batch_size,
                "max_batches": args.max_batches,
                "workers": 1,
                "confidence_level": parameters.confidence_level,
                "time_limit": parameters.time_limit,
            },
            "results": {
                "nominal_mean": result["nominal_mean"],
                "neighbor_means": result["neighbor_means"],
                "gradient": result["gradient"],
                "angle_uncertainties": result["angle_uncertainties"],
                "target_met": result["target_met"],
                "valid": result["valid"],
                "stop_reason": result["stop_reason"],
                "margin_of_error": result["margin_of_error"],
                "neighbor_margins_of_error": result["neighbor_margins_of_error"],
                "moe_nominal_50": result["moe_nominal_50"],
                "moe_neighbor_50": result["moe_neighbor_50"],
                "simulation_time": result["simulation_time"],
                "iterations_per_simulation": result["iterations_per_simulation"],
                "total_sim_time": result["total_sim_time"],
                "nominal_observations": len(result["nominal_samples"]),
                "neighbor_observations": [
                    len(samples) for samples in result["neighbor_samples"]
                ],
            },
        }

        args.output.parent.mkdir(parents=True, exist_ok=True)
        with args.output.open("w") as file:
            json.dump(report, file, indent=2, allow_nan=False)
            file.write("\n")

        print(f"Results saved to {args.output}")

if __name__ == "__main__":
    main()
