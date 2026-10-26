"""Small Michaelis–Menten sensitivity example."""

from time import perf_counter

from sensitivity_analysis.common.algorithm import sample_until_precise
from systems.michaelis_menten import output_measures


def main():
    output_measures.sim_length = 1.0

    point = [0.3, 0.3, 0.3]
    neighbors = [
        [0.4, 0.3, 0.3],
        [0.3, 0.4, 0.3],
        [0.3, 0.3, 0.4],
    ]
    names = ["binding", "unbinding", "catalysis"]

    start = perf_counter()
    result = sample_until_precise(
        point=point,
        neighbors=neighbors,
        output_measure=output_measures.output_measure_product_yield,
        suggested_angle=5.0,
        batch_size=50,
        max_batches=10,
        workers=1,
    )

    print(f"Nominal mean: {result['nominal_mean']:.3f}")
    print(f"Nominal observations: {len(result['nominal_samples'])}")

    for i, name in enumerate(names):
        print(
            f"{name}: "
            f"gradient={result['gradient'][i]:.3f}, "
            f"angular width={result['angle_uncertainties'][i]:.2f}°, "
            f"observations={len(result['neighbor_samples'][i])}"
        )

    print(f"All directions within target: {result['target_met']}")
    print(f"Wall-clock seconds: {perf_counter() - start:.3f}")


if __name__ == "__main__":
    main()