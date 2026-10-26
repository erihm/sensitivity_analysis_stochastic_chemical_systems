import pytest

from sensitivity_analysis.common import algorithm


class SequentialPool:
    """Use the Pool interface, but run work in the current process."""

    def __init__(self, processes):
        pass

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_value, traceback):
        return False

    def map(self, function, inputs):
        return [function(item) for item in inputs]


def test_vertical_simulation_uses_actual_displacement(monkeypatch, tmp_path):
    monkeypatch.setattr(algorithm, "Pool", SequentialPool)

    def observable(point):
        return 2.0 * point[0], 1, 0.01

    original_calculation = algorithm.calculate_angle_uncertainty
    received_steps = []

    def record_step(**kwargs):
        received_steps.append(kwargs["step"])
        return original_calculation(**kwargs)

    monkeypatch.setattr(
        algorithm, "calculate_angle_uncertainty", record_step
    )

    result = algorithm.vertical_simulation(
        suggested_angle=5.0,
        point=[1.0],
        neighbor=[1.25],
        output_measure=observable,
        list_values_nominal_point=[],
        histo_path=str(tmp_path),
    )

    mean_nominal, mean_neighbor = result[:2]
    assert mean_nominal == pytest.approx(2.0)
    assert mean_neighbor == pytest.approx(2.5)
    assert received_steps == pytest.approx([0.25])

    import csv

    with (tmp_path / "statistical_data.csv").open(newline="") as file:
        row = next(csv.DictReader(file))

    assert float(row["Angle Uncertainty"]) == pytest.approx(0.0)
    
def test_simulate_batch_runs_requested_number_of_simulations():
    calls = []

    def observable(point):
        calls.append(list(point))
        return 2.0 * point[0], 1, 0.01

    values = algorithm.simulate_batch(
        point=[1.5],
        output_measure=observable,
        size=4,
    )

    assert values == pytest.approx([3.0, 3.0, 3.0, 3.0])
    assert calls == [[1.5]] * 4
    
def test_sample_neighborhood_shares_one_nominal_batch():
    calls = []

    def observable(point):
        calls.append(tuple(point))
        x, y, z = point
        return 2 * x + 3 * y - z, 1, 0.01

    point = [1.0, 1.0, 1.0]
    neighbors = [
        [1.5, 1.0, 1.0],
        [1.0, 1.5, 1.0],
        [1.0, 1.0, 1.5],
    ]

    nominal_samples, neighbor_samples = algorithm.sample_neighborhood(
        point, neighbors, observable, size=4
    )

    assert nominal_samples == pytest.approx([4.0] * 4)
    for samples, expected in zip(neighbor_samples, [5.0, 5.5, 3.5]):
        assert samples == pytest.approx([expected] * 4)

    assert calls.count(tuple(point)) == 4
    assert len(calls) == 16
    
def test_summarize_neighborhood_uses_shared_nominal_samples():
    summary = algorithm.summarize_neighborhood(
        point=[1.0, 1.0],
        neighbors=[[2.0, 1.0], [1.0, 2.0]],
        nominal_samples=[9.0, 11.0],
        neighbor_samples=[
            [11.0, 13.0],
            [13.0, 15.0],
        ],
    )

    assert summary["nominal_mean"] == pytest.approx(10.0)
    assert summary["neighbor_means"] == pytest.approx([12.0, 14.0])
    assert summary["gradient"] == pytest.approx([2.0, 4.0])

    # Both directions retain uncertainty from the sampled observations.
    assert all(
        0.0 < angle < 180.0
        for angle in summary["angle_uncertainties"]
    )
    
def test_adaptive_sampling_stops_when_initial_batch_is_precise():
    calls = []

    def observable(point):
        calls.append(tuple(point))
        return 2.0 * point[0], 1, 0.01

    result = algorithm.sample_until_precise(
        point=[1.0],
        neighbors=[[1.5]],
        output_measure=observable,
        batch_size=4,
        max_batches=3,
    )

    assert result["target_met"] is True
    assert result["gradient"] == pytest.approx([2.0])
    assert result["angle_uncertainties"] == pytest.approx([0.0])
    assert len(calls) == 8
    
def test_adaptive_sampling_stops_at_limit_when_target_is_unmet():
    calls = []

    def observable(point):
        calls.append(tuple(point))
        noise = -1.0 if len(calls) % 2 else 1.0
        return 2.0 * point[0] + noise, 1, 0.01

    result = algorithm.sample_until_precise(
        point=[1.0],
        neighbors=[[1.5]],
        output_measure=observable,
        suggested_angle=0.0,
        batch_size=4,
        max_batches=3,
    )

    assert result["target_met"] is False
    assert result["gradient"] == pytest.approx([2.0])
    assert result["angle_uncertainties"][0] > 0.0

    assert len(result["nominal_samples"]) == 12
    assert len(result["neighbor_samples"][0]) == 12
    assert len(calls) == 24
    
def test_adaptive_sampling_refines_only_uncertain_neighbors():
    counts = {}

    def observable(point):
        key = tuple(point)
        counts[key] = counts.get(key, 0) + 1

        if key == (1.0, 1.0):
            value = 10.0
        elif key == (2.0, 1.0):
            value = 12.0
        else:
            # This neighbor has variation; the other points do not.
            noise = -1.0 if counts[key] % 2 else 1.0
            value = 14.0 + noise

        return value, 1, 0.01

    result = algorithm.sample_until_precise(
        point=[1.0, 1.0],
        neighbors=[[2.0, 1.0], [1.0, 2.0]],
        output_measure=observable,
        suggested_angle=0.0,
        batch_size=4,
        max_batches=2,
    )

    assert counts == {
        (1.0, 1.0): 8,  # Shared nominal batch grows once.
        (2.0, 1.0): 4,  # Precise neighbor needs no extra samples.
        (1.0, 2.0): 8,  # Uncertain neighbor receives another batch.
    }

    assert result["gradient"] == pytest.approx([2.0, 4.0])
    assert result["angle_uncertainties"][0] == pytest.approx(0.0)
    assert result["angle_uncertainties"][1] > 0.0
    assert result["target_met"] is False