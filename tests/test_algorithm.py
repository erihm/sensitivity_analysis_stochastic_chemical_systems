import csv
import json

import pytest

from sensitivity_analysis.common import algorithm


def test_sampling_uses_actual_displacement_and_writes_each_neighbor(monkeypatch, tmp_path):
    def observable(point):
        return 2.0 * point[0] + 3.0 * point[1], 1, 0.01

    original_calculation = algorithm.calculate_angle_uncertainty
    received_steps = []

    def record_step(**kwargs):
        received_steps.append(kwargs["step"])
        return original_calculation(**kwargs)

    monkeypatch.setattr(
        algorithm, "calculate_angle_uncertainty", record_step
    )

    result = algorithm.sample_until_precise(
        suggested_angle=5.0,
        point=[1.0, 1.0],
        neighbors=[[1.25, 1.0], [1.0, 1.5]],
        output_measure=observable,
        batch_size=4,
        histo_path=str(tmp_path),
    )

    assert result["nominal_mean"] == pytest.approx(5.0)
    assert result["neighbor_means"] == pytest.approx([5.5, 6.5])
    assert result["gradient"] == pytest.approx([2.0, 3.0])
    assert received_steps == pytest.approx([0.25, 0.5])

    with (tmp_path / "statistical_data.csv").open(newline="") as file:
        rows = list(csv.DictReader(file))

    assert len(rows) == 2
    assert [row["Neighbor"] for row in rows] == ["[1.25, 1.0]", "[1.0, 1.5]"]
    for row in rows:
        assert int(row["Number of Simulations"]) == 4
        assert int(row["Sims Neighbor"]) == 4
        assert float(row["Angle Uncertainty"]) == pytest.approx(0.0)
        assert row["Stop Reason"] == "target_met"
    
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
    assert result["valid"] is True
    assert result["stop_reason"] == "target_met"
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
    assert result["valid"] is True
    assert result["stop_reason"] == "max_batches"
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


def test_sampling_stops_at_time_limit_without_discarding_completed_samples(monkeypatch):
    clock = {"now": 0.0}
    calls = []
    monkeypatch.setattr(algorithm.time, "monotonic", lambda: clock["now"])

    def observable(point):
        calls.append(tuple(point))
        clock["now"] += 0.1
        noise = -1.0 if len(calls) % 2 else 1.0
        return 10.0 + point[0] + noise, 1, 0.01

    result = algorithm.sample_until_precise(
        point=[1.0],
        neighbors=[[1.5]],
        output_measure=observable,
        suggested_angle=0.0,
        batch_size=4,
        max_batches=None,
        time_limit=0.5,
    )

    assert result["stop_reason"] == "time_limit"
    assert result["valid"] is True
    assert result["target_met"] is False
    assert len(result["nominal_samples"]) == 4
    assert len(result["neighbor_samples"][0]) == 4
    assert len(calls) == 8
    assert result["total_sim_time"] == pytest.approx(0.8)
    assert result["gradient"] == pytest.approx([1.0])


def test_sampling_retains_nominal_callback_metadata_across_batches():
    counts = {}

    def observable(point):
        key = tuple(point)
        counts[key] = counts.get(key, 0) + 1
        count = counts[key]
        noise = -1.0 if count % 2 else 1.0
        if key == (1.0,):
            return 10.0 + noise, count, count * 0.01
        return 12.0 + noise, 999, 99.0

    result = algorithm.sample_until_precise(
        point=[1.0],
        neighbors=[[1.5]],
        output_measure=observable,
        suggested_angle=0.0,
        batch_size=4,
        max_batches=2,
        time_limit=None,
    )

    assert counts[(1.0,)] == 8
    assert result["iterations_per_simulation"] == pytest.approx(4.5)
    assert result["simulation_time"] == pytest.approx(0.045)


def test_sampling_preserves_first_fifty_margins_after_more_samples(tmp_path):
    counts = {}

    def observable(point):
        key = tuple(point)
        counts[key] = counts.get(key, 0) + 1
        noise = -1.0 if counts[key] % 2 else 1.0
        return 10.0 + point[0] + noise, 1, 0.01

    result = algorithm.sample_until_precise(
        point=[1.0],
        neighbors=[[1.5]],
        output_measure=observable,
        suggested_angle=0.0,
        batch_size=30,
        max_batches=2,
        histo_path=str(tmp_path),
    )

    nominal_first_fifty = algorithm.margin_of_error(result["nominal_samples"][:50], 0.95)
    neighbor_first_fifty = algorithm.margin_of_error(result["neighbor_samples"][0][:50], 0.95)
    assert len(result["nominal_samples"]) == 60
    assert result["moe_nominal_50"] == pytest.approx(nominal_first_fifty)
    assert result["moe_neighbor_50"] == pytest.approx([neighbor_first_fifty])
    assert result["moe_nominal_50"] != pytest.approx(result["margin_of_error"])

    with (tmp_path / "statistical_data.csv").open(newline="") as file:
        rows = list(csv.DictReader(file))
    assert len(rows) == 1
    assert float(rows[0]["MoE Nominal 50"]) == pytest.approx(nominal_first_fifty)
    assert float(rows[0]["MoE Neighbor 50"]) == pytest.approx(neighbor_first_fifty)


@pytest.mark.parametrize("failed_point", [(1.0,), (1.5,)])
@pytest.mark.parametrize("invalid_value", [-1, float("nan")])
def test_failed_observable_invalidates_point_without_averaging_survivors(
    failed_point, invalid_value, tmp_path
):
    counts = {}

    def observable(point):
        key = tuple(point)
        counts[key] = counts.get(key, 0) + 1
        # Fail in the second batch, after a usable first estimate exists.
        if key == failed_point and counts[key] == 5:
            return invalid_value, 1, 0.01
        noise = -1.0 if counts[key] % 2 else 1.0
        return 10.0 + point[0] + noise, 1, 0.01

    result = algorithm.sample_until_precise(
        point=[1.0],
        neighbors=[[1.5]],
        output_measure=observable,
        suggested_angle=0.0,
        batch_size=4,
        max_batches=3,
        histo_path=str(tmp_path),
    )

    assert result["valid"] is False
    assert result["target_met"] is False
    assert result["stop_reason"] == "invalid_output"
    assert result["nominal_mean"] is None
    assert result["neighbor_means"] == [None]
    assert result["gradient"] == [None]
    assert result["angle_uncertainties"] == [None]
    failed_samples = (
        result["nominal_samples"] if failed_point == (1.0,)
        else result["neighbor_samples"][0]
    )
    assert (-1 if invalid_value == -1 else None) in failed_samples
    json.dumps(result, allow_nan=False)

    with (tmp_path / "statistical_data.csv").open(newline="") as file:
        rows = list(csv.DictReader(file))
    assert len(rows) == 1
    assert rows[0]["Stop Reason"] == "invalid_output"
    assert rows[0]["Average Output Value"] == ""
    assert rows[0]["Average Output Value Neighbor"] == ""


def test_zero_observable_is_a_valid_zero_gradient():
    result = algorithm.sample_until_precise(
        point=[1.0],
        neighbors=[[1.5]],
        output_measure=lambda point: (0.0, 1, 0.01),
        batch_size=4,
    )

    assert result["valid"] is True
    assert result["target_met"] is True
    assert result["stop_reason"] == "target_met"
    assert result["nominal_mean"] == 0.0
    assert result["neighbor_means"] == [0.0]
    assert result["gradient"] == [0.0]
    assert result["angle_uncertainties"] == [0.0]
    assert result["moe_nominal_50"] is None
    assert result["moe_neighbor_50"] == [None]
