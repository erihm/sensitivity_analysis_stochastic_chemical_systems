import csv
from types import SimpleNamespace

import pytest

from sensitivity_analysis.common.gradient import neighbors, gradient_vector, sensitivity_coefficient
from sensitivity_analysis.common.utils import scale_vectors


def test_forward_difference_recovers_linear_gradient():
    def observable(point):
        x, y, z = point
        return 2 * x + 3 * y - z

    base = [0.2, 0.3, 0.5]
    perturbed_points = neighbors(base, distance_between_points=0.1)

    values = [
        observable(base),
        *(observable(point) for point in perturbed_points),
    ]

    nominal_point = SimpleNamespace(coordinates=base)
    points = [nominal_point, perturbed_points]

    result = gradient_vector(values, points)

    assert result == pytest.approx([2.0, 3.0, -1.0])


def test_zero_gradient_field_can_be_scaled_for_plotting():
    vectors = {(0.0, 0.0): [0.0, 0.0], (1.0, 1.0): [0.0, 0.0]}

    assert scale_vectors(vectors, max_length=0.5) == vectors


def test_sensitivity_csv_has_one_header_and_correct_dimension_averages(tmp_path):
    sensitivity_coefficient(
        {(0.0, 0.0): [2.0, -4.0], (1.0, 1.0): [-4.0, 6.0]},
        {"first": 0, "second": 1},
        str(tmp_path),
    )

    with (tmp_path / "sensitivity_coefficients.csv").open(newline="") as file:
        rows = list(csv.reader(file))

    assert rows == [
        ["Dimension", "Sensitivity Coefficient"],
        ["first", "3.0"],
        ["second", "5.0"],
    ]
