from types import SimpleNamespace

import pytest

from sensitivity_analysis.common.gradient import neighbors, gradient_vector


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