import pytest

from sensitivity_analysis.common.uncertainty import angle_uncertainty


@pytest.mark.parametrize(
    "mean_neighbor, moe_nominal, expected",
    [
        (12.0, 1.0, 26.5650511771),  # Both slopes positive
        (8.0, 1.0, 26.5650511771),   # Both slopes negative
        (10.0, 1.0, 90.0),          # Slopes straddle zero
        (12.0, 0.0, 0.0),           # Zero-width interval
        (11.0, 1.0, 63.4349488229),  # Lower slope exactly zero
        (9.0, 1.0, 63.4349488229),   # Upper slope exactly zero
    ],
)
def test_angle_uncertainty_cases(mean_neighbor, moe_nominal, expected):
    result = angle_uncertainty(
        mean_nominal=10.0,
        mean_neighbor=mean_neighbor,
        moe_nominal=moe_nominal,
        moe_neighbor=0.0,
        step=1.0,
    )

    assert result == pytest.approx(expected)