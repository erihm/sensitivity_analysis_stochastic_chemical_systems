"""Numerical calculations for sensitivity uncertainty."""

import math


def angle_uncertainty(
    mean_nominal,
    mean_neighbor,
    moe_nominal,
    moe_neighbor,
    step,
):
    """Return the angular width in degrees for a positive parameter step."""
    inputs = (mean_nominal, mean_neighbor, moe_nominal, moe_neighbor, step)
    if not all(math.isfinite(value) for value in inputs):
        raise ValueError("All inputs must be finite.")

    if step <= 0:
        raise ValueError("step must be positive.")

    if moe_nominal < 0 or moe_neighbor < 0:
        raise ValueError("Margins of error must be non-negative.")

    difference = mean_neighbor - mean_nominal
    uncertainty = moe_nominal + moe_neighbor

    lower_angle = math.atan((difference - uncertainty) / step)
    upper_angle = math.atan((difference + uncertainty) / step)

    return math.degrees(upper_angle - lower_angle)
