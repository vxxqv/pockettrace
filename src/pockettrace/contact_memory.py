"""Conditional contact retention on a regularly sampled binary observation series."""

from itertools import accumulate
import math


def retention(states, stride_ps, max_lag=16):
    n = len(states)
    if n < 3 or not 1 <= max_lag <= 64:
        raise ValueError("At least three saved states and a lag limit from 1 to 64 are required.")
    if not math.isfinite(stride_ps) or stride_ps <= 0 or any(type(value) is not bool for value in states):
        raise ValueError("Expected a positive finite sampling interval and binary contact states.")
    starts = list(accumulate((int(x) for x in states), initial=0))
    result = []
    for lag in range(min(max_lag, n - 1) + 1):
        eligible = starts[n - lag]
        intermittent = continuous = 0
        for i in range(n - lag):
            if states[i]:
                intermittent += states[i + lag]
                continuous += starts[i + lag + 1] - starts[i] == lag + 1
        result.append({"lag_frames": lag, "lag_ps": lag * stride_ps, "eligible_on_starts": eligible,
                       "on_at_lag": intermittent, "on_throughout": continuous,
                       "endpoint_fraction": intermittent / eligible if eligible else None,
                       "continuous_fraction": continuous / eligible if eligible else None})
    return result
