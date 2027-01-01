"""First attempt at pi: throw random darts at a square and count hits in the quarter circle.

Then repeat and average the estimates. calc_pi2.py continues with better methods.

Run:  python Calculating_pi.py     (about 10 seconds)
"""

import math
import random
from statistics import fmean, geometric_mean, harmonic_mean


def calculate_pi(num_samples, side):
    """Estimate pi from num_samples darts thrown at a side x side square."""
    inside_circle = 0

    for _ in range(num_samples):
        x = random.uniform(0, side)
        y = random.uniform(0, side)
        if x**2 + y**2 <= side**2:  # inside the quarter circle of radius `side`
            inside_circle += 1

    # The quarter circle covers pi/4 of the square, so multiply the hit fraction by 4.
    return 4 * inside_circle / num_samples


def repeat(num, itr):
    """Run the estimate itr times, with num darts each."""
    return [calculate_pi(num, 1) for _ in range(itr)]


if __name__ == "__main__":
    random.seed(42)  # same darts every run, so results are reproducible
    estimates = repeat(1_000_000, 10)

    # The three means agree closely because the estimates are all close together.
    print("real value of pi:", math.pi)
    for name, mean in [("arithmetic", fmean), ("geometric", geometric_mean), ("harmonic", harmonic_mean)]:
        value = mean(estimates)
        print(f"{name + ' mean:':<17}{value:.6f}  error: {abs(value - math.pi):.6f}")
