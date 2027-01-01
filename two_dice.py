"""Estimate the probability of each total when rolling two dice, and compare with the truth.

Same idea as the option pricer: simulate many times, count, divide.

Run:  python two_dice.py
"""

import random

TOTAL_ROLLS = 360_000

# Ways to make each total out of 36 equally likely rolls: 2 has one way (1+1),
# 7 has six (1+6, 2+5, ..., 6+1), 12 has one (6+6).
WAYS = {2: 1, 3: 2, 4: 3, 5: 4, 6: 5, 7: 6, 8: 5, 9: 4, 10: 3, 11: 2, 12: 1}


def roll_two_dice():
    return random.randint(1, 6) + random.randint(1, 6)


def count_totals(rolls):
    """Roll two dice `rolls` times; return {total: how many times it came up}."""
    counts = {total: 0 for total in WAYS}
    for _ in range(rolls):
        counts[roll_two_dice()] += 1
    return counts


if __name__ == "__main__":
    random.seed(42)  # same rolls every run, so results are reproducible
    counts = count_totals(TOTAL_ROLLS)

    total_error = 0
    for total, count in counts.items():
        estimate = count / TOTAL_ROLLS
        exact = WAYS[total] / 36
        total_error += abs(estimate - exact)
        print(f"Total: {total:>2}, Estimated: {estimate:.4f}, Exact: {exact:.4f}")

    print(f"\nSum of absolute errors with {TOTAL_ROLLS:,} rolls: {total_error:.4f}")
