"""Follow ONE option price through the engine, printing every array on the way.

Start here if the code in mc_engine/ feels abstract. It prices a call option with only
5 simulated paths, so every number fits on screen and can be checked with a calculator.

Run:  python walkthrough.py
"""

import numpy as np

from mc_engine.analytics import black_scholes as bs
from mc_engine.engine import price
from mc_engine.models.gbm import GBM
from mc_engine.payoffs.european import European

np.set_printoptions(precision=2, suppress=True)

# The contract: the right to buy a stock for K = 100 in T = 1 year.
# The world: the stock costs 100 today, interest is 5%, volatility is 20%.
S0, K, T, r, sigma = 100, 100, 1.0, 0.05, 0.2
N_PATHS, N_STEPS, SEED = 5, 3, 42

model = GBM(S0=S0, r=r, sigma=sigma)  # knows how prices move, nothing about options
payoff = European(K=K, kind="call")  # knows what the contract pays, nothing about prices

print("STEP 1  Model: simulate possible futures   (mc_engine/models/gbm.py)")
paths = model.simulate(N_PATHS, N_STEPS, T, np.random.default_rng(SEED))
print(f"Shape {paths.shape}: one row per path, one column per date (today, then {N_STEPS} later dates)")
print(paths)

print("\nSTEP 2  Payoff: what does the option pay on each path?   (mc_engine/payoffs/european.py)")
print("final prices, paths[:, -1]     :", paths[:, -1])
cash_flows = payoff(paths)
print("cash flows, max(S_T - 100, 0)  :", cash_flows)

print("\nSTEP 3  Discount: money in a year is worth less today   (mc_engine/engine.py)")
discount_factor = np.exp(-r * T)
discounted = discount_factor * cash_flows
print(f"times exp(-r T) = {discount_factor:.4f}       :", discounted)

print("\nSTEP 4  Average, and say how sure we are   (PricingResult.from_samples)")
by_hand = discounted.mean()
std_error = discounted.std(ddof=1) / np.sqrt(N_PATHS)
print(f"price = {by_hand:.2f}, standard error = {std_error:.2f}")

# price() does exactly the four steps above in one call.
result = price(model, payoff, T, n_paths=N_PATHS, n_steps=N_STEPS, seed=SEED)
assert np.isclose(result.price, by_hand) and np.isclose(result.std_error, std_error)
print("price(...) gives the same      :", f"{result.price:.2f}")

print("\nNOW WITH MORE PATHS  The standard error shrinks and the price settles down")
print(f"{'paths':>10}{'price':>10}{'std error':>12}")
for n in [N_PATHS, 500, 50_000, 1_000_000]:
    result = price(model, payoff, T, n_paths=n, n_steps=N_STEPS, seed=SEED)
    print(f"{n:>10,}{result.price:>10.4f}{result.std_error:>12.4f}")
print(f"{'exact':>10}{bs.price(S0, K, T, r, sigma):>10.4f}   (Black-Scholes formula)")
