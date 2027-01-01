# Monte Carlo Pricing & Risk Engine

A teaching project that prices options by simulation: generate thousands of possible
futures for a stock, work out what the option pays in each one, and average. Every result is
checked against an exact formula.

```
  GBM                       European                   price()
  simulate stock paths  ->  cash flow on each path ->  discount, average, error bar
  models/gbm.py             payoffs/european.py        engine.py
```

## Get started

```
pip install -e ".[dev]"
python walkthrough.py     # start here: one option, 5 paths, every step printed
pytest                    # run the tests
```

Price an option yourself:

```python
from mc_engine.engine import price
from mc_engine.models.gbm import GBM
from mc_engine.payoffs.european import European

result = price(GBM(S0=100, r=0.05, sigma=0.2), European(K=100), T=1.0, n_paths=200_000)
print(result.price, result.std_error)     # about 10.46 and 0.03; the exact answer is 10.45
```

## What order to read the code in

| | File | What it does |
|---|---|---|
| 1 | `walkthrough.py` | The whole pipeline on 5 paths, with the numbers printed |
| 2 | `mc_engine/payoffs/european.py` | What a call or put pays. The shortest file |
| 3 | `mc_engine/models/gbm.py` | How stock prices are simulated |
| 4 | `mc_engine/engine.py` | `price()` joins the two; `PricingResult` holds the answer |
| 5 | `mc_engine/analytics/black_scholes.py` | The exact formula used to check everything |
| 6 | `tests/test_engine.py` | Simulation vs formula, on 60 cases |

The theory behind each file is in the chapters: [docs/00_index.md](docs/00_index.md).
`greeks/`, `risk/` and `variance_reduction/` are empty placeholders for later chapters.

`two_dice.py`, `Calculating_pi.py` and `calc_pi2.py` are standalone warm-ups: the same
"simulate and average" idea without any finance.

## Symbols in the docs and names in the code

| Math | Code | Meaning | Example |
|---|---|---|---|
| S₀ | `S0` | stock price today | 100 |
| S_T | `paths[:, -1]` | stock price at maturity, one per path | |
| K | `K` | strike: the price fixed in the contract | 100 |
| T | `T` | time to maturity, in **years** | 0.5 = six months |
| r | `r` | risk-free interest rate, as a decimal | 0.05 = 5% |
| σ | `sigma` | volatility: how much the price swings per year | 0.2 = 20% |
| Z | `Z` | standard normal random draws | |
| Δt | `dt` | length of one time step, `T / n_steps` | |
| N or n | `n_paths` | number of simulated futures | 200,000 |
| SE | `std_error` | typical size of the error in the price | 0.03 |
| φ = ±1 | `phi` | +1 for a call, −1 for a put (Black-Scholes code only) | |
