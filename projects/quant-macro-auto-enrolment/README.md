# Who Pays for My Future Fund?

Welfare by birth cohort along Ireland's auto-enrolment phase-in. Final project for ECU44291 Quantitative Macroeconomics, Trinity College Dublin (Semester 1, 2026).

**Question.** Under Ireland's auto-enrolment phase-in, from 3.5% of pay in 2026 to 14% in 2035, which birth cohort fares worst in consumption-equivalent terms, and from which birth year do cohorts start to gain?

**Main finding.** With the State top-up financed by a labour-income tax, the worst-off are enrolled households born in 2014, who lose 6.6% of lifetime consumption. Contributions hold young workers at the borrowing limit, and prices adjust slowly: by 2035 the interest rate has made only 4% of its long-run fall from 8.1% to 5.7%.

📄 [Read the full report (PDF)](../../assets/pdfs/quant-macro-auto-enrolment.pdf)

## The model

An overlapping-generations model with 60 cohorts (ages 21 to 80), calibrated to Irish data (CSO, Penn World Table), solved for the old and new steady states and for the full 200-year transition path between them, in general equilibrium and at fixed prices.

## Code

| File | What it does |
| --- | --- |
| `src/household.py` | Life-cycle household problem with a borrowing limit |
| `src/equilibrium.py` | Steady-state general equilibrium and the pension fund |
| `src/transition.py` | Transition path between steady states and cohort welfare (consumption equivalents) |
| `src/calibration.py` | Parameters and calibration targets |
| `src/solow.py`, `src/twoperiod_benchmark.py` | Benchmark models used to check the solver |
| `tests/` | Tests for the household, equilibrium and extension code |
| `report/make_figures.py` | Solves every scenario and produces the report's figures and tables |
| `data/` | Calibration data and the script that fetched it |

## How to run

```
uv sync
uv run pytest
uv run python report/make_figures.py
```

The tests take about 13 minutes and the full solve about 55 minutes on a laptop.
