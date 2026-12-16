# Guide for coding agents

Implements the synthetic examples of El Kaissi, "Strategic Repayment and Latent Fragility in Financial Networks: Why Banks Delay Payments They Can Make" (working paper, Dec 2026). No market data, no API keys.

## Layout
- `src/`: flat library modules; all parameters live in `src/config.py` (module-level variables with source notes).
- `data/generate_synthetic.py`: the paper's synthetic networks (no loader is needed).
- `exp/exp1.py` ... `exp/exp8.py`: experiments, each with `run()` returning tables and saving them to `results/`.
- `tests/`: `test_src.py` (unit tests), `test_experiments.py` (each experiment reproduces all compared paper values).
- `results/`: aggregate CSV tables, `exp2_figure1.png`, `RESULTS.md`.

## Commands
- Setup: `pip install -r requirements.txt`
- Tests: `python -m pytest` (all tests are synthetic, so `python -m pytest -m "not market_data"` selects the same set)
- Experiments: `python -m exp.exp1` ... `python -m exp.exp8` (the paper's full configuration); `bash reproduce.sh` runs everything.

## Conventions
- Parameters only in `src/config.py`; networks only via `data/generate_synthetic.py`.
- Experiments call `src/` functions with their existing signatures; no private operators.
- Only aggregate tables and static images go to `results/`; no time series.
- After a rerun the experiment commands overwrite `results/*.csv`; check the numbers and verdicts in `results/RESULTS.md` against the new files and update them by hand.
