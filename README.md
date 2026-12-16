# Strategic Repayment and Latent Fragility in Financial Networks: Why Banks Delay Payments They Can Make

Paper: El Kaissi, *Strategic Repayment and Latent Fragility in Financial Networks: Why Banks Delay Payments They Can Make*, working paper, December 2026. The paper gives no link to code or data.

This repository replicates the paper's synthetic-network examples: the clipped-affine strategic best-response operator B(s) = clip[0,1](g + Ms), the mechanical (Eisenberg-Noe-type) operator, equilibrium enumeration, and the paper's worked examples. No market data is used, so there is no data loader and no API key.

| Experiment | Content | Paper reference |
|---|---|---|
| `exp.exp1` | Four-bank margin-window network: three equilibria, thresholds, payoffs | Sec. VI.A, Table 1 |
| `exp.exp2` | Coexistence frontier for homogeneous networks, Figure 1 | Corollary 13, Table 2 |
| `exp.exp3` | Diversified vs concentrated wiring at fixed totals | Table 3 |
| `exp.exp4` | Six-bank tiered network, withholding decomposition | Sec. VI.B, Table 4 |
| `exp.exp5` | Funded late charges and early access to arrears | Secs. VI.A, VI.C |
| `exp.exp6` | Cash-injection targeting and claim prefunding | Sec. VI.D, Tables 5-6 |
| `exp.exp7` | Matched commercial banks with deposit costs | Sec. VI.E, Table 7 |
| `exp.exp8` | Single-bank rule: wedge, amplification, GPD quantile | Props. 4-6, Sec. III |

## Layout
- `src/`: library modules (`config.py` holds every parameter, `clearing.py` the operators and equilibrium enumeration, `gpd.py`, `frontier.py`, `dealers.py`, `interventions.py`, `payoffs.py`, `deposits.py`, `single_bank.py`, `reporting.py`).
- `data/generate_synthetic.py`: the paper's synthetic networks.
- `exp/`: experiment scripts; `tests/`: pytest suite; `results/`: aggregate tables, Figure 1 and `RESULTS.md`.

## Usage
```
pip install -r requirements.txt
python -m pytest
python -m exp.exp1   # ... through python -m exp.exp8
bash reproduce.sh    # tests and all experiments
```
Every experiment runs in seconds and its configuration is the paper's full configuration. Results and paper comparisons are in `results/RESULTS.md`.
