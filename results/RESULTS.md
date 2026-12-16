# Results

Paper: *Strategic Repayment and Latent Fragility in Financial Networks: Why Banks Delay Payments They Can Make*, El Kaissi (working paper, December 2026). No link to code or data is given in the paper.

All inputs are the paper's own synthetic networks and calibrations; no market data is used. Every number below is read from the `results/exp*_comparison.csv` files written by the final run (`bash reproduce.sh`). Verdicts follow the rule in `src/reporting.py`: *reproduced* if the difference is within the rounding of the paper's reported digits or within 10% of the paper's value, *not reproduced* if it exceeds 50% or has opposite sign, otherwise *partially reproduced*. Rows labelled with "(1 = yes)" or counts are logical or exact structural checks (1 = holds).


**Summary:** 292 of 292 compared quantities are reproduced; none is partially or not reproduced.


## Experiment 1: Four-Bank Margin-Window Network: Equilibrium Multiplicity, Latent Fragility, and Adjustment Thresholds (Section VI.A, Table 1)

Computes the least, intermediate and greatest equilibria of the clipped-affine best-response operator on the margin-window network, the mechanical clearing benchmark, terminal settlement, the synchronous adjustment thresholds, the freeze margin and dealer payoffs. Command: `python -m exp.exp1`. Files: `exp1_table1.csv`, `exp1_summary.csv`, `exp1_adjustment.csv`, `exp1_comparison.csv`.

Verdicts: reproduced: 37 (of 37 compared quantities).

| Metric | Paper | Replication | Verdict |
|---|---|---|---|
| c | 0.3817805 | 0.38178046 | reproduced |
| nu | 0.2863353 | 0.28633535 | reproduced |
| h_1 | 7.6356 | 7.6356092 | reproduced |
| h_2 | 11.4534 | 11.453414 | reproduced |
| gamma_1 | -0.024674 | -0.024673626 | reproduced |
| gamma_2 | -0.073518 | -0.073517712 | reproduced |
| beta_1 | 1.062625 | 1.0626249 | reproduced |
| beta_2 | 1.169396 | 1.1693958 | reproduced |
| freeze: s_dealer1 | 0 | 0 | reproduced |
| freeze: s_dealer2 | 0 | 0 | reproduced |
| freeze: s_client | 0.6 | 0.6 | reproduced |
| freeze: gross early payments | 22 | 22 | reproduced |
| freeze: late interest (thousand) | 23.3 | 23.3 | reproduced |
| freeze: dealer payoff sum (thousand) | -69.6 | -69.59889 | reproduced |
| intermediate: s_dealer1 | 0.424 | 0.42367307 | reproduced |
| intermediate: s_dealer2 | 0.422 | 0.42192378 | reproduced |
| intermediate: s_client | 0.811 | 0.81096189 | reproduced |
| intermediate: gross early payments | 121.35 | 121.35326 | reproduced |
| intermediate: late interest (thousand) | 13.36 | 13.364674 | reproduced |
| intermediate: dealer payoff sum (thousand) | -43.42 | -43.416218 | reproduced |
| full: s_dealer1 | 1 | 1 | reproduced |
| full: s_dealer2 | 1 | 1 | reproduced |
| full: s_client | 1 | 1 | reproduced |
| full: gross early payments | 255 | 255 | reproduced |
| full: late interest (thousand) | 0 | 0 | reproduced |
| full: dealer payoff sum (thousand) | -7.99 | -7.9874871 | reproduced |
| mechanical rho(M_0) | 0.867 | 0.86659572 | reproduced |
| mechanical rho(M_0) closed form | 0.86659572 | 0.86659572 | reproduced |
| delayed morning payments at freeze | 233 | 233 | reproduced |
| share delayed (%) | 91.4 | 91.372549 | reproduced |
| Gamma_0 = max g_i | 1.5 | 1.5 | reproduced |
| H_1 at freeze | 34.84 | 34.837467 | reproduced |
| H_2 at freeze | 40.09 | 40.086948 | reproduced |
| max unpaid principal at date 1 (X=(100,80,0,10)) | 0 | 0 | reproduced |
| threshold Dealer 1 (b1 o b2) | 0.423673 | 0.42367307 | reproduced |
| threshold Dealer 2 (b2 o b1) | 0.421924 | 0.42192378 | reproduced |
| crossing slope beta1*beta2 | 1.243 | 1.242629 | reproduced |

## Experiment 2: Coexistence Frontier for Homogeneous Directed Networks with GPD Funding Needs (Corollary 13, Figure 1, Table 2)

Closed-form and numerical coexistence frontier mu_min(xi; zeta), the interval of common cash supporting both full payment and a freeze, e-band widths and xi cut-offs per pass-through cap, wiring independence, and Figure 1. Command: `python -m exp.exp2`. Files: `exp2_table2.csv`, `exp2_caps.csv`, `exp2_wirings.csv`, `exp2_figure1.png`, `exp2_comparison.csv`.

Verdicts: reproduced: 24 (of 24 compared quantities).

| Metric | Paper | Replication | Verdict |
|---|---|---|---|
| c(1.44, 0.25) | 0.3817805 | 0.38178046 | reproduced |
| interval lower end (cap 1) | 27.636 | 27.635609 | reproduced |
| interval upper end (cap 1) | 30.542 | 30.542437 | reproduced |
| cap 0.5: band width (paper: none) | 0 | 0 | reproduced |
| cap 0.75: band width (paper: none) | 0 | 0 | reproduced |
| cap 0.75: xi cut-off at mu=1.44 | 0.1029 | 0.10290829 | reproduced |
| cap 1.0: band width | 2.907 | 2.9068276 | reproduced |
| cap 1.0: xi cut-off at mu=1.44 | 0.3582 | 0.35819852 | reproduced |
| cap 1.5: band width | 14.36 | 14.360241 | reproduced |
| cap 1.5: xi cut-off at mu=1.44 | 0.5904 | 0.59036544 | reproduced |
| cap 2.0: band width | 25.814 | 25.813655 | reproduced |
| cap 2.0: xi cut-off at mu=1.44 | 0.699 | 0.69903467 | reproduced |
| Table 2 xi=0, zeta=0.500 | 1.649 | 1.6487213 | reproduced |
| Table 2 xi=0.5, zeta=0.500 | 2.25 | 2.25 | reproduced |
| Table 2 xi=0, zeta=0.250 | 1.284 | 1.2840254 | reproduced |
| Table 2 xi=0.5, zeta=0.250 | 1.563 | 1.5625 | reproduced |
| Table 2 xi=0, zeta=0.167 | 1.182 | 1.1813604 | reproduced |
| Table 2 xi=0.5, zeta=0.167 | 1.361 | 1.3611111 | reproduced |
| Table 2 xi=0, zeta=0.125 | 1.133 | 1.1331485 | reproduced |
| Table 2 xi=0.5, zeta=0.125 | 1.266 | 1.265625 | reproduced |
| closed form vs numerical root of (1-xi)c = zeta (max abs gap) | 0 | 2.220446e-15 | reproduced |
| max mechanical rho(M_0) over wirings | 0.8 | 0.8 | reproduced |
| corner-condition mismatches over wirings and e grid | 0 | 0 | reproduced |
| wirings with unique mechanical clearing at every e | 6 | 6 | reproduced |

## Experiment 3: Rewiring at Fixed Bank-Level Totals: Diversified vs Concentrated Four-Bank Networks (Table 3)

Enumerates all equilibria for the diversified and concentrated wirings, verifies pair thresholds and runs synchronous best-response dynamics from (0.62, 0.62, 0.41, 0.41). Command: `python -m exp.exp3`. Files: `exp3_equilibria.csv`, `exp3_dynamics.csv`, `exp3_comparison.csv`.

Verdicts: reproduced: 26 (of 26 compared quantities).

| Metric | Paper | Replication | Verdict |
|---|---|---|---|
| coexistence interval lower end | 17.636 | 17.635609 | reproduced |
| coexistence interval upper end | 20.521 | 20.5207 | reproduced |
| diversified: rho(M_0) | 0.9 | 0.9 | reproduced |
| diversified: intercept g | -0.015207 | -0.015206997 | reproduced |
| diversified: strategic row sum m | 1.028851 | 1.0288509 | reproduced |
| diversified: uniform threshold x* | 0.5271 | 0.52708909 | reproduced |
| diversified: unique mechanical full payment at e=19 (number of fixed points) | 1 | 1 | reproduced |
| diversified: number of equilibria | 3 | 3 | reproduced |
| diversified: number of nonuniform equilibria | 0 | 0 | reproduced |
| concentrated: rho(M_0) | 0.9 | 0.9 | reproduced |
| concentrated: intercept g | -0.015207 | -0.015206997 | reproduced |
| concentrated: strategic row sum m | 1.028851 | 1.0288509 | reproduced |
| concentrated: uniform threshold x* | 0.5271 | 0.52708909 | reproduced |
| concentrated: unique mechanical full payment at e=19 (number of fixed points) | 1 | 1 | reproduced |
| concentrated: number of equilibria | 9 | 9 | reproduced |
| concentrated: number of nonuniform equilibria | 6 | 6 | reproduced |
| concentrated: pair threshold, other pair at 0 | 0.6573 | 0.65731374 | reproduced |
| concentrated: pair threshold, other pair at 1 | 0.4103 | 0.4102499 | reproduced |
| concentrated contains (1,1,0,0) | 1 | 1 | reproduced |
| concentrated contains (0,0,0.6573,0.6573) | 1 | 1 | reproduced |
| diversified: first update, first pair | 0.4786 | 0.47864144 | reproduced |
| diversified: first update, second pair | 0.5507 | 0.550661 | reproduced |
| concentrated: first update, first pair | 0.6215 | 0.62148024 | reproduced |
| concentrated: first update, second pair | 0.4078 | 0.4078222 | reproduced |
| diversified: limit is complete freeze (max |s|) | 0 | 0 | reproduced |
| concentrated: limit is (1,1,0,0) (max abs deviation) | 0 | 0 | reproduced |

## Experiment 4: Six-Bank Tiered Network: Unique-Equilibrium Payment Amplification and Withholding Decomposition (Section VI.B, Table 4)

Mechanical and strategic equilibria, feedback radii, the exact decomposition of the early-payment shortfall into direct withholding and network-induced capacity loss, and marginal cash multipliers. Command: `python -m exp.exp4`. Files: `exp4_table4.csv`, `exp4_marginal.csv`, `exp4_comparison.csv`.

Verdicts: reproduced: 48 (of 48 compared quantities).

| Metric | Paper | Replication | Verdict |
|---|---|---|---|
| p_bar total | 550 | 550 | reproduced |
| rho(M_0) mechanical | 0.714 | 0.7139186 | reproduced |
| rho(M) strategic | 0.755 | 0.75516299 | reproduced |
| bank 1: mechanical payment | 160 | 160 | reproduced |
| bank 1: strategic payment | 160 | 160 | reproduced |
| bank 1: feasible at strategic inflows | 160 | 160 | reproduced |
| bank 1: withheld | 0 | 0 | reproduced |
| bank 2: mechanical payment | 180 | 180 | reproduced |
| bank 2: strategic payment | 157.18 | 157.17838 | reproduced |
| bank 2: feasible at strategic inflows | 166.58 | 166.57792 | reproduced |
| bank 2: withheld | 9.4 | 9.3995455 | reproduced |
| bank 3: mechanical payment | 67 | 67 | reproduced |
| bank 3: strategic payment | 45.27 | 45.274955 | reproduced |
| bank 3: feasible at strategic inflows | 62.56 | 62.562462 | reproduced |
| bank 3: withheld | 17.29 | 17.287508 | reproduced |
| bank 4: mechanical payment | 49 | 49 | reproduced |
| bank 4: strategic payment | 43.49 | 43.491175 | reproduced |
| bank 4: feasible at strategic inflows | 45.58 | 45.576756 | reproduced |
| bank 4: withheld | 2.09 | 2.0855811 | reproduced |
| bank 5: mechanical payment | 44 | 44 | reproduced |
| bank 5: strategic payment | 44 | 44 | reproduced |
| bank 5: feasible at strategic inflows | 44 | 44 | reproduced |
| bank 5: withheld | 0 | 0 | reproduced |
| bank 6: mechanical payment | 30 | 30 | reproduced |
| bank 6: strategic payment | 30 | 30 | reproduced |
| bank 6: feasible at strategic inflows | 30 | 30 | reproduced |
| bank 6: withheld | 0 | 0 | reproduced |
| s_2 strategic fraction | 0.873213 | 0.8732132 | reproduced |
| s_3 strategic fraction | 0.565937 | 0.56593693 | reproduced |
| s_4 strategic fraction | 0.790749 | 0.79074864 | reproduced |
| total mechanical payments | 530 | 530 | reproduced |
| total strategic payments | 479.94 | 479.94451 | reproduced |
| mechanical shortfall (%) | 3.64 | 3.6363636 | reproduced |
| strategic shortfall (%) | 12.74 | 12.737362 | reproduced |
| total withheld | 28.77 | 28.772634 | reproduced |
| ESR (points) | 9.1 | 9.1009988 | reproduced |
| direct withholding SWR (points) | 5.23 | 5.231388 | reproduced |
| network-induced capacity loss (points) | 3.87 | 3.8696108 | reproduced |
| ESR - (SWR + capacity loss) identity gap | 0 | 7.9936058e-15 | reproduced |
| max unpaid principal at date 1 (X=170) | 0 | 0 | reproduced |
| marginal gross payment per pound at bank 2 | 1.917 | 1.917093 | reproduced |
| marginal effect (finite difference) at bank 2 | 1.917 | 1.917093 | reproduced |
| marginal gross payment per pound at bank 3 | 2.436 | 2.4359027 | reproduced |
| marginal effect (finite difference) at bank 3 | 2.436 | 2.4359026 | reproduced |
| marginal gross payment per pound at bank 4 | 2.268 | 2.2680699 | reproduced |
| marginal effect (finite difference) at bank 4 | 2.268 | 2.2680698 | reproduced |
| marginal gross payment per pound at bank 5 | 1 | 1 | reproduced |
| marginal effect (finite difference) at bank 5 | 1 | 1 | reproduced |

## Experiment 5: Behavioural Interventions on the Margin-Window Network: Funded Late Charges and Early Access to Arrears (Sections VI.A and VI.C)

Boundaries of the funded late charge k_1 and the arrears-recovery fraction phi at which the freeze disappears and full settlement becomes unique, with equilibrium enumeration scans. Command: `python -m exp.exp5`. Files: `exp5_boundaries.csv`, `exp5_late_charge_scan.csv`, `exp5_recovery_scan.csv`, `exp5_comparison.csv`.

Verdicts: reproduced: 28 (of 28 compared quantities).

| Metric | Paper | Replication | Verdict |
|---|---|---|---|
| gamma_1 | -0.024674 | -0.024673626 | reproduced |
| gamma_2 | -0.073518 | -0.073517712 | reproduced |
| beta_1 | 1.062625 | 1.0626249 | reproduced |
| beta_2 | 1.169396 | 1.1693958 | reproduced |
| ell = -gamma_2/beta_2 | 0.062869 | 0.062868119 | reproduced |
| late charge zero-core: closed form vs numerical root (bp, abs gap) | 0 | 6.6613381e-16 | reproduced |
| late charge uniqueness: closed form vs numerical root (bp, abs gap) | 0 | 1.1270984e-12 | reproduced |
| k_1 zero-core boundary (bp) | 1.03846 | 1.0384625 | reproduced |
| k_1 uniqueness boundary (bp) | 1.14293 | 1.1429346 | reproduced |
| c_1 at zero-core boundary | 0.35068493 | 0.35068493 | reproduced |
| scan: zero equilibrium exists for all k_1 below zero-core boundary | 1 | 1 | reproduced |
| scan: no zero equilibrium for any k_1 above boundary | 1 | 1 | reproduced |
| scan: full payment unique for all k_1 above uniqueness boundary | 1 | 1 | reproduced |
| scan: low-payment equilibrium retained between thresholds | 1 | 1 | reproduced |
| scan: criterion (F.1) agrees with enumeration | 1 | 1 | reproduced |
| scan: dealer-system and full-network equilibrium counts agree | 1 | 1 | reproduced |
| phi: zero-repayment boundary | 0.029868 | 0.029868073 | reproduced |
| phi: uniqueness boundary | 0.055153 | 0.055153051 | reproduced |
| phi: radius equals one | 0.132395 | 0.13239473 | reproduced |
| radius at 6% recovery | 1.063 | 1.062737 | reproduced |
| full payment unique at 6% recovery | 1 | 1 | reproduced |
| summary cut-off: funded late charge (bp) | 1.143 | 1.1429346 | reproduced |
| summary cut-off: at-par sale (%) | 5.515 | 5.5153051 | reproduced |
| scan: zero equilibrium iff phi <= zero-repayment boundary | 1 | 1 | reproduced |
| scan: low-payment equilibrium survives between phi thresholds | 1 | 1 | reproduced |
| scan: full payment unique above phi uniqueness boundary | 1 | 1 | reproduced |
| scan: radius < 1 only above radius boundary | 1 | 1 | reproduced |
| phi thresholds below nu (affine substitution valid) | 1 | 1 | reproduced |

## Experiment 6: Cash-Injection Targeting and Claim Prefunding on the Margin-Window Network (Section VI.D, Tables 5 and 6, Three-Bank Upstream Comparison)

Injection cut-offs by recipient, the three-bank upstream comparison and prefunding of each internal claim. Command: `python -m exp.exp6`. Files: `exp6_table5.csv`, `exp6_table6.csv`, `exp6_three_bank.csv`, `exp6_comparison.csv`.

Verdicts: reproduced: 51 (of 51 compared quantities).

| Metric | Paper | Replication | Verdict |
|---|---|---|---|
| Q_Dealer 1 | 10.0673 | 10.067301 | reproduced |
| Q_Dealer 2 | 10.64109 | 10.641094 | reproduced |
| Q_Correspondent is infinite | 1 | 1 | reproduced |
| Q_Client bank is infinite | 1 | 1 | reproduced |
| Table 5 Dealer 1: s_dealer1 at 10.25 | 1 | 1 | reproduced |
| Table 5 Dealer 1: s_dealer2 at 10.25 | 1 | 1 | reproduced |
| Table 5 Dealer 1: gross early payments at 10.25 | 255 | 255 | reproduced |
| Table 5 Dealer 2: s_dealer1 at 10.25 | 0 | 0 | reproduced |
| Table 5 Dealer 2: s_dealer2 at 10.25 | 0.02 | 0.019664106 | reproduced |
| Table 5 Dealer 2: gross early payments at 10.25 | 24.36 | 24.359693 | reproduced |
| closed-form cut-off Dealer 1 (F.1) | 10.0673 | 10.067301 | reproduced |
| closed-form cut-off Dealer 2 (F.1) | 10.64109 | 10.641094 | reproduced |
| t_2 at 10.25 injected at Dealer 2 | 0.019664 | 0.019664106 | reproduced |
| criterion (F.1) agrees with least equilibrium around both cut-offs | 1 | 1 | reproduced |
| no split of a budget below min cut-off restores full payment | 1 | 1 | reproduced |
| low equilibrium still exists at the infimum (number of equilibria > 1) | 1 | 1 | reproduced |
| marginal pound at the freeze: Dealer 1 | 0 | 0 | reproduced |
| marginal pound at the freeze: Dealer 2 | 0 | 0 | reproduced |
| marginal pound at the freeze: Correspondent | 0 | 0 | reproduced |
| marginal pound at the freeze: Client bank | 1 | 1 | reproduced |
| three-bank baseline gross early payment of Bank 3 | 2 | 2 | reproduced |
| three-bank cut-off Bank 3 | 2.255 | 2.2547077 | reproduced |
| three-bank cut-off Dealer 1 | 2.9 | 2.9003102 | reproduced |
| three-bank cut-off Dealer 2 | 2.904 | 2.9042929 | reproduced |
| Bank 3 cut-off = Dealer 1 cut-off / (1 + nu) | 2.2547077 | 2.2547077 | reproduced |
| dealer slope m = 0.8 (1 + nu) | 1.029068 | 1.0290683 | reproduced |
| at 2.5 only the upstream injection restores the core | 1 | 1 | reproduced |
| 3 at Bank 3: Bank 3 pays in full | 1 | 1 | reproduced |
| gross early settlement before 3 at Bank 3 | 2 | 2 | reproduced |
| gross early settlement after 3 at Bank 3 | 205 | 205 | reproduced |
| Table 6 1->2: early payments with 8 prefunded | 24.4 | 24.404074 | reproduced |
| Table 6 1->2: early payments with full prefunding | 255 | 255 | reproduced |
| Table 6 2->1: early payments with 8 prefunded | 255 | 255 | reproduced |
| Table 6 2->1: early payments with full prefunding | 255 | 255 | reproduced |
| Table 6 3->1: early payments with 8 prefunded | 22 | 22 | reproduced |
| Table 6 3->1: early payments with full prefunding | 22 | 22 | reproduced |
| Table 6 2->4: early payments with 8 prefunded | 30 | 30 | reproduced |
| Table 6 2->4: early payments with full prefunding | 30 | 30 | reproduced |
| rho(M) with 8 prefunded on 2->1 | 1.067 | 1.0667645 | reproduced |
| prefunding cut-off 1->2 | 8.272 | 8.2724106 | reproduced |
| prefunding cut-off 2->1 | 7.826 | 7.8263423 | reproduced |
| cut-off 2->1 = Q_D1/(1+nu_1) | 7.8263422 | 7.8263423 | reproduced |
| prefunding saving vs direct injection at Dealer 1 | 0.22 | 0.22259774 | reproduced |
| full prefunding 1->2: rho(M) = 0 | 0 | 0 | reproduced |
| full prefunding 1->2: unique equilibrium | 1 | 1 | reproduced |
| full prefunding 2->1: rho(M) = 0 | 0 | 0 | reproduced |
| full prefunding 2->1: unique equilibrium | 1 | 1 | reproduced |
| full prefunding 3->1 preserves the three dealer-core equilibria | 3 | 3 | reproduced |
| full prefunding 2->4 preserves the three dealer-core equilibria | 3 | 3 | reproduced |
| prefunding the client's receipt: client fraction one in the freeze | 1 | 1 | reproduced |
| prefunding the client's receipt: client fraction one in every equilibrium | 1 | 1 | reproduced |

## Experiment 7: Matched Commercial Banks: Deposit Composition, Retention Costs, and Asymmetric Delays in a Unique Equilibrium (Section VI.E, Table 7)

Deposit bills, the unique strategic equilibrium (100, 99.8), accounting, mechanical benchmark, terminal settlement, robustness band in opening cash and the two counterfactuals. Command: `python -m exp.exp7`. Files: `exp7_table7.csv`, `exp7_band_summary.csv`, `exp7_counterfactuals.csv`, `exp7_comparison.csv`.

Verdicts: reproduced: 46 (of 46 compared quantities).

| Metric | Paper | Replication | Verdict |
|---|---|---|---|
| c = ln(mu) = 0.5 | 0.5 | 0.5 | reproduced |
| c cross-check with scipy.stats.expon | 0.5 | 0.5 | reproduced |
| h = omega c (million) | 2 | 2 | reproduced |
| nu = psi c | 0.1 | 0.1 | reproduced |
| common interest bill A | 10 | 10 | reproduced |
| additional insured premium A | 0.2 | 0.2 | reproduced |
| complete interim bill A | 10.2 | 10.2 | reproduced |
| h_dep A | 12.2 | 12.2 | reproduced |
| common interest bill B | 10 | 10 | reproduced |
| additional insured premium B | 0.8 | 0.8 | reproduced |
| complete interim bill B | 10.8 | 10.8 | reproduced |
| h_dep B | 12.8 | 12.8 | reproduced |
| best-response A: [0.88 p_B + 12.4] at p_B in {0,50,90} (abs gap) | 0 | 1.4210855e-14 | reproduced |
| best-response B: [0.88 p_A + 11.8] at p_A in {0,50,90} (abs gap) | 0 | 0 | reproduced |
| strategic contraction modulus | 0.88 | 0.88 | reproduced |
| mechanical contraction modulus | 0.8 | 0.8 | reproduced |
| equilibrium p_A | 100 | 100 | reproduced |
| equilibrium p_B | 99.8 | 99.8 | reproduced |
| fixed point reached from the top corner (abs gap) | 0 | 0 | reproduced |
| Bank B receipts | 80 | 80 | reproduced |
| Bank B cash | 112.6 | 112.6 | reproduced |
| Bank B retains (= target 12.8) | 12.8 | 12.8 | reproduced |
| Bank A receipts | 79.84 | 79.84 | reproduced |
| Bank A cash | 112.44 | 112.44 | reproduced |
| Bank A retains | 12.44 | 12.44 | reproduced |
| Bank A reserve target | 12.216 | 12.216 | reproduced |
| Bank A slack | 0.224 | 0.224 | reproduced |
| max feasible early payment A | 100 | 100 | reproduced |
| max feasible early payment B | 100 | 100 | reproduced |
| Bank B withholds | 0.2 | 0.2 | reproduced |
| mechanical payment A | 100 | 100 | reproduced |
| mechanical payment B | 100 | 100 | reproduced |
| final principal unpaid A | 0 | 0 | reproduced |
| final principal unpaid B | 0 | 0 | reproduced |
| closed-form band lower edge | 32.48085 | 32.480851 | reproduced |
| scanned band lower edge (bisection) | 32.48085 | 32.480851 | reproduced |
| scanned band upper edge (grid) | 32.8 | 32.795 | reproduced |
| B withholds 32.8 - e throughout the band (max abs gap) | 0 | 7.1054274e-15 | reproduced |
| counterfactual 20bp at B's insured share: bill of B | 10.4 | 10.4 | reproduced |
| counterfactual 20bp at B's insured share: p_B (full early settlement) | 100 | 100 | reproduced |
| counterfactual 20bp at B's insured share: p_A | 100 | 100 | reproduced |
| counterfactual 40bp at A's insured share: bill of B | 10.4 | 10.4 | reproduced |
| counterfactual 40bp at A's insured share: p_B (full early settlement) | 100 | 100 | reproduced |
| counterfactual 40bp at A's insured share: p_A | 100 | 100 | reproduced |
| B still withholds when the reserve released is below 0.2 (all grid points) | 1 | 1 | reproduced |
| B pays in full when the reserve released is at least 0.2 | 1 | 1 | reproduced |

## Experiment 8: Verification of the Strategic Repayment Rule: Critical-Fractile Retention, Withholding Wedge, and Confidence Amplification (Propositions 4-6, Section III.B Example)

Single-bank checks of the best response regimes, the withholding example, the Proposition 5 wedge condition, Proposition 6 amplification and cross-partial, the scale-family example and the GPD critical quantile. Command: `python -m exp.exp8`. File: `exp8_comparison.csv`.

Verdicts: reproduced: 32 (of 32 compared quantities).

| Metric | Paper | Replication | Verdict |
|---|---|---|---|
| c(1.44, 0.25) | 0.3817805 | 0.38178046 | reproduced |
| h = omega c | 7.6356 | 7.6356092 | reproduced |
| nu = psi c | 0.286335 | 0.28633535 | reproduced |
| best response matches zero/interior/full regimes on 731 grid points (mismatches) | 0 | 0 | reproduced |
| B at e + z < 0 is zero (e = -30, z = 10) | 0 | 0 | reproduced |
| full receipts: a | 125 | 125 | reproduced |
| full receipts: B | 1 | 1 | reproduced |
| z = 65: a | 110 | 110 | reproduced |
| z = 65: H | 11.931 | 11.930639 | reproduced |
| z = 65: payment | 98.069 | 98.069361 | reproduced |
| z = 65: strategic withholding | 1.931 | 1.9306394 | reproduced |
| z = 65: Phi (mechanical payment fraction) | 1 | 1 | reproduced |
| z = 65: a - p_bar = 10 < H (deviation condition holds) | 1 | 1 | reproduced |
| Proposition 5 [z=65, e=45]: wedge d > 0 as predicted (1 = yes) | 1 | 1 | reproduced |
| Proposition 5 [z=65, e=55 (a - p_bar > H)]: wedge d > 0 as predicted (1 = yes) | 1 | 1 | reproduced |
| Proposition 5 [z=80, e=45]: wedge d > 0 as predicted (1 = yes) | 1 | 1 | reproduced |
| Proposition 5 [a<p_bar, delta<chi (e=10, z=65)]: wedge d > 0 as predicted (1 = yes) | 1 | 1 | reproduced |
| Proposition 5 [a<p_bar, delta>=chi (mu=1)]: wedge d > 0 as predicted (1 = yes) | 1 | 1 | reproduced |
| d(p_bar B)/dz in the interior regime = 1 + nu | 1.2863353 | 1.2863353 | reproduced |
| dB/ds_j = (1 + nu) L_ji/p_bar | 0.3859006 | 0.3859006 | reproduced |
| dB/dm_i = (1 + nu) z_bar/p_bar (z_i = m_i z_bar_i) | 1.0290683 | 1.0290683 | reproduced |
| payoff cross-partial: analytic vs finite difference (relative gap) | 0 | 4.8759748e-08 | reproduced |
| payoff cross-partial nonnegative on a grid of R (1 = yes) | 1 | 1 | reproduced |
| scale family: kappa at full receipts | 20 | 20 | reproduced |
| scale family: kappa when debtor pays 60 | 30 | 30 | reproduced |
| scale family: expected need at full receipts (unit-mean exponential) | 20 | 20 | reproduced |
| scale family: expected need when debtor pays 60 | 30 | 30 | reproduced |
| pass-through eta = psi E[Y] | 0.5 | 0.5 | reproduced |
| c = (mu^xi - 1)/xi vs scipy genpareto/expon (max abs gap over grid) | 0 | 2.220446e-15 | reproduced |
| c(e^{1/2}, 0) | 0.5 | 0.5 | reproduced |
| first-order condition chi S(c) = delta at R* = kappa c (abs gap) | 0 | 5.4210109e-20 | reproduced |
| dV/dR = chi S(R/kappa) (relative gap) | 0 | 2.0749456e-09 | reproduced |

## Deviations from the paper

- Data: the paper uses no market data; all experiments run on its synthetic networks, so no data-source substitution is involved.
- Experiment 5: the baseline private deferral cost is not stated explicitly; it is taken as d_1^priv = delta - k = chi/1.44 - 0.00010, which is the decomposition delta = d^priv + k of the baseline calibration. Only k_1 varies; the pledge is not changed.
- Experiment 3: "first pair" and "second pair" are taken to be banks 1-2 and banks 3-4 in the matrix ordering of Table 3.
- Experiment 1: the paper does not specify the starting conjectures of the adjustment illustration beyond "below/above the thresholds"; the code uses a grid of conjectures on each side of the thresholds and synchronous best-response updates.
- Experiment 2: Table 2's zeta columns are mapped to pass-through caps as zeta = 0.25/eta-bar at p_bar/z_bar = 1.25 (Figure 1 caption). The additional wirings used for the wiring-independence check (complete, ring, random doubly-stochastic with a fixed seed) are illustrative; the paper does not list them. Axis ranges and styling of Figure 1 are not specified by the paper.
- Experiment 7: the opening-cash grid used to confirm the robustness band and the grid of reserve reductions for the stability counterfactual are not specified in the paper; the closed-form band edge is also reported. The paper gives no numeric lambda^dep, so the stability margin is tested directly as the reserve released versus the 0.2 million bill gap.
- Experiment 8: the single-bank example reuses the margin-window dealer calibration (xi = 0.25, mu = 1.44, omega = 20, psi = 0.75); the paper reports h and nu to 4-6 digits, so the unrounded values (h = 7.63561, nu = 0.286335) are used in the code and compared at the paper's precision. The cross-partial of the payoff is verified against a mixed finite difference of the net payoff and its closed form; the paper gives no numeric value for it.

## Not reproduced

Nothing to report: every quantity compared with the paper is reproduced. The paper's empirical-motivation calibrations that are cited only as context (the SVB UK deposit book, quoted CD spreads and the September 2019 repo rate) are not inputs to any computation and are not separately reproduced.
