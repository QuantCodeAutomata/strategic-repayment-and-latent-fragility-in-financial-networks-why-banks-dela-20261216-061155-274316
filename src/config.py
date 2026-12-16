"""All experiment parameters (module-level constants).

Monetary amounts are in millions of pounds unless stated otherwise.
Source tags: "Sec." refers to sections of the paper.
"""

import numpy as np

# ----------------------------------------------------------------------------
# Numerical tolerances
# ----------------------------------------------------------------------------
FIXED_POINT_TOL = 1e-9  # sup-norm residual ||s - B(s)||, dimensionless; not specified in the paper
DEDUP_TOL = 1e-7  # tolerance for treating two equilibria as identical; not specified in the paper
REGIME_TOL = 1e-10  # slack in zero/interior/full regime inequalities; not specified in the paper
ITER_MAX = 100000  # cap on monotone-iteration steps; not specified in the paper

# ----------------------------------------------------------------------------
# Common calibration (Sec. VI.A)
# ----------------------------------------------------------------------------
REPO_RATE_P99 = 0.09  # September 2019 repo 99th percentile, annual rate (Sec. VI.A)
RESERVE_RATE = 0.021  # reserve rate, annual (Sec. VI.A)
DAYS_PER_YEAR = 360  # day-count convention (Sec. VI.A)
CHI = (REPO_RATE_P99 - RESERVE_RATE) / DAYS_PER_YEAR  # one-day emergency funding premium per uncovered pound
LATE_RATE_K = 0.00010  # contractual late rate, per pound of deferred principal (one basis point, Sec. VI.A)
PLEDGE_RATE = 0.00020  # pledged cash as a share of p_bar_i (two basis points, Sec. VI.A)
COST_RATIO_MU = 1.44  # chi / delta for the dealers (Sec. VI.A)
GPD_SHAPE_XI = 0.25  # generalised Pareto shape of the funding-need shock (Sec. VI.A)
PSI_DEALER = 0.75  # scale pass-through of missed receipts, dealers (Sec. VI.A)

# ----------------------------------------------------------------------------
# Exp 1 / 5 / 6: four-bank margin-window network (Sec. VI.A)
# Order: Dealer 1, Dealer 2, correspondent, client bank. Rows are debtors.
# ----------------------------------------------------------------------------
MARGIN_L_AA = np.array([[0, 100, 0, 0], [95, 0, 0, 10], [10, 0, 0, 0], [0, 0, 0, 0]], dtype=float)  # internal liabilities
MARGIN_L_OUT = np.array([15.0, 5.0, 0.0, 20.0])  # obligations to outside creditors
MARGIN_E = np.array([22.0, 32.0, 15.0, 12.0])  # unrestricted opening cash
MARGIN_OMEGA = np.array([20.0, 30.0, 10.0, 10.0])  # GPD scale (baseline funding need)
MARGIN_PSI = np.array([PSI_DEALER, PSI_DEALER, 0.0, 0.0])  # scale pass-through
MARGIN_MU = np.array([COST_RATIO_MU, COST_RATIO_MU, 1.0, 1.0])  # chi/delta_i; 1 => delta_i = chi, mechanical
MARGIN_X_CONT = np.array([100.0, 80.0, 0.0, 10.0])  # date-1 continuation cash (Sec. VI.A)
MARGIN_PAPER_C = 0.3817805  # reported c (Sec. VI.A)
MARGIN_PAPER_NU = 0.2863353  # reported nu (Sec. VI.A)
MARGIN_PAPER_GAMMA = (-0.024674, -0.073518)  # reported intercepts (Appendix F.A)
MARGIN_PAPER_BETA = (1.062625, 1.169396)  # reported slopes (Appendix F.A)

# Exp 1 reported outputs (Table 1 and Sec. VI.A text)
EXP1_PAPER_FRACTIONS = np.array([[0.000, 0.000, 0.600], [0.424, 0.422, 0.811], [1.000, 1.000, 1.000]])  # Table 1
EXP1_PAPER_GROSS = np.array([22.00, 121.35, 255.00])  # Table 1, early payments
EXP1_PAPER_LATE_INTEREST = np.array([23.30, 13.36, 0.00])  # Table 1, thousands of pounds
EXP1_PAPER_PAYOFF_SUM = np.array([-69.60, -43.42, -7.99])  # Sec. VI.A, thousands of pounds
EXP1_PAPER_THRESHOLD_D1 = 0.423673  # Sec. VI.A, Dealer 1 threshold under b1 o b2
EXP1_PAPER_THRESHOLD_D2 = 0.421924  # Sec. VI.A, Dealer 2 threshold under b2 o b1
EXP1_PAPER_CROSSING_SLOPE = 1.243  # Sec. VI.A, beta1*beta2
EXP1_PAPER_RHO_MECH = 0.867  # Sec. VI.A, mechanical feedback radius
EXP1_PAPER_DELAYED = 233.0  # Sec. VI.A, delayed payments at the freeze
EXP1_PAPER_GAMMA0 = 1.5  # freeze margin Gamma_0 = max_i g_i
EXP1_ADJ_STARTS_BELOW = (0.10, 0.30, 0.42)  # conjectures below x*; the paper only says "below"
EXP1_ADJ_STARTS_ABOVE = (0.43, 0.50, 0.90)  # conjectures above x*; the paper only says "above"
EXP1_ADJ_STEPS = 400  # synchronous-update horizon; not specified in the paper

# ----------------------------------------------------------------------------
# Exp 2: homogeneous directed networks (Corollary 13, Proposition 11, Table 2, Figure 1)
# ----------------------------------------------------------------------------
HOM_P_BAR = 100.0  # outgoing obligations per bank (Sec. VI.A)
HOM_Z_BAR = 80.0  # incoming claims per bank (Sec. VI.A)
HOM_OMEGA = 20.0  # baseline funding-need scale (Sec. VI.A)
HOM_MU = 1.44  # chi/delta (Sec. VI.A)
HOM_XI = 0.25  # GPD shape (Sec. VI.A)
HOM_CAPS = (0.5, 0.75, 1.0, 1.5, 2.0)  # pass-through caps eta-bar (Sec. VI.A)
TABLE2_XI = (0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8)  # Table 2 rows, GPD shapes
TABLE2_ZETA = (0.5, 0.25, 1.0 / 6.0, 0.125)  # Table 2 columns (0.500, 0.250, 0.167, 0.125)
FIG1_CAPS = (0.5, 1.0, 1.5, 2.0)  # Figure 1 curves
FIG1_RATIO = 1.25  # Figure 1, p_bar / z_bar
FIG1_ZETA_SHADED = 0.25  # Figure 1, shaded viable region
FIG1_XI_GRID = (0.0, 0.8, 161)  # Figure 1 x-axis (start, stop, points); not specified in the paper
EXP2_WIRING_SEEDS = (11, 23, 37)  # seeds of random doubly-stochastic wirings; not specified in the paper
EXP2_E_GRID = (10.0, 40.0, 601)  # common external cash grid (start, stop, points) for coexistence checks
EXP2_PAPER_INTERVAL = (27.636, 30.542)  # coexistence interval at xi=0.25, cap 1
EXP2_PAPER_BANDS = {0.5: None, 0.75: None, 1.0: 2.907, 1.5: 14.360, 2.0: 25.814}  # max e-band widths (None = no band)
EXP2_PAPER_XI_CUTOFF = {0.5: None, 0.75: 0.1029, 1.0: 0.3582, 1.5: 0.5904, 2.0: 0.6990}  # upper xi cut-offs
# Table 2 (Corollary 13 notes): reported mu_min at xi = 0 and xi = 0.5
EXP2_PAPER_TABLE2_XI0 = (1.649, 1.284, 1.182, 1.133)
EXP2_PAPER_TABLE2_XI05 = (2.250, 1.563, 1.361, 1.266)

# ----------------------------------------------------------------------------
# Exp 3: diversified vs concentrated four-bank networks (Table 3, Appendix F.B)
# ----------------------------------------------------------------------------
REWIRE_E = 19.0  # common external cash (Sec. VI.A)
REWIRE_OMEGA = 20.0  # funding-need scale (Sec. VI.A)
REWIRE_ETA = 0.5  # pass-through; psi = eta * (1 - xi) = 0.375 (Sec. VI.A)
REWIRE_XI = 0.25  # GPD shape (Sec. VI.A)
REWIRE_MU = 1.44  # chi/delta (Sec. VI.A)
REWIRE_OUT = 10.0  # obligation to the outside creditor per bank (Sec. VI.A)
DIVERSIFIED_LINK = 30.0  # each bank owes 30 to each other bank (Sec. VI.A)
CONCENTRATED_L_AA = np.array([[0, 89.5, 0.5, 0], [89.5, 0, 0, 0.5], [0, 0.5, 0, 89.5], [0.5, 0, 89.5, 0]])  # Table 3 notes
REWIRE_START = np.array([0.62, 0.62, 0.41, 0.41])  # common cash-feasible conjecture (Sec. VI.A)
REWIRE_PAPER_INTERVAL = (17.636, 20.521)  # coexistence interval
REWIRE_PAPER_THRESHOLD = 0.5271  # uniform interior threshold
REWIRE_PAPER_G = -0.015207  # common intercept
REWIRE_PAPER_M = 1.028851  # strategic row sum
REWIRE_PAPER_PAIR_THRESHOLDS = (0.6573, 0.4103)  # pair threshold with the other pair at 0 / at 1
REWIRE_PAPER_FIRST_UPDATE_DIV = (0.4786, 0.5507)  # first update, diversified network
REWIRE_PAPER_FIRST_UPDATE_CONC = (0.6215, 0.4078)  # first update, concentrated network
REWIRE_PAPER_COUNTS = (3, 9, 6)  # equilibria diversified, concentrated, nonuniform concentrated
REWIRE_ADJ_STEPS = 500  # synchronous-update horizon; not specified in the paper

# ----------------------------------------------------------------------------
# Exp 4: six-bank tiered network (Sec. VI.B, Table 4, Appendix F.C)
# ----------------------------------------------------------------------------
TIER_L_AA = np.array([
    [0, 90, 0, 0, 14, 10],
    [74, 0, 35, 27, 0, 0],
    [0, 56, 0, 0, 0, 0],
    [0, 34, 0, 0, 0, 0],
    [27, 0, 0, 0, 0, 0],
    [18, 0, 0, 0, 0, 0],
], dtype=float)  # internal liabilities, debtors in rows (eq. 69)
TIER_L_OUT = np.array([46.0, 44.0, 24.0, 21.0, 18.0, 12.0])  # obligations to outside creditors
TIER_E = np.array([100.0, 18.0, 32.0, 22.0, 30.0, 20.0])  # early cash
TIER_XI = 0.5  # GPD shape (Sec. VI.B)
TIER_OMEGA = np.array([40.0, 36.0, 41.0, 20.0, 15.0, 15.0])  # GPD scales
TIER_PSI = np.array([0.0, 0.35, 0.50, 0.25, 0.0, 0.0])  # scale pass-through
TIER_C = np.array([0.0, 0.2, 0.4, 0.1, 0.0, 0.0])  # retention quantiles c_i
TIER_X_CONT = 170.0  # continuation cash per bank
TIER_PAPER_RHO = (0.714, 0.755)  # feedback radii (mechanical, strategic)
TIER_PAPER_MECH_PAYMENTS = np.array([160.0, 180.0, 67.0, 49.0, 44.0, 30.0])
TIER_PAPER_STRAT_FRACTIONS = (0.873213, 0.565937, 0.790749)  # banks 2, 3, 4
TIER_PAPER_STRAT_PAYMENTS = np.array([160.0, 157.18, 45.27, 43.49, 44.0, 30.0])
TIER_PAPER_FEASIBLE_PAYMENTS = np.array([160.0, 166.58, 62.56, 45.58, 44.0, 30.0])
TIER_PAPER_WITHHELD = np.array([0.0, 9.40, 17.29, 2.09, 0.0, 0.0])
TIER_PAPER_TOTALS = (530.00, 479.94)  # mechanical / strategic total early payments
TIER_PAPER_SHORTFALL_PCT = (3.64, 12.74)
TIER_PAPER_ESR = (9.10, 5.23, 3.87)  # ESR, direct withholding, capacity loss (percentage points)
TIER_PAPER_MARGINAL = {2: 1.917, 3: 2.436, 4: 2.268, 5: 1.000}  # marginal gross-payment effect per pound (bank number -> value)
TIER_INTERIOR_BANKS = (2, 3, 4, 5)  # banks (1-based) in the fixed interior regime for the marginal effects

# ----------------------------------------------------------------------------
# Exp 5: behavioural interventions (Sec. VI.A, VI.C, VI.D, Appendix F.A)
# ----------------------------------------------------------------------------
LATE_CHARGE_GRID_BP = (1.0, 2.0, 101)  # k_1 scan (start, stop, points) in basis points; Sec. VI.A range
LATE_CHARGE_PLEDGE_LIMIT_BP = 2.0  # pledge limit C_i = 0.00020 p_bar_i, in basis points
PHI_GRID = (0.0, 0.2, 201)  # recovery fraction scan (start, stop, points); not specified in the paper
PHI_REPORT = 0.06  # recovery fraction at which the radius is reported (Sec. VI.C)
EXP5_PAPER_K1_ZERO_BP = 1.03846  # zero-core boundary
EXP5_PAPER_K1_UNIQUE_BP = 1.14293  # uniqueness boundary
EXP5_PAPER_ELL = 0.062869  # ell = -gamma_2 / beta_2
EXP5_PAPER_PHI_ZERO = 0.029868  # zero-repayment boundary
EXP5_PAPER_PHI_UNIQUE = 0.055153  # uniqueness boundary
EXP5_PAPER_RADIUS_AT_6PCT = 1.063
EXP5_PAPER_PHI_RADIUS_ONE = 0.132395

# ----------------------------------------------------------------------------
# Exp 6: injections, upstream comparison and prefunding (Sec. VI.D, Tables 5-6)
# ----------------------------------------------------------------------------
INJECTION_BUDGET = 10.25  # budget used in Table 5
INJECTION_TOL = 1e-7  # bisection tolerance on budgets; the paper reports cut-offs to 5 digits
INJECTION_INFINITE = 1.0e6  # budget standing in for "unbounded" when testing for an infinite cut-off
PAPER_Q_D1 = 10.06730  # Dealer 1 injection cut-off
PAPER_Q_D2 = 10.64109  # Dealer 2 injection cut-off
PAPER_TABLE5_D1 = (1.000, 1.000, 255.00)  # fractions and early payments at 10.25 at Dealer 1
PAPER_TABLE5_D2 = (0.000, 0.020, 24.36)  # fractions and early payments at 10.25 at Dealer 2
UP_E = np.array([28.0, 29.0, 18.0])  # three-bank network cash: Dealer 1, Dealer 2, Bank 3
UP_DEALER_OWE = 80.0  # each dealer owes this to the other
UP_DEALER_OUT = 20.0  # each dealer owes this to an outside creditor
UP_BANK3_OWE = 5.0  # Bank 3 owes this to Dealer 1
UP_BANK3_TARGET = 16.0  # Bank 3 reserve target
UP_OMEGA_DEALER = 20.0  # dealer funding-need scale
UP_BUDGETS = (2.5, 3.0)  # budgets compared in Sec. VI.D
UP_PAPER_CUTOFFS = {"bank3": 2.255, "dealer1": 2.900, "dealer2": 2.904}  # Sec. VI.D (F.B: 2.90031, 2.90429)
UP_PAPER_GROSS = (2.0, 205.0)  # gross early settlement before / after 3 at Bank 3
PREFUND_AMOUNT = 8.0  # equal prefunding per link (Table 6)
PREFUND_LINKS = ((0, 1), (1, 0), (2, 0), (1, 3))  # (debtor j, creditor i), zero-based: 1->2, 2->1, 3->1, 2->4
PREFUND_PAPER_8 = (24.40, 255.00, 22.00, 30.00)  # Table 6, early payments with 8 prefunded
PREFUND_PAPER_FULL = (255.00, 255.00, 22.00, 30.00)  # Table 6, early payments with full prefunding
PREFUND_PAPER_CUTOFFS = {"2->1": 7.826, "1->2": 8.272}
PREFUND_PAPER_RHO_8 = 1.067  # rho(M) with 8 prefunded on 2 -> 1
PREFUND_PAPER_SAVING = 0.22  # "about 22% less upfront cash"

# ----------------------------------------------------------------------------
# Exp 7: matched commercial banks (Sec. VI.E, Table 7)
# ----------------------------------------------------------------------------
DEP_E = 32.6  # opening cash per bank
DEP_P_BAR = 100.0  # obligations due at the early cut-off
DEP_Z_BAR = 80.0  # reciprocal interbank claim
DEP_OMEGA = 4.0  # non-deposit funding-need scale
DEP_PSI = 0.20  # scale pass-through
DEP_MU = float(np.exp(0.5))  # chi/delta = exp(1/2), Exp(1) shock (xi = 0)
DEP_COHORT = 250.0  # one-year deposit cohort maturing in the window
DEP_RATE = 0.04  # common deposit rate
DEP_G_MAT = 0.025  # share of each book maturing (Sec. VI.E)
DEP_INSURED_SHARE = (0.4, 0.8)  # insured share of the cohort: Bank A, Bank B
DEP_PREMIUM = (0.0020, 0.0040)  # additional annual premium on insured principal: Bank A, Bank B
DEP_CONT_CASH = 80.0  # gross continuation cash per bank
DEP_PAPER_BILLS = (10.2, 10.8)
DEP_PAPER_EQUILIBRIUM = (100.0, 99.8)
DEP_PAPER_MODULUS = (0.88, 0.80)  # strategic / mechanical contraction modulus
DEP_PAPER_BAND_LOW = 32.48085  # lower end of the robustness band (eq. 76)
DEP_PAPER_BAND_HIGH = 32.8
DEP_PAPER_SLACK_A = 0.224
DEP_BAND_GRID = (20.0, 33.5, 2701)  # opening-cash scan (start, stop, points); not specified in the paper
DEP_RELEASE_GRID = (0.0, 0.05, 0.1, 0.15, 0.19, 0.2, 0.25, 0.3)  # reserve reductions of Bank B tested; not in the paper

# ----------------------------------------------------------------------------
# Exp 8: single-bank verification (Propositions 4-6, Sec. III.B example)
# ----------------------------------------------------------------------------
EX8_P_BAR = 100.0  # obligations
EX8_Z_BAR = 80.0  # claims
EX8_E = 45.0  # opening cash
EX8_Z_SHORT = 65.0  # receipts when counterparties miss payments
EX8_H = 7.6356  # reported reserve intercept
EX8_NU = 0.286335  # reported amplification
EX8_PAPER_WITHHOLD = 1.931  # strategic withholding
EX8_PAPER_H_AT_SHORT = 11.931  # desired reserve at z = 65
EX8_PAPER_P_AT_SHORT = 98.069  # payment at z = 65
EX8_SCALE_OWED = 80.0  # scale-family example: claim owed
EX8_SCALE_OMEGA = 20.0  # baseline scale
EX8_SCALE_PSI = 0.5  # scale pass-through
EX8_SCALE_PAID = 60.0  # debtor pays 60 of 80
EX8_MU_GRID = (1.05, 5.0, 40)  # mu grid (start, stop, points) in (1, 5]
EX8_XI_VALUES = (0.0, 0.1, 0.25, 0.5)  # shapes checked against scipy.stats
EX8_FD_STEP = 1e-6  # finite-difference step; not specified in the paper
