"""Verification of the strategic repayment rule: critical-fractile retention, withholding wedge, confidence amplification
(Propositions 4-6, Sec. III.B example, Appendix C.A)."""

import numpy as np
import pandas as pd

from src import config
from src.gpd import critical_quantile, critical_quantile_scipy, gpd_survival, liquidity_value
from src.single_bank import (best_response, best_response_with_available_cash, desired_reserve, net_payoff,
                             payment_derivative_wrt_receipts, payoff_cross_partial, scale_kappa, wedge_condition,
                             withholding)
from src.reporting import compare_row, save_table

CHI = config.CHI
XI = config.GPD_SHAPE_XI
MU = config.COST_RATIO_MU
OMEGA = config.MARGIN_OMEGA[0]
PSI = config.PSI_DEALER
P, ZB = config.EX8_P_BAR, config.EX8_Z_BAR


def regime_grid(h: float, nu: float) -> tuple[int, int]:
    """Check B against the analytic zero / interior / full regimes on a grid of (e, z), including e + z < 0."""
    bad = total = 0
    for e in np.linspace(-60.0, 150.0, 43):
        for z in np.linspace(0.0, ZB, 17):
            H = desired_reserve(h, nu, ZB, z)
            b = float(best_response(e, z, P, h, nu, ZB))
            if e + z <= H:
                ok = b == 0.0
            elif e + z - H >= P:
                ok = b == 1.0
            else:
                ok = abs(b - (e + z - H) / P) < 1e-12 and 0.0 < b < 1.0
            ok &= abs(b - best_response_with_available_cash(e, z, P, h, nu, ZB)) < 1e-12
            bad += not ok
            total += 1
    return bad, total


def run() -> dict[str, pd.DataFrame]:
    """Run all single-bank checks and save the comparison table."""
    c = float(critical_quantile(MU, XI))
    h, nu = OMEGA * c, PSI * c
    rows: list[dict] = []
    add = lambda metric, paper, ours, dec=3: rows.append(compare_row("exp8", metric, paper, float(ours), dec))

    add("c(1.44, 0.25)", 0.3817805, c, 7)
    add("h = omega c", config.EX8_H, h, 4)
    add("nu = psi c", config.EX8_NU, nu, 6)
    bad, total = regime_grid(h, nu)
    add(f"best response matches zero/interior/full regimes on {total} grid points (mismatches)", 0.0, bad, 0)
    add("B at e + z < 0 is zero (e = -30, z = 10)", 0.0, best_response(-30.0, 10.0, P, h, nu, ZB), 9)

    full = withholding(config.EX8_E, ZB, P, h, nu, ZB)
    short = withholding(config.EX8_E, config.EX8_Z_SHORT, P, h, nu, ZB)
    add("full receipts: a", 125.0, full["a"], 3)
    add("full receipts: B", 1.0, full["B"], 6)
    add("z = 65: a", 110.0, short["a"], 3)
    add("z = 65: H", config.EX8_PAPER_H_AT_SHORT, short["H"], 3)
    add("z = 65: payment", config.EX8_PAPER_P_AT_SHORT, short["payment"], 3)
    add("z = 65: strategic withholding", config.EX8_PAPER_WITHHOLD, short["withheld"], 3)
    add("z = 65: Phi (mechanical payment fraction)", 1.0, short["Phi"], 6)
    add("z = 65: a - p_bar = 10 < H (deviation condition holds)", 1.0, float(short["a"] - P < short["H"]), 0)

    kappa_short = scale_kappa(OMEGA, PSI, ZB - config.EX8_Z_SHORT)
    cases = {"z=65, e=45": (45.0, 65.0, True), "z=65, e=55 (a - p_bar > H)": (55.0, 65.0, False),
             "z=80, e=45": (45.0, 80.0, False), "a<p_bar, delta<chi (e=10, z=65)": (10.0, 65.0, True),
             "a<p_bar, delta>=chi (mu=1)": (10.0, 65.0, False)}
    for name, (e, z, expect) in cases.items():
        mu = 1.0 if "mu=1" in name else MU
        hh, nn = (0.0, 0.0) if mu == 1.0 else (h, nu)
        d = withholding(e, z, P, hh, nn, ZB)["d"]
        pred = wedge_condition(e, z, P, scale_kappa(OMEGA, PSI, ZB - z), mu, XI)
        add(f"Proposition 5 [{name}]: wedge d > 0 as predicted (1 = yes)", 1.0, float(pred == (d > 1e-12) and pred == expect), 0)

    step = config.EX8_FD_STEP
    deriv = payment_derivative_wrt_receipts(config.EX8_E, config.EX8_Z_SHORT, P, h, nu, ZB, step)
    add("d(p_bar B)/dz in the interior regime = 1 + nu", 1.0 + nu, deriv, 5)
    link, others = 30.0, config.EX8_Z_SHORT - 30.0
    dB = (best_response(45.0, others + link * (0.5 + step), P, h, nu, ZB)
          - best_response(45.0, others + link * (0.5 - step), P, h, nu, ZB)) / (2 * step)
    add("dB/ds_j = (1 + nu) L_ji/p_bar", (1.0 + nu) * link / P, dB, 5)
    add("dB/dm_i = (1 + nu) z_bar/p_bar (z_i = m_i z_bar_i)", (1.0 + nu) * ZB / P,
        _derivative_in_multiplier(h, nu, step), 5)

    # Payoff cross-partial against a mixed finite difference of the net payoff (Proposition 6).
    delta = CHI / MU
    sp = dict(link=link, z_other=others, e=45.0, p_bar=P, omega=OMEGA, psi=PSI, z_bar=ZB, delta=delta, chi=CHI, xi=XI)
    hstep = 1e-3
    s_i, s_j = 0.9, 0.5
    f = lambda a, b: net_payoff(a, b, **sp)
    fd = (f(s_i + hstep, s_j + hstep) - f(s_i + hstep, s_j - hstep) - f(s_i - hstep, s_j + hstep)
          + f(s_i - hstep, s_j - hstep)) / (4 * hstep**2)
    z = others + link * s_j
    kap = scale_kappa(OMEGA, PSI, ZB - z)
    analytic = payoff_cross_partial(45.0 + z - P * s_i, kap, link, P, CHI, PSI, XI)
    add("payoff cross-partial: analytic vs finite difference (relative gap)", 0.0, abs(fd - analytic) / abs(analytic), 4)
    nonneg = all(payoff_cross_partial(R, kap, link, P, CHI, PSI, XI) >= 0 for R in np.linspace(0.0, 120.0, 25))
    add("payoff cross-partial nonnegative on a grid of R (1 = yes)", 1.0, float(nonneg), 0)

    kappa_full = scale_kappa(config.EX8_SCALE_OMEGA, config.EX8_SCALE_PSI, 0.0)
    kappa_miss = scale_kappa(config.EX8_SCALE_OMEGA, config.EX8_SCALE_PSI, config.EX8_SCALE_OWED - config.EX8_SCALE_PAID)
    add("scale family: kappa at full receipts", 20.0, kappa_full, 3)
    add("scale family: kappa when debtor pays 60", 30.0, kappa_miss, 3)
    add("scale family: expected need at full receipts (unit-mean exponential)", 20.0, kappa_full * 1.0, 3)
    add("scale family: expected need when debtor pays 60", 30.0, kappa_miss * 1.0, 3)
    add("pass-through eta = psi E[Y]", 0.5, config.EX8_SCALE_PSI * 1.0, 3)

    mus = np.linspace(*config.EX8_MU_GRID[:2], int(config.EX8_MU_GRID[2]))
    worst = 0.0
    for xi in config.EX8_XI_VALUES:
        ours = critical_quantile(mus, xi)
        ref = np.array([critical_quantile_scipy(m, xi) for m in mus])
        worst = max(worst, float(np.max(np.abs(ours - ref))))
    add("c = (mu^xi - 1)/xi vs scipy genpareto/expon (max abs gap over grid)", 0.0, worst, 9)
    add("c(e^{1/2}, 0)", 0.5, critical_quantile(np.exp(0.5), 0.0), 7)
    # First-order condition chi * S(R*/kappa) = delta at R* = H and closed-form liquidity value derivative.
    kap0 = OMEGA
    foc = CHI * float(gpd_survival(c, XI)) - CHI / MU
    add("first-order condition chi S(c) = delta at R* = kappa c (abs gap)", 0.0, abs(foc), 12)
    R = 12.0
    numeric = (liquidity_value(R + 1e-6, kap0, CHI, XI) - liquidity_value(R - 1e-6, kap0, CHI, XI)) / 2e-6
    add("dV/dR = chi S(R/kappa) (relative gap)", 0.0, abs(numeric - CHI * float(gpd_survival(R / kap0, XI))) / CHI, 6)

    out = {"exp8_comparison": pd.DataFrame(rows)}
    for name, df in out.items():
        save_table(df, name)
    return out


def _derivative_in_multiplier(h: float, nu: float, step: float) -> float:
    """dB_i/dm_i where m_i is the share of the incoming claims z_bar_i received, z_i = m_i z_bar_i (Prop. 6), at m_i = 0.8."""
    B = lambda m: float(best_response(config.EX8_E, m * ZB, P, h, nu, ZB))
    return (B(0.8 + step) - B(0.8 - step)) / (2 * step)


if __name__ == "__main__":
    pd.set_option("display.width", 220, "display.max_rows", 200, "display.max_colwidth", 100)
    for name, df in run().items():
        print(f"--- {name}")
        print(df.round(6).to_string(index=False))
