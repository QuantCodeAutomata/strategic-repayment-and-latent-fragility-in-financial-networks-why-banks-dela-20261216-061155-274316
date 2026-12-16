"""Behavioural interventions on the margin-window network: funded late charges and early access to arrears (Sec. VI.A, VI.C)."""

import numpy as np
import pandas as pd

from data.generate_synthetic import margin_window_network
from src import config
from src.clearing import enumerate_equilibria
from src.dealers import (boundary_root, dealer_coefficients, dealer_fixed_points, ell, late_charge_closed_form,
                         late_charge_network, recovery_network, unique_full_payment)
from src.reporting import compare_row, save_table

BP = 1e-4  # one basis point as a rate


def late_charge_scan(net) -> pd.DataFrame:
    """Scan k_1 (basis points); dealer-system equilibria counted from the closed-form fixed points and the full network."""
    rows = []
    for k_bp in np.linspace(*config.LATE_CHARGE_GRID_BP[:2], int(config.LATE_CHARGE_GRID_BP[2])):
        n = late_charge_network(net, k_bp * BP)
        gamma, beta = dealer_coefficients(n)
        fp = dealer_fixed_points(gamma, beta)
        rows.append({"k1_bp": k_bp, "gamma_1": gamma[0], "beta_1": beta[0], "n_dealer_equilibria": len(fp),
                     "n_network_equilibria": len(enumerate_equilibria(n)),
                     "zero_equilibrium": bool(np.any(np.all(fp < 1e-12, axis=1))),
                     "unique_full_payment": bool(len(fp) == 1 and np.all(fp[0] > 1 - 1e-12)),
                     "criterion_F1_unique": unique_full_payment(gamma, beta)})
    return pd.DataFrame(rows)


def recovery_scan(net) -> pd.DataFrame:
    """Scan the recovery fraction phi; equilibria of the dealer system and the feedback radius sqrt(beta_1 beta_2)."""
    rows = []
    for phi in np.linspace(*config.PHI_GRID[:2], int(config.PHI_GRID[2])):
        n = recovery_network(net, phi)
        gamma, beta = dealer_coefficients(n)
        fp = dealer_fixed_points(gamma, beta)
        rows.append({"phi": phi, "gamma_1": gamma[0], "gamma_2": gamma[1], "radius": float(np.sqrt(beta[0] * beta[1])),
                     "n_dealer_equilibria": len(fp), "zero_equilibrium": bool(np.any(np.all(fp < 1e-12, axis=1))),
                     "unique_full_payment": bool(len(fp) == 1 and np.all(fp[0] > 1 - 1e-12))})
    return pd.DataFrame(rows)


def run() -> dict[str, pd.DataFrame]:
    """Locate the late-charge and recovery boundaries analytically and verify them by equilibrium enumeration."""
    net = margin_window_network()
    gamma, beta = dealer_coefficients(net)
    rows: list[dict] = []
    add = lambda metric, paper, ours, dec=3: rows.append(compare_row("exp5", metric, paper, float(ours), dec))
    add("gamma_1", config.MARGIN_PAPER_GAMMA[0], gamma[0], 6)
    add("gamma_2", config.MARGIN_PAPER_GAMMA[1], gamma[1], 6)
    add("beta_1", config.MARGIN_PAPER_BETA[0], beta[0], 6)
    add("beta_2", config.MARGIN_PAPER_BETA[1], beta[1], 6)
    add("ell = -gamma_2/beta_2", config.EXP5_PAPER_ELL, ell(gamma, beta), 6)

    # Late charge: closed form vs numerical root of gamma_1(k_1) = target.
    k_zero = late_charge_closed_form(net, 0.0) / BP
    k_unique = late_charge_closed_form(net, ell(gamma, beta)) / BP
    for tag, target, k_cf in (("zero-core", 0.0, k_zero), ("uniqueness", ell(gamma, beta), k_unique)):
        k_num = boundary_root(lambda k: dealer_coefficients(late_charge_network(net, k))[0][0] - target,
                              1.0 * BP, 2.0 * BP) / BP
        add(f"late charge {tag}: closed form vs numerical root (bp, abs gap)", 0.0, abs(k_cf - k_num), 8)
    add("k_1 zero-core boundary (bp)", config.EXP5_PAPER_K1_ZERO_BP, k_zero, 5)
    add("k_1 uniqueness boundary (bp)", config.EXP5_PAPER_K1_UNIQUE_BP, k_unique, 5)
    add("c_1 at zero-core boundary", 32.0 / 91.25, late_charge_network(net, k_zero * BP).c[0], 6)
    scan = late_charge_scan(net)
    below_zero = scan[scan["k1_bp"] <= k_zero - 1e-9]
    above_zero = scan[scan["k1_bp"] > k_zero + 1e-9]
    above_unique = scan[scan["k1_bp"] > k_unique + 1e-9]
    between = scan[(scan["k1_bp"] > k_zero + 1e-9) & (scan["k1_bp"] <= k_unique - 1e-9)]
    add("scan: zero equilibrium exists for all k_1 below zero-core boundary", 1.0, below_zero["zero_equilibrium"].all(), 0)
    add("scan: no zero equilibrium for any k_1 above boundary", 1.0, (~above_zero["zero_equilibrium"]).all(), 0)
    add("scan: full payment unique for all k_1 above uniqueness boundary", 1.0, above_unique["unique_full_payment"].all(), 0)
    add("scan: low-payment equilibrium retained between thresholds", 1.0, (between["n_dealer_equilibria"] > 1).all(), 0)
    add("scan: criterion (F.1) agrees with enumeration", 1.0,
        (scan["criterion_F1_unique"] == scan["unique_full_payment"]).all(), 0)
    add("scan: dealer-system and full-network equilibrium counts agree", 1.0,
        (scan["n_dealer_equilibria"] == scan["n_network_equilibria"]).all(), 0)

    # Arrears recovery.
    def g1(phi: float) -> float:
        return dealer_coefficients(recovery_network(net, phi))[0][0]

    def uniq_gap(phi: float) -> float:
        gm, bt = dealer_coefficients(recovery_network(net, phi))
        return gm[0] + gm[1] / bt[1]

    def radius_minus_one(phi: float) -> float:
        _, bt = dealer_coefficients(recovery_network(net, phi))
        return float(np.sqrt(bt[0] * bt[1]) - 1.0)

    phi_zero = boundary_root(g1, 0.0, 0.1)
    phi_unique = boundary_root(uniq_gap, 0.0, 0.1)
    phi_radius = boundary_root(radius_minus_one, 0.0, 0.2)
    add("phi: zero-repayment boundary", config.EXP5_PAPER_PHI_ZERO, phi_zero, 6)
    add("phi: uniqueness boundary", config.EXP5_PAPER_PHI_UNIQUE, phi_unique, 6)
    add("phi: radius equals one", config.EXP5_PAPER_PHI_RADIUS_ONE, phi_radius, 6)
    gm6, bt6 = dealer_coefficients(recovery_network(net, config.PHI_REPORT))
    add("radius at 6% recovery", config.EXP5_PAPER_RADIUS_AT_6PCT, np.sqrt(bt6[0] * bt6[1]), 3)
    add("full payment unique at 6% recovery", 1.0, len(dealer_fixed_points(gm6, bt6)) == 1, 0)
    add("summary cut-off: funded late charge (bp)", 1.143, k_unique, 3)
    add("summary cut-off: at-par sale (%)", 5.515, 100 * phi_unique, 3)
    rec = recovery_scan(net)
    below, above = rec[rec["phi"] < phi_zero - 1e-9], rec[rec["phi"] > phi_zero + 1e-9]
    add("scan: zero equilibrium iff phi <= zero-repayment boundary", 1.0,
        below["zero_equilibrium"].all() and (~above["zero_equilibrium"]).all(), 0)
    mid = rec[(rec["phi"] > phi_zero + 1e-9) & (rec["phi"] < phi_unique - 1e-9)]
    add("scan: low-payment equilibrium survives between phi thresholds", 1.0, (mid["n_dealer_equilibria"] > 1).all(), 0)
    add("scan: full payment unique above phi uniqueness boundary", 1.0,
        rec[rec["phi"] > phi_unique + 1e-9]["unique_full_payment"].all(), 0)
    add("scan: radius < 1 only above radius boundary", 1.0,
        ((rec["radius"] < 1.0) == (rec["phi"] > phi_radius)).all(), 0)
    add("phi thresholds below nu (affine substitution valid)", 1.0, max(phi_zero, phi_unique, phi_radius) <= net.nu[0], 0)

    out = {"exp5_comparison": pd.DataFrame(rows), "exp5_late_charge_scan": scan, "exp5_recovery_scan": rec,
           "exp5_boundaries": pd.DataFrame([{"k1_zero_core_bp": k_zero, "k1_unique_bp": k_unique, "phi_zero": phi_zero,
                                             "phi_unique": phi_unique, "phi_radius_one": phi_radius}])}
    for name, df in out.items():
        save_table(df, name)
    return out


if __name__ == "__main__":
    pd.set_option("display.width", 200, "display.max_rows", 200)
    tables = run()
    print(tables["exp5_boundaries"].round(6).to_string(index=False))
    print(tables["exp5_comparison"].round(6).to_string(index=False))
