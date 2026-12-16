"""Coexistence frontier for homogeneous directed networks with GPD funding needs (Corollary 13, Figure 1, Table 2)."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from data.generate_synthetic import homogeneous_network, homogeneous_wirings
from src import config
from src.clearing import enumerate_equilibria, feedback_matrices, mechanical_fixed_points, spectral_radius
from src.frontier import (band_width, coexistence_interval, mu_min_closed_form, mu_min_numeric, xi_cutoff, zeta)
from src.gpd import critical_quantile, critical_quantile_scipy
from src.reporting import RESULTS_DIR, compare_row, save_table

OUTSIDE = config.HOM_P_BAR - config.HOM_Z_BAR  # obligation to the outside creditor, p_bar - z_bar


def table2() -> pd.DataFrame:
    """Table 2: minimum viable cost ratio mu_min(xi; zeta) (closed form) and its numerical root, plus mu = 1.44 test."""
    rows = []
    for xi in config.TABLE2_XI:
        row: dict = {"xi": xi}
        for z in config.TABLE2_ZETA:
            row[f"mu_min_zeta_{z:.3f}"] = mu_min_closed_form(xi, z)
            row[f"numeric_zeta_{z:.3f}"] = mu_min_numeric(xi, z)
            row[f"viable_at_1.44_zeta_{z:.3f}"] = bool(config.HOM_MU > mu_min_closed_form(xi, z))
        rows.append(row)
    return pd.DataFrame(rows)


def wiring_checks() -> pd.DataFrame:
    """Prop. 11 on several wirings: corner equilibria exist exactly on the stated cash ranges; mechanical clearing is unique."""
    eta = 1.0
    lo, hi = coexistence_interval(config.HOM_P_BAR, config.HOM_Z_BAR, config.HOM_OMEGA, config.HOM_MU, config.HOM_XI, eta)
    grid = np.linspace(*config.EXP2_E_GRID[:2], int(config.EXP2_E_GRID[2]))
    rows = []
    for name, L in homogeneous_wirings().items():
        mismatch, n_both, n_eq_mid, mech_unique = 0, 0, 0, True
        for e in grid:
            net = homogeneous_network(L, e, config.HOM_OMEGA, eta, config.HOM_MU, config.HOM_XI, OUTSIDE)
            eqs = enumerate_equilibria(net)
            has0 = bool(np.any(np.all(eqs < 1e-9, axis=1)))
            has1 = bool(np.any(np.all(eqs > 1 - 1e-9, axis=1)))
            h, nu = net.h[0], net.nu[0]
            pred0 = e <= h + nu * net.zbar[0] + 1e-9
            pred1 = e + net.zbar[0] >= net.pbar[0] + h - 1e-9
            mismatch += int(has0 != pred0 or has1 != pred1)
            n_both += int(has0 and has1)
            if abs(e - 0.5 * (lo + hi)) < 0.5 * (grid[1] - grid[0]):
                n_eq_mid = len(eqs)
            mech_unique &= len(mechanical_fixed_points(net)) == 1
        net = homogeneous_network(L, 29.0, config.HOM_OMEGA, eta, config.HOM_MU, config.HOM_XI, OUTSIDE)
        M0, _, _ = feedback_matrices(net)
        rows.append({"wiring": name, "rho_M0": spectral_radius(M0), "row_sum_M0": M0.sum(axis=1)[0],
                     "mechanical_unique_all_e": mech_unique, "corner_condition_mismatches": mismatch,
                     "grid_points_with_both_corners": n_both, "n_equilibria_at_interval_midpoint": n_eq_mid})
    return pd.DataFrame(rows)


def figure1() -> None:
    """Figure 1: mu_min(xi; zeta) for each cap at p_bar/z_bar = 1.25, viable region for zeta = 0.25, line at mu = 1.44."""
    xis = np.linspace(*config.FIG1_XI_GRID[:2], int(config.FIG1_XI_GRID[2]))
    fig, ax = plt.subplots(figsize=(7, 4.5))
    zeta_shaded = config.FIG1_ZETA_SHADED
    for cap in config.FIG1_CAPS:
        z = zeta(config.FIG1_RATIO, 1.0, cap)
        ax.plot(xis, [mu_min_closed_form(x, z) for x in xis], label=rf"$\bar\eta={cap}$ ($\zeta={z:.3f}$)")
    shaded = np.array([mu_min_closed_form(x, zeta_shaded) for x in xis])
    ax.fill_between(xis, shaded, 3.0, alpha=0.15, color="grey", label=r"viable region, $\zeta=0.25$")
    ax.axhline(config.HOM_MU, ls="--", color="k", label=r"$\mu=1.44$")
    ax.set_ylim(1.0, 3.0)
    ax.set_xlabel(r"GPD shape $\xi$")
    ax.set_ylabel(r"minimum viable cost ratio $\mu_{\min}(\xi;\zeta)$")
    ax.set_title("Coexistence frontier for homogeneous networks (p/z = 1.25)")
    ax.legend(fontsize=8)
    fig.tight_layout()
    RESULTS_DIR.mkdir(exist_ok=True)
    fig.savefig(RESULTS_DIR / "exp2_figure1.png", dpi=150)
    plt.close(fig)


def run() -> dict[str, pd.DataFrame]:
    """Run all Corollary 13 / Table 2 checks and save tables and Figure 1."""
    p, z, om, mu, xi = config.HOM_P_BAR, config.HOM_Z_BAR, config.HOM_OMEGA, config.HOM_MU, config.HOM_XI
    rows: list[dict] = []
    add = lambda metric, paper, ours, dec=3: rows.append(compare_row("exp2", metric, paper, float(ours), dec))

    c = float(critical_quantile(mu, xi))
    add("c(1.44, 0.25)", config.MARGIN_PAPER_C, c, 6)
    assert abs(c - critical_quantile_scipy(mu, xi)) < 1e-12
    lo, hi = coexistence_interval(p, z, om, mu, xi, 1.0)
    add("interval lower end (cap 1)", config.EXP2_PAPER_INTERVAL[0], lo)
    add("interval upper end (cap 1)", config.EXP2_PAPER_INTERVAL[1], hi)

    caps = []
    for cap in config.HOM_CAPS:
        w = band_width(p, z, om, mu, xi, cap)
        cut = xi_cutoff(mu, zeta(p, z, cap))
        pw, pc = config.EXP2_PAPER_BANDS[cap], config.EXP2_PAPER_XI_CUTOFF[cap]
        caps.append({"cap": cap, "zeta": zeta(p, z, cap), "band_width_xi_0.25": w, "xi_cutoff_mu_1.44": cut,
                     "paper_band_width": pw, "paper_xi_cutoff": pc})
        if pw is None:
            add(f"cap {cap}: band width (paper: none)", 0.0, w)
        else:
            add(f"cap {cap}: band width", pw, w)
        if pc is None:
            assert cut is None, "paper reports no coexistence for this cap at mu = 1.44"
        else:
            add(f"cap {cap}: xi cut-off at mu=1.44", pc, cut, 4)
    t2 = table2()
    for z_idx, zv in enumerate(config.TABLE2_ZETA):
        add(f"Table 2 xi=0, zeta={zv:.3f}", config.EXP2_PAPER_TABLE2_XI0[z_idx], t2.iloc[0][f"mu_min_zeta_{zv:.3f}"])
        add(f"Table 2 xi=0.5, zeta={zv:.3f}", config.EXP2_PAPER_TABLE2_XI05[z_idx], t2.iloc[5][f"mu_min_zeta_{zv:.3f}"])
    gap = max(abs(t2[f"mu_min_zeta_{zv:.3f}"] - t2[f"numeric_zeta_{zv:.3f}"]).max() for zv in config.TABLE2_ZETA)
    add("closed form vs numerical root of (1-xi)c = zeta (max abs gap)", 0.0, gap, 8)
    wir = wiring_checks()
    add("max mechanical rho(M_0) over wirings", 0.8, wir["rho_M0"].max(), 6)
    add("corner-condition mismatches over wirings and e grid", 0.0, wir["corner_condition_mismatches"].sum(), 0)
    add("wirings with unique mechanical clearing at every e", float(len(wir)), wir["mechanical_unique_all_e"].sum(), 0)

    figure1()
    out = {"exp2_comparison": pd.DataFrame(rows), "exp2_table2": t2, "exp2_caps": pd.DataFrame(caps),
           "exp2_wirings": wir}
    for name, df in out.items():
        save_table(df, name)
    return out


if __name__ == "__main__":
    pd.set_option("display.width", 200, "display.max_rows", 200, "display.max_columns", 30)
    tables = run()
    print(tables["exp2_comparison"].round(6).to_string(index=False))
    print(tables["exp2_wirings"].to_string(index=False))
