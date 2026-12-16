"""Four-Bank Margin-Window Network: equilibrium multiplicity, latent fragility, adjustment thresholds (Sec. VI.A, Table 1)."""

import numpy as np
import pandas as pd

from data.generate_synthetic import margin_window_network
from src import config
from src.clearing import (dependency_cycles, enumerate_equilibria, extremal_equilibria, feedback_matrices,
                          fixed_point_residual, iterate_operator, mechanical_fixed_points, mechanical_response,
                          spectral_radius)
from src.dealers import composition_limit, composition_thresholds, dealer_coefficients
from src.payoffs import late_interest_thousands, net_payoff_thousands, payments, terminal_unpaid
from src.interventions import gross_early_payments
from src.reporting import compare_row, save_table


def run() -> dict[str, pd.DataFrame]:
    """Compute Table 1 and the associated statements; returns the saved tables."""
    net = margin_window_network()
    M0, M, g = feedback_matrices(net)
    gamma, beta = dealer_coefficients(net)
    rows: list[dict] = []
    add = lambda metric, paper, ours, dec=3: rows.append(compare_row("exp1", metric, paper, float(ours), dec))

    add("c", config.MARGIN_PAPER_C, net.c[0], 6)
    add("nu", config.MARGIN_PAPER_NU, net.nu[0], 6)
    add("h_1", 7.6356, net.h[0], 4)
    add("h_2", 11.4534, net.h[1], 4)
    add("gamma_1", config.MARGIN_PAPER_GAMMA[0], gamma[0], 6)
    add("gamma_2", config.MARGIN_PAPER_GAMMA[1], gamma[1], 6)
    add("beta_1", config.MARGIN_PAPER_BETA[0], beta[0], 6)
    add("beta_2", config.MARGIN_PAPER_BETA[1], beta[1], 6)

    eqs = enumerate_equilibria(net)
    assert len(eqs) == 3, f"expected three equilibria, found {len(eqs)}"
    table1 = []
    for k, s in enumerate(eqs):
        assert fixed_point_residual(net, s) < 1e-9
        gross = gross_early_payments(net, s)
        late = late_interest_thousands(net, s)
        payoff_sum = net_payoff_thousands(net, s, 0) + net_payoff_thousands(net, s, 1)
        table1.append({"equilibrium": ["freeze", "intermediate", "full"][k], "s_dealer1": s[0], "s_dealer2": s[1],
                       "s_correspondent": s[2], "s_client": s[3], "gross_early_payments": gross,
                       "late_interest_thousand": late, "dealer_payoff_sum_thousand": payoff_sum,
                       "unpaid_principal_date1": terminal_unpaid(net, s, config.MARGIN_X_CONT).sum()})
        tag = ["freeze", "intermediate", "full"][k]
        add(f"{tag}: s_dealer1", config.EXP1_PAPER_FRACTIONS[k, 0], s[0])
        add(f"{tag}: s_dealer2", config.EXP1_PAPER_FRACTIONS[k, 1], s[1])
        add(f"{tag}: s_client", config.EXP1_PAPER_FRACTIONS[k, 2], s[3])
        add(f"{tag}: gross early payments", config.EXP1_PAPER_GROSS[k], gross, 2)
        add(f"{tag}: late interest (thousand)", config.EXP1_PAPER_LATE_INTEREST[k], late, 2)
        add(f"{tag}: dealer payoff sum (thousand)", config.EXP1_PAPER_PAYOFF_SUM[k], payoff_sum, 2)
    lo, hi = extremal_equilibria(net)
    assert np.allclose(lo, eqs[0], atol=1e-7) and np.allclose(hi, eqs[-1], atol=1e-7)

    mech_fp = mechanical_fixed_points(net)
    assert len(mech_fp) == 1 and np.allclose(mech_fp[0], 1.0)
    iterated = iterate_operator(lambda s: mechanical_response(net, s), np.zeros(4))
    assert np.allclose(iterated, 1.0, atol=1e-7)
    add("mechanical rho(M_0)", config.EXP1_PAPER_RHO_MECH, spectral_radius(M0), 3)
    add("mechanical rho(M_0) closed form", float(np.sqrt(95 / 115 * 100 / 110)), spectral_radius(M0), 9)

    freeze = eqs[0]
    delayed = float(net.pbar.sum() - payments(net, freeze).sum())
    add("delayed morning payments at freeze", config.EXP1_PAPER_DELAYED, delayed, 2)
    add("share delayed (%)", 91.4, 100 * delayed / net.pbar.sum(), 1)
    add("Gamma_0 = max g_i", config.EXP1_PAPER_GAMMA0, g.max(), 3)
    add("H_1 at freeze", 34.84, net.h[0] + net.nu[0] * 95.0, 2)
    add("H_2 at freeze", 40.09, net.h[1] + net.nu[1] * 100.0, 2)
    max_unpaid = max(r["unpaid_principal_date1"] for r in table1)
    add("max unpaid principal at date 1 (X=(100,80,0,10))", 0.0, max_unpaid, 6)

    thr1, thr2 = composition_thresholds(gamma, beta)
    add("threshold Dealer 1 (b1 o b2)", config.EXP1_PAPER_THRESHOLD_D1, thr1, 6)
    add("threshold Dealer 2 (b2 o b1)", config.EXP1_PAPER_THRESHOLD_D2, thr2, 6)
    add("crossing slope beta1*beta2", config.EXP1_PAPER_CROSSING_SLOPE, beta[0] * beta[1], 3)

    adj = []
    for dealer, thr in ((0, thr1), (1, thr2)):
        for x0 in config.EXP1_ADJ_STARTS_BELOW + config.EXP1_ADJ_STARTS_ABOVE:
            limit = composition_limit(gamma, beta, x0, dealer, config.EXP1_ADJ_STEPS)
            expected = 0.0 if x0 < thr else 1.0
            adj.append({"dealer": dealer + 1, "start": x0, "threshold": thr, "limit": limit, "expected_limit": expected})
            assert abs(limit - expected) < 1e-9, (dealer, x0, limit)
    n_loops = dependency_cycles(net)
    summary = pd.DataFrame([{"n_equilibria": len(eqs), "mechanical_fixed_points": len(mech_fp),
                             "strongly_connected_loops": n_loops, "paper_n_equilibria": 3}])
    out = {"exp1_comparison": pd.DataFrame(rows), "exp1_table1": pd.DataFrame(table1),
           "exp1_adjustment": pd.DataFrame(adj), "exp1_summary": summary}
    for name, df in out.items():
        save_table(df, name)
    return out


if __name__ == "__main__":
    pd.set_option("display.width", 200, "display.max_rows", 200)
    tables = run()
    print(tables["exp1_table1"].round(4).to_string(index=False))
    print(tables["exp1_comparison"].round(6).to_string(index=False))
