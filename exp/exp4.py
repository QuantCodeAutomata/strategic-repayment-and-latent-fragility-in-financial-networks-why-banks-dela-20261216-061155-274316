"""Six-bank tiered network: unique-equilibrium payment amplification and withholding decomposition (Sec. VI.B, Table 4)."""

import numpy as np
import pandas as pd

from data.generate_synthetic import six_bank_network
from src import config
from src.clearing import (enumerate_equilibria, feedback_matrices, fixed_point_residual, iterate_operator,
                          mechanical_fixed_points, mechanical_response, best_response, spectral_radius)
from src.interventions import marginal_gross_effect_of_cash
from src.payoffs import (feasible_payments, marginal_cash_multipliers, payments, strategic_vs_mechanical,
                         terminal_unpaid, withheld_amounts)
from src.reporting import compare_row, save_table


def run() -> dict[str, pd.DataFrame]:
    """Compute Table 4 quantities, the ESR decomposition and marginal cash effects."""
    net = six_bank_network()
    M0, M, g = feedback_matrices(net)
    rows: list[dict] = []
    add = lambda metric, paper, ours, dec=2: rows.append(compare_row("exp4", metric, paper, float(ours), dec))

    add("p_bar total", 550.0, net.pbar.sum(), 2)
    add("rho(M_0) mechanical", config.TIER_PAPER_RHO[0], spectral_radius(M0), 3)
    add("rho(M) strategic", config.TIER_PAPER_RHO[1], spectral_radius(M), 3)
    for i, (h, nu) in enumerate(zip([0, 7.2, 16.4, 2, 0, 0], [0, 0.07, 0.2, 0.025, 0, 0])):
        assert abs(net.h[i] - h) < 1e-9 and abs(net.nu[i] - nu) < 1e-9

    mech = mechanical_fixed_points(net)
    assert len(mech) == 1
    s_en = iterate_operator(lambda s: mechanical_response(net, s), np.zeros(6))
    assert np.allclose(s_en, mech[0], atol=1e-7)
    eqs = enumerate_equilibria(net)
    assert len(eqs) == 1, "the six-bank network has a unique strategic equilibrium"
    s_g = eqs[0]
    assert fixed_point_residual(net, s_g) < 1e-10
    assert np.allclose(s_g, iterate_operator(lambda s: best_response(net, s), np.ones(6)), atol=1e-7)

    p_en, p_g, p_feas = payments(net, s_en), payments(net, s_g), feasible_payments(net, s_g)
    w = withheld_amounts(net, s_g)
    dec = strategic_vs_mechanical(net, s_g, s_en)
    names = [f"bank {i + 1}" for i in range(6)]
    table4 = pd.DataFrame({"bank": names, "p_bar": net.pbar, "mechanical_payment": p_en, "strategic_payment": p_g,
                           "feasible_at_strategic_inflows": p_feas, "withheld": w,
                           "unpaid_principal_date1": terminal_unpaid(net, s_g, np.full(6, config.TIER_X_CONT))})
    for i in range(6):
        add(f"{names[i]}: mechanical payment", config.TIER_PAPER_MECH_PAYMENTS[i], p_en[i])
        add(f"{names[i]}: strategic payment", config.TIER_PAPER_STRAT_PAYMENTS[i], p_g[i])
        add(f"{names[i]}: feasible at strategic inflows", config.TIER_PAPER_FEASIBLE_PAYMENTS[i], p_feas[i])
        add(f"{names[i]}: withheld", config.TIER_PAPER_WITHHELD[i], w[i])
    for k, i in enumerate((1, 2, 3)):
        add(f"s_{i + 1} strategic fraction", config.TIER_PAPER_STRAT_FRACTIONS[k], s_g[i], 6)
    add("total mechanical payments", config.TIER_PAPER_TOTALS[0], p_en.sum())
    add("total strategic payments", config.TIER_PAPER_TOTALS[1], p_g.sum())
    add("mechanical shortfall (%)", config.TIER_PAPER_SHORTFALL_PCT[0], 100 - dec["rr_mechanical"])
    add("strategic shortfall (%)", config.TIER_PAPER_SHORTFALL_PCT[1], 100 - dec["rr_strategic"])
    add("total withheld", 28.77, w.sum())
    add("ESR (points)", config.TIER_PAPER_ESR[0], dec["esr_points"])
    add("direct withholding SWR (points)", config.TIER_PAPER_ESR[1], dec["direct_withholding_points"])
    add("network-induced capacity loss (points)", config.TIER_PAPER_ESR[2], dec["capacity_loss_points"])
    add("ESR - (SWR + capacity loss) identity gap", 0.0, dec["esr_points"] - dec["direct_withholding_points"]
        - dec["capacity_loss_points"], 6)
    add("max unpaid principal at date 1 (X=170)", 0.0, table4["unpaid_principal_date1"].max(), 6)

    interior = [b - 1 for b in config.TIER_INTERIOR_BANKS]
    mult = marginal_cash_multipliers(net, interior)
    fd = [marginal_gross_effect_of_cash(net, b) for b in interior]
    marg = []
    for k, b in enumerate(config.TIER_INTERIOR_BANKS):
        marg.append({"bank": b, "multiplier_eq34": mult[k], "finite_difference": fd[k],
                     "paper": config.TIER_PAPER_MARGINAL[b]})
        add(f"marginal gross payment per pound at bank {b}", config.TIER_PAPER_MARGINAL[b], mult[k], 3)
        add(f"marginal effect (finite difference) at bank {b}", config.TIER_PAPER_MARGINAL[b], fd[k], 3)
    out = {"exp4_comparison": pd.DataFrame(rows), "exp4_table4": table4, "exp4_marginal": pd.DataFrame(marg)}
    for name, df in out.items():
        save_table(df, name)
    return out


if __name__ == "__main__":
    pd.set_option("display.width", 200, "display.max_rows", 200)
    tables = run()
    print(tables["exp4_table4"].round(4).to_string(index=False))
    print(tables["exp4_marginal"].round(4).to_string(index=False))
    print(tables["exp4_comparison"].round(4).to_string(index=False))
