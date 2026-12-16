"""Cash-injection targeting and claim prefunding on the margin-window network (Sec. VI.D, Tables 5 and 6, three-bank comparison)."""

import math

import numpy as np
import pandas as pd

from data.generate_synthetic import margin_window_network, three_bank_network
from src import config
from src.clearing import enumerate_equilibria, feedback_matrices, least_equilibrium, spectral_radius
from src.dealers import dealer_coefficients, unique_full_payment
from src.interventions import (gross_early_payments, group_full_in_least, inject_cash, injection_cutoff,
                               marginal_gross_effect_of_cash, prefund_claim, prefunding_cutoff)
from src.reporting import compare_row, save_table

BANKS = ("Dealer 1", "Dealer 2", "Correspondent", "Client bank")
LINK_NAMES = ("1->2", "2->1", "3->1", "2->4")
SPLIT_GRID = 101  # budget splits between the two dealers scanned for the split-budget infimum; not specified in the paper


def table5(net) -> tuple[pd.DataFrame, list[dict]]:
    """Injection cut-offs Q_j and the least equilibrium at the common budget 10.25 (Table 5)."""
    rows, checks = [], []
    for j, name in enumerate(BANKS):
        q = injection_cutoff(net, j)
        s = least_equilibrium(inject_cash(net, j, config.INJECTION_BUDGET))
        rows.append({"recipient": name, "cutoff_Q": q, "s_dealer1_at_10.25": s[0], "s_dealer2_at_10.25": s[1],
                     "gross_early_payments_at_10.25": gross_early_payments(net, s)})
    df = pd.DataFrame(rows)
    paper_q = (config.PAPER_Q_D1, config.PAPER_Q_D2)
    for j in range(2):
        checks.append(compare_row("exp6", f"Q_{BANKS[j]}", paper_q[j], df.loc[j, "cutoff_Q"], 4))
    for j in (2, 3):
        checks.append(compare_row("exp6", f"Q_{BANKS[j]} is infinite", 1.0, float(math.isinf(df.loc[j, "cutoff_Q"])), 0))
    for j, paper in ((0, config.PAPER_TABLE5_D1), (1, config.PAPER_TABLE5_D2)):
        for k, label in enumerate(("s_dealer1", "s_dealer2", "gross early payments")):
            col = ("s_dealer1_at_10.25", "s_dealer2_at_10.25", "gross_early_payments_at_10.25")[k]
            checks.append(compare_row("exp6", f"Table 5 {BANKS[j]}: {label} at 10.25", paper[k], df.loc[j, col], 3))
    return df, checks


def closed_form_checks(net) -> list[dict]:
    """Criterion (F.1) and single-dealer cut-offs p_bar_1(-gamma_2/beta_2 - gamma_1), p_bar_2(-gamma_1/beta_1 - gamma_2)."""
    gamma, beta = dealer_coefficients(net)
    cf1 = net.pbar[0] * (-gamma[1] / beta[1] - gamma[0])
    cf2 = net.pbar[1] * (-gamma[0] / beta[0] - gamma[1])
    out = [compare_row("exp6", "closed-form cut-off Dealer 1 (F.1)", config.PAPER_Q_D1, cf1, 4),
           compare_row("exp6", "closed-form cut-off Dealer 2 (F.1)", config.PAPER_Q_D2, cf2, 4)]
    t2 = gamma[1] + config.INJECTION_BUDGET / net.pbar[1]
    out.append(compare_row("exp6", "t_2 at 10.25 injected at Dealer 2", 0.019664, t2, 6))
    # The (F.1) criterion applied to injected networks agrees with the least equilibrium on both sides of each cut-off.
    agree = True
    for j, q_star in ((0, cf1), (1, cf2)):
        for q in (q_star - 1e-3, q_star + 1e-3):
            g, b = dealer_coefficients(inject_cash(net, j, q))
            agree &= unique_full_payment(g, b) == group_full_in_least(inject_cash(net, j, q), (0, 1))
    out.append(compare_row("exp6", "criterion (F.1) agrees with least equilibrium around both cut-offs", 1.0, float(agree), 0))
    return out


def split_budget_checks(net, q1: float, q2: float) -> list[dict]:
    """No split of a budget below the smaller cut-off ends the freeze; a low equilibrium survives at the infimum."""
    budget = min(q1, q2) - 1e-3
    works = [group_full_in_least(inject_cash(inject_cash(net, 0, w * budget), 1, (1 - w) * budget), (0, 1))
             for w in np.linspace(0.0, 1.0, SPLIT_GRID)]
    gamma, beta = dealer_coefficients(net)
    exact = (net.pbar[0] * (-gamma[1] / beta[1] - gamma[0]), net.pbar[1] * (-gamma[0] / beta[0] - gamma[1]))
    j = int(np.argmin(exact))
    at_inf = enumerate_equilibria(inject_cash(net, j, exact[j]))
    return [compare_row("exp6", "no split of a budget below min cut-off restores full payment", 1.0, float(not any(works)), 0),
            compare_row("exp6", "low equilibrium still exists at the infimum (number of equilibria > 1)", 1.0,
                        float(len(at_inf) > 1), 0)]


def marginal_checks(net) -> list[dict]:
    """Marginal gross morning payment per pound at the freeze: client one-for-one, dealers and correspondent flat."""
    freeze = least_equilibrium(net)
    assert np.allclose(freeze[:2], 0.0)
    vals = [marginal_gross_effect_of_cash(net, j) for j in range(4)]
    return [compare_row("exp6", f"marginal pound at the freeze: {BANKS[j]}", paper, vals[j], 3)
            for j, paper in enumerate((0.0, 0.0, 0.0, 1.0))]


def three_bank_checks() -> tuple[pd.DataFrame, list[dict]]:
    """Cut-offs for unique full payment in the core and the budgets 2.5 and 3 (Sec. VI.D, Appendix F.B)."""
    net = three_bank_network()
    nu = float(net.nu[0])
    s0 = least_equilibrium(net)
    names = ("Dealer 1", "Dealer 2", "Bank 3")
    cut = {n: injection_cutoff(net, j) for j, n in enumerate(names)}
    checks = [compare_row("exp6", "three-bank baseline gross early payment of Bank 3", 2.0, net.pbar[2] * s0[2], 3),
              compare_row("exp6", "three-bank cut-off Bank 3", config.UP_PAPER_CUTOFFS["bank3"], cut["Bank 3"], 3),
              compare_row("exp6", "three-bank cut-off Dealer 1", config.UP_PAPER_CUTOFFS["dealer1"], cut["Dealer 1"], 3),
              compare_row("exp6", "three-bank cut-off Dealer 2", config.UP_PAPER_CUTOFFS["dealer2"], cut["Dealer 2"], 3),
              compare_row("exp6", "Bank 3 cut-off = Dealer 1 cut-off / (1 + nu)", cut["Dealer 1"] / (1 + nu), cut["Bank 3"], 5),
              compare_row("exp6", "dealer slope m = 0.8 (1 + nu)", 1.029068, 0.8 * (1 + nu), 6)]
    rows = []
    for budget in config.UP_BUDGETS:
        for j, n in enumerate(names):
            s = least_equilibrium(inject_cash(net, j, budget))
            rows.append({"budget": budget, "recipient": n, "core_restored": bool(np.all(s[:2] >= 1 - 1e-9)),
                         "s_dealer1": s[0], "s_dealer2": s[1], "s_bank3": s[2], "gross_early_payments": gross_early_payments(net, s)})
    df = pd.DataFrame(rows)
    at25 = df[df.budget == 2.5].set_index("recipient")["core_restored"]
    checks.append(compare_row("exp6", "at 2.5 only the upstream injection restores the core", 1.0,
                              float(at25["Bank 3"] and not at25["Dealer 1"] and not at25["Dealer 2"]), 0))
    up3 = df[(df.budget == 3.0) & (df.recipient == "Bank 3")].iloc[0]
    checks.append(compare_row("exp6", "3 at Bank 3: Bank 3 pays in full", 1.0, up3["s_bank3"], 3))
    checks.append(compare_row("exp6", "gross early settlement before 3 at Bank 3", config.UP_PAPER_GROSS[0],
                              gross_early_payments(net, s0), 3))
    checks.append(compare_row("exp6", "gross early settlement after 3 at Bank 3", config.UP_PAPER_GROSS[1],
                              up3["gross_early_payments"], 3))
    return df, checks


def prefunding_tables(net) -> tuple[pd.DataFrame, list[dict]]:
    """Table 6: early payments and rho(M) with 8 and full prefunding of each internal link; cut-offs and savings."""
    rows, checks = [], []
    for (j, i), name in zip(config.PREFUND_LINKS, LINK_NAMES):
        face = float(net.L[j, i])
        rec = {"link": name, "face": face}
        for tag, a in (("8", min(config.PREFUND_AMOUNT, face)), ("full", face)):
            n = prefund_claim(net, j, i, a)
            s = least_equilibrium(n)
            rec[f"early_payments_{tag}"] = gross_early_payments(n, s)
            rec[f"rho_M_{tag}"] = spectral_radius(feedback_matrices(n)[1])
            rec[f"n_equilibria_{tag}"] = len(enumerate_equilibria(n))
            rec[f"client_fraction_{tag}"] = s[3]
        rec["unique_full_at_8"] = bool(rec["n_equilibria_8"] == 1 and rec["early_payments_8"] > 254.99)
        rec["cutoff"] = prefunding_cutoff(net, j, i)
        rows.append(rec)
    df = pd.DataFrame(rows).set_index("link")
    for k, name in enumerate(LINK_NAMES):
        checks.append(compare_row("exp6", f"Table 6 {name}: early payments with 8 prefunded", config.PREFUND_PAPER_8[k],
                                  df.loc[name, "early_payments_8"], 2))
        checks.append(compare_row("exp6", f"Table 6 {name}: early payments with full prefunding",
                                  config.PREFUND_PAPER_FULL[k], df.loc[name, "early_payments_full"], 2))
    checks.append(compare_row("exp6", "rho(M) with 8 prefunded on 2->1", config.PREFUND_PAPER_RHO_8, df.loc["2->1", "rho_M_8"], 3))
    for name in ("1->2", "2->1"):
        checks.append(compare_row("exp6", f"prefunding cut-off {name}", config.PREFUND_PAPER_CUTOFFS[name], df.loc[name, "cutoff"], 3))
    nu = float(net.nu[0])
    q1 = injection_cutoff(net, 0)
    checks.append(compare_row("exp6", "cut-off 2->1 = Q_D1/(1+nu_1)", q1 / (1 + nu), df.loc["2->1", "cutoff"], 5))
    checks.append(compare_row("exp6", "prefunding saving vs direct injection at Dealer 1", config.PREFUND_PAPER_SAVING,
                              1.0 - df.loc["2->1", "cutoff"] / q1, 2))
    for name in ("1->2", "2->1"):
        checks.append(compare_row("exp6", f"full prefunding {name}: rho(M) = 0", 0.0, df.loc[name, "rho_M_full"], 6))
        checks.append(compare_row("exp6", f"full prefunding {name}: unique equilibrium", 1.0, float(df.loc[name, "n_equilibria_full"] == 1), 0))
    base_n = len(enumerate_equilibria(net))
    for name in ("3->1", "2->4"):
        checks.append(compare_row("exp6", f"full prefunding {name} preserves the three dealer-core equilibria", float(base_n),
                                  float(df.loc[name, "n_equilibria_full"]), 0))
    base = least_equilibrium(net)
    checks.append(compare_row("exp6", "prefunding the client's receipt: client fraction one in the freeze", 1.0,
                              df.loc["2->4", "client_fraction_full"], 3))
    mid = enumerate_equilibria(prefund_claim(net, 1, 3, 10.0))
    checks.append(compare_row("exp6", "prefunding the client's receipt: client fraction one in every equilibrium", 1.0,
                              float(np.min(mid[:, 3])), 3))
    assert base[3] < 1.0
    return df.reset_index(), checks


def run() -> dict[str, pd.DataFrame]:
    """Run all parts of Experiment 6 and save the tables."""
    net = margin_window_network()
    t5, checks = table5(net)
    checks += closed_form_checks(net)
    q1, q2 = t5.loc[0, "cutoff_Q"], t5.loc[1, "cutoff_Q"]
    checks += split_budget_checks(net, q1, q2)
    checks += marginal_checks(net)
    three, c3 = three_bank_checks()
    checks += c3
    t6, c6 = prefunding_tables(net)
    checks += c6
    out = {"exp6_table5": t5, "exp6_three_bank": three, "exp6_table6": t6, "exp6_comparison": pd.DataFrame(checks)}
    for name, df in out.items():
        save_table(df, name)
    return out


if __name__ == "__main__":
    pd.set_option("display.width", 220, "display.max_rows", 200, "display.max_colwidth", 90)
    for name, df in run().items():
        print(f"--- {name}")
        print(df.round(5).to_string(index=False))
