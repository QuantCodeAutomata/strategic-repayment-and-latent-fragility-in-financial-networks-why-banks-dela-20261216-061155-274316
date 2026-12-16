"""Matched commercial banks: deposit composition, retention costs and asymmetric delays in a unique equilibrium (Sec. VI.E, Table 7)."""

import numpy as np
import pandas as pd

from src import config
from src.deposits import (accounting, band_lower_edge, deposit_bill, monetary_response, reserve_parameters, solve_pair,
                          strict_split, terminal_unpaid)
from src.gpd import critical_quantile_scipy
from src.reporting import compare_row, save_table

BANKS = ("A", "B")


def bills_baseline() -> tuple[tuple[float, float], list[dict[str, float]]]:
    """Complete interim bills (10.2, 10.8) from the cohort terms of Table 7."""
    parts = [deposit_bill(config.DEP_PREMIUM[i], config.DEP_INSURED_SHARE[i]) for i in range(2)]
    return (parts[0]["bill"], parts[1]["bill"]), parts


def table7(bills, parts, p, mech) -> pd.DataFrame:
    """Table 7 rows for both banks at the strategic equilibrium."""
    acc = accounting(p, bills)
    unpaid = terminal_unpaid(p, bills)
    rows = []
    for i, name in enumerate(BANKS):
        rows.append({"bank": name, "opening_cash": config.DEP_E, "due_at_early_cutoff": config.DEP_P_BAR,
                     "insured_principal_in_cohort": parts[i]["insured_principal"], "common_interest_bill": parts[i]["interest"],
                     "additional_premium_paid": parts[i]["premium_paid"], "interim_deposit_bill": bills[i],
                     "receipts": acc[i]["receipts"], "cash": acc[i]["cash"], "max_feasible_early_payment": acc[i]["feasible"],
                     "strategic_early_payment": p[i], "retained": acc[i]["retained"], "reserve_target": acc[i]["target"],
                     "slack": acc[i]["slack"], "mechanical_payment": mech[i], "principal_unpaid_final": unpaid[i]})
    return pd.DataFrame(rows)


def counterfactuals(bills) -> pd.DataFrame:
    """Premium 20 bp at B's 80% share; 40 bp at A's 40% share; and B's non-deposit reserve target lowered by r."""
    rows = []
    cases = {"baseline": (config.DEP_PREMIUM[1], config.DEP_INSURED_SHARE[1]),
             "20bp at B's insured share": (config.DEP_PREMIUM[0], config.DEP_INSURED_SHARE[1]),
             "40bp at A's insured share": (config.DEP_PREMIUM[1], config.DEP_INSURED_SHARE[0])}
    for name, (prem, share) in cases.items():
        bill_b = deposit_bill(prem, share)["bill"]
        p = solve_pair((bills[0], bill_b), tol=1e-12)
        rows.append({"case": name, "bill_B": bill_b, "p_A": p[0], "p_B": p[1], "B_withholds": config.DEP_P_BAR - p[1]})
    for r in config.DEP_RELEASE_GRID:
        p = solve_pair((bills[0], bills[1] - r), tol=1e-12)
        rows.append({"case": f"B reserve target lowered by {r}", "bill_B": bills[1] - r, "p_A": p[0], "p_B": p[1],
                     "B_withholds": config.DEP_P_BAR - p[1]})
    return pd.DataFrame(rows)


def robustness_band(bills) -> tuple[pd.DataFrame, float, float]:
    """Scan opening cash; the strict split band and Bank B's withholding 32.8 - e."""
    rows = []
    for e in np.linspace(*config.DEP_BAND_GRID[:2], int(config.DEP_BAND_GRID[2])):
        p = solve_pair(bills, e=e)
        rows.append({"e": e, "p_A": p[0], "p_B": p[1], "split": strict_split(bills, e)})
    scan = pd.DataFrame(rows)
    inside = scan[scan["split"]]
    return scan, float(inside["e"].min()), float(inside["e"].max())


def run() -> dict[str, pd.DataFrame]:
    """Run Experiment 7 and save its tables."""
    bills, parts = bills_baseline()
    c, h, nu = reserve_parameters()
    p = solve_pair(bills)
    mech = solve_pair(bills, mechanical=True)
    rows: list[dict] = []
    add = lambda metric, paper, ours, dec=3: rows.append(compare_row("exp7", metric, paper, float(ours), dec))

    add("c = ln(mu) = 0.5", 0.5, c)
    add("c cross-check with scipy.stats.expon", 0.5, critical_quantile_scipy(config.DEP_MU, 0.0))
    add("h = omega c (million)", 2.0, h)
    add("nu = psi c", 0.10, nu)
    for i, name in enumerate(BANKS):
        add(f"common interest bill {name}", 10.0, parts[i]["interest"], 1)
        add(f"additional insured premium {name}", (0.2, 0.8)[i], parts[i]["premium_paid"], 1)
        add(f"complete interim bill {name}", config.DEP_PAPER_BILLS[i], bills[i], 1)
        add(f"h_dep {name}", (12.2, 12.8)[i], h + bills[i], 1)
    # Monetary best responses: p_A = min{100, [0.88 p_B + 12.4]^+}, p_B = min{100, [0.88 p_A + 11.8]^+}.
    probe = np.array([0.0, 50.0, 90.0])
    ba = np.array([monetary_response(x, bills[0]) for x in probe])
    bb = np.array([monetary_response(x, bills[1]) for x in probe])
    add("best-response A: [0.88 p_B + 12.4] at p_B in {0,50,90} (abs gap)", 0.0, np.abs(ba - np.minimum(100, 0.88 * probe + 12.4)).max(), 9)
    add("best-response B: [0.88 p_A + 11.8] at p_A in {0,50,90} (abs gap)", 0.0, np.abs(bb - np.minimum(100, 0.88 * probe + 11.8)).max(), 9)
    modulus = config.DEP_Z_BAR / config.DEP_P_BAR * (1 + nu)
    add("strategic contraction modulus", config.DEP_PAPER_MODULUS[0], modulus, 2)
    add("mechanical contraction modulus", config.DEP_PAPER_MODULUS[1], config.DEP_Z_BAR / config.DEP_P_BAR, 2)
    add("equilibrium p_A", config.DEP_PAPER_EQUILIBRIUM[0], p[0], 1)
    add("equilibrium p_B", config.DEP_PAPER_EQUILIBRIUM[1], p[1], 1)
    # Uniqueness: iteration from the top corner (100, 100) reaches the same point as iteration from (0, 0).
    top = np.full(2, config.DEP_P_BAR)
    for _ in range(2000):
        top = np.array([monetary_response(top[1], bills[0]), monetary_response(top[0], bills[1])])
    add("fixed point reached from the top corner (abs gap)", 0.0, np.abs(top - p).max(), 9)
    acc = accounting(p, bills)
    add("Bank B receipts", 80.0, acc[1]["receipts"], 2)
    add("Bank B cash", 112.6, acc[1]["cash"], 1)
    add("Bank B retains (= target 12.8)", 12.8, acc[1]["retained"], 1)
    add("Bank A receipts", 79.84, acc[0]["receipts"], 2)
    add("Bank A cash", 112.44, acc[0]["cash"], 2)
    add("Bank A retains", 12.44, acc[0]["retained"], 2)
    add("Bank A reserve target", 12.216, acc[0]["target"], 3)
    add("Bank A slack", config.DEP_PAPER_SLACK_A, acc[0]["slack"], 3)
    add("max feasible early payment A", 100.0, acc[0]["feasible"], 1)
    add("max feasible early payment B", 100.0, acc[1]["feasible"], 1)
    add("Bank B withholds", 0.2, config.DEP_P_BAR - p[1], 1)
    add("mechanical payment A", 100.0, mech[0], 1)
    add("mechanical payment B", 100.0, mech[1], 1)
    unpaid = terminal_unpaid(p, bills)
    add("final principal unpaid A", 0.0, unpaid[0], 1)
    add("final principal unpaid B", 0.0, unpaid[1], 1)

    scan, low, high = robustness_band(bills)
    exact_low = (32.2 + 0.88 * 32.8) / 1.88
    add("closed-form band lower edge", config.DEP_PAPER_BAND_LOW, exact_low, 5)
    add("scanned band lower edge (bisection)", config.DEP_PAPER_BAND_LOW, band_lower_edge(bills), 5)
    add("scanned band upper edge (grid)", config.DEP_PAPER_BAND_HIGH, high, 1)
    inside = scan[scan["split"]]
    add("B withholds 32.8 - e throughout the band (max abs gap)", 0.0,
        np.abs((config.DEP_P_BAR - inside["p_B"]) - (32.8 - inside["e"])).max(), 8)

    cf = counterfactuals(bills)
    cfm = cf.set_index("case")
    for name in ("20bp at B's insured share", "40bp at A's insured share"):
        add(f"counterfactual {name}: bill of B", 10.4, cfm.loc[name, "bill_B"], 1)
        add(f"counterfactual {name}: p_B (full early settlement)", 100.0, cfm.loc[name, "p_B"], 3)
        add(f"counterfactual {name}: p_A", 100.0, cfm.loc[name, "p_A"], 3)
    release = cf[cf["case"].str.startswith("B reserve")].copy()
    release["r"] = release["case"].str.extract(r"([\d.]+)$").astype(float)
    below = release[release["r"] < 0.2 - 1e-9]
    add("B still withholds when the reserve released is below 0.2 (all grid points)", 1.0, (below["B_withholds"] > 1e-9).all(), 0)
    add("B pays in full when the reserve released is at least 0.2", 1.0,
        (release[release["r"] >= 0.2 - 1e-9]["B_withholds"] < 1e-9).all(), 0)

    out = {"exp7_comparison": pd.DataFrame(rows), "exp7_table7": table7(bills, parts, p, mech),
           "exp7_counterfactuals": cf, "exp7_band_summary": pd.DataFrame(
               [{"band_low_scan": low, "band_high_scan": high, "band_low_closed_form": exact_low}])}
    for name, df in out.items():
        save_table(df, name)
    return out


if __name__ == "__main__":
    pd.set_option("display.width", 220, "display.max_rows", 200, "display.max_colwidth", 90)
    for name, df in run().items():
        print(f"--- {name}")
        print(df.round(5).to_string(index=False))
