"""Rewiring at fixed bank-level totals: diversified vs concentrated four-bank networks (Table 3, Appendix F.B)."""

import numpy as np
import pandas as pd

from data.generate_synthetic import diversified_wiring, concentrated_wiring, rewiring_network
from src import config
from src.clearing import (best_response, enumerate_equilibria, feedback_matrices, fixed_point_residual,
                          iterate_operator, mechanical_fixed_points, spectral_radius)
from src.frontier import coexistence_interval
from src.reporting import compare_row, save_table


def is_uniform(s: np.ndarray) -> bool:
    """True when all four banks have the same payment fraction."""
    return bool(np.max(s) - np.min(s) < 1e-7)


def run() -> dict[str, pd.DataFrame]:
    """Compute Table 3 quantities for both wirings and save comparison and equilibrium tables."""
    rows: list[dict] = []
    add = lambda metric, paper, ours, dec=3: rows.append(compare_row("exp3", metric, paper, float(ours), dec))
    nets = {"diversified": rewiring_network(diversified_wiring()), "concentrated": rewiring_network(concentrated_wiring())}
    p, z = 100.0, 90.0
    lo, hi = coexistence_interval(p, z, config.REWIRE_OMEGA, config.REWIRE_MU, config.REWIRE_XI, config.REWIRE_ETA)
    add("coexistence interval lower end", config.REWIRE_PAPER_INTERVAL[0], lo)
    add("coexistence interval upper end", config.REWIRE_PAPER_INTERVAL[1], hi)
    eq_rows, all_eqs = [], {}
    for name, net in nets.items():
        assert np.allclose(net.pbar, 100.0) and np.allclose(net.zbar, 90.0)
        M0, M, g = feedback_matrices(net)
        add(f"{name}: rho(M_0)", 0.9, spectral_radius(M0))
        add(f"{name}: intercept g", config.REWIRE_PAPER_G, g[0], 6)
        m = M[0].sum()
        add(f"{name}: strategic row sum m", config.REWIRE_PAPER_M, m, 6)
        add(f"{name}: uniform threshold x*", config.REWIRE_PAPER_THRESHOLD, -g[0] / (m - 1.0), 4)
        mech = mechanical_fixed_points(net)
        assert len(mech) == 1 and np.allclose(mech[0], 1.0)
        add(f"{name}: unique mechanical full payment at e=19 (number of fixed points)", 1.0, len(mech), 0)
        eqs = enumerate_equilibria(net)
        all_eqs[name] = eqs
        for s in eqs:
            assert fixed_point_residual(net, s) < 1e-9
            eq_rows.append({"network": name, **{f"s{i + 1}": s[i] for i in range(4)}, "uniform": is_uniform(s)})
        n_nonuniform = sum(not is_uniform(s) for s in eqs)
        add(f"{name}: number of equilibria", config.REWIRE_PAPER_COUNTS[0] if name == "diversified" else
            config.REWIRE_PAPER_COUNTS[1], len(eqs), 0)
        add(f"{name}: number of nonuniform equilibria", 0 if name == "diversified" else config.REWIRE_PAPER_COUNTS[2],
            n_nonuniform, 0)

    conc = nets["concentrated"]
    nu = conc.nu[0]
    A, D = 0.895 * (1.0 + nu), 0.005 * (1.0 + nu)
    g0 = feedback_matrices(conc)[2][0]
    add("concentrated: pair threshold, other pair at 0", config.REWIRE_PAPER_PAIR_THRESHOLDS[0], -(g0 + D * 0) / (A - 1), 4)
    add("concentrated: pair threshold, other pair at 1", config.REWIRE_PAPER_PAIR_THRESHOLDS[1], -(g0 + D * 1) / (A - 1), 4)
    ec = all_eqs["concentrated"]
    has = lambda target: any(np.allclose(s, target, atol=1e-4) for s in ec)
    x = config.REWIRE_PAPER_PAIR_THRESHOLDS[0]
    add("concentrated contains (1,1,0,0)", 1.0, has([1, 1, 0, 0]), 0)
    add("concentrated contains (0,0,0.6573,0.6573)", 1.0, has([0, 0, x, x]), 0)

    dyn = []
    for name, net in nets.items():
        s0 = config.REWIRE_START
        s1 = best_response(net, s0)
        limit = iterate_operator(lambda s: best_response(net, s), s0, tol=1e-12, max_iter=config.REWIRE_ADJ_STEPS * 100)
        dyn.append({"network": name, "first_update_pair1": s1[0], "first_update_pair2": s1[2],
                    **{f"limit_s{i + 1}": limit[i] for i in range(4)}})
        paper = config.REWIRE_PAPER_FIRST_UPDATE_DIV if name == "diversified" else config.REWIRE_PAPER_FIRST_UPDATE_CONC
        add(f"{name}: first update, first pair", paper[0], s1[0], 4)
        add(f"{name}: first update, second pair", paper[1], s1[2], 4)
    div_limit = np.array([dyn[0][f"limit_s{i + 1}"] for i in range(4)])
    conc_limit = np.array([dyn[1][f"limit_s{i + 1}"] for i in range(4)])
    add("diversified: limit is complete freeze (max |s|)", 0.0, np.abs(div_limit).max(), 6)
    add("concentrated: limit is (1,1,0,0) (max abs deviation)", 0.0, np.abs(conc_limit - [1, 1, 0, 0]).max(), 6)

    out = {"exp3_comparison": pd.DataFrame(rows), "exp3_equilibria": pd.DataFrame(eq_rows),
           "exp3_dynamics": pd.DataFrame(dyn)}
    for name, df in out.items():
        save_table(df, name)
    return out


if __name__ == "__main__":
    pd.set_option("display.width", 200, "display.max_rows", 200)
    tables = run()
    print(tables["exp3_equilibria"].round(4).to_string(index=False))
    print(tables["exp3_dynamics"].round(4).to_string(index=False))
    print(tables["exp3_comparison"].round(6).to_string(index=False))
