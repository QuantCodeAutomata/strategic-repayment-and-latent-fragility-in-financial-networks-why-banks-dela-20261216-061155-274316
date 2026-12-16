"""Unit tests of the src/ components on the paper's small examples."""

import numpy as np
import pytest
from scipy import stats

from data.generate_synthetic import (concentrated_wiring, diversified_wiring, margin_window_network,
                                     rewiring_network, six_bank_network)
from src import config, deposits, frontier
from src.clearing import (best_response, enumerate_equilibria, extremal_equilibria, feedback_matrices,
                          fixed_point_residual, mechanical_fixed_points, spectral_radius)
from src.gpd import critical_quantile, gpd_survival
from src.interventions import gross_early_payments, injection_cutoff
from src.reporting import verdict
from src.single_bank import best_response as sb_best_response
from src.single_bank import payment_derivative_wrt_receipts, withholding


def test_critical_quantile_matches_scipy_and_paper_value() -> None:
    assert critical_quantile(1.44, 0.25) == pytest.approx(0.3817805, abs=1e-7)
    for xi in (0.1, 0.25, 0.5):
        for mu in (1.2, 2.0, 4.0):
            assert critical_quantile(mu, xi) == pytest.approx(stats.genpareto(c=xi).ppf(1 - 1 / mu), rel=1e-9)
    assert critical_quantile(np.exp(0.5), 0.0) == pytest.approx(0.5)
    assert critical_quantile(0.9, 0.25) == 0.0


def test_gpd_survival_limits() -> None:
    assert gpd_survival(1.0, 0.0) == pytest.approx(np.exp(-1.0))
    assert gpd_survival(0.0, 0.25) == 1.0


def test_margin_window_has_three_equilibria() -> None:
    net = margin_window_network()
    eq = enumerate_equilibria(net)
    assert len(eq) == 3
    eq = eq[np.argsort(eq[:, 0])]
    assert np.allclose(eq[0], [0, 0, 1, 0.6], atol=1e-9)
    assert np.allclose(eq[1][:2], [0.4237, 0.4219], atol=1e-4)
    assert np.allclose(eq[2], 1.0)
    for s in eq:
        assert fixed_point_residual(net, s) < 1e-9
    assert gross_early_payments(net, eq[0]) == pytest.approx(22.0)
    assert gross_early_payments(net, eq[2]) == pytest.approx(255.0)


def test_extremal_equilibria_bracket_all_equilibria() -> None:
    net = margin_window_network()
    low, high = extremal_equilibria(net)
    for s in enumerate_equilibria(net):
        assert np.all(s >= low - 1e-9) and np.all(s <= high + 1e-9)


def test_mechanical_clearing_unique_full_payment() -> None:
    net = margin_window_network()
    fp = mechanical_fixed_points(net)
    assert len(fp) == 1 and np.allclose(fp[0], 1.0)
    M0, _, _ = feedback_matrices(net)
    assert spectral_radius(M0) == pytest.approx(np.sqrt(95 / 115 * 100 / 110), abs=1e-9)


def test_rewiring_counts_equilibria() -> None:
    assert len(enumerate_equilibria(rewiring_network(diversified_wiring()))) == 3
    assert len(enumerate_equilibria(rewiring_network(concentrated_wiring()))) == 9


def test_six_bank_unique_equilibrium_below_unit_radius() -> None:
    net = six_bank_network()
    M0, M, _ = feedback_matrices(net)
    assert spectral_radius(M0) < spectral_radius(M) < 1
    assert len(enumerate_equilibria(net)) == 1


def test_injection_cutoff_dealer_one() -> None:
    assert injection_cutoff(margin_window_network(), 0) == pytest.approx(10.0673, abs=1e-3)


def test_best_response_is_isotone() -> None:
    net = margin_window_network()
    rng = np.random.default_rng(0)
    for _ in range(50):
        s = rng.random(4)
        t = np.minimum(1.0, s + rng.random(4) * 0.3)
        assert np.all(best_response(net, t) >= best_response(net, s) - 1e-12)


def test_coexistence_interval_and_frontier() -> None:
    lo, hi = frontier.coexistence_interval(100.0, 80.0, 20.0, 1.44, 0.25, 1.0)
    assert (lo, hi) == pytest.approx((27.636, 30.542), abs=1e-3)
    assert frontier.mu_min_closed_form(0.0, 0.5) == pytest.approx(np.exp(0.5))
    assert frontier.mu_min_closed_form(0.5, 0.25) == pytest.approx(frontier.mu_min_numeric(0.5, 0.25), abs=1e-7)
    assert frontier.band_width(100.0, 80.0, 20.0, 1.44, 0.25, 0.75) == 0.0


def test_single_bank_withholding_example() -> None:
    c = float(critical_quantile(1.44, 0.25))
    h, nu = 20 * c, 0.75 * c
    out = withholding(45.0, 65.0, 100.0, h, nu, 80.0)
    assert out["payment"] == pytest.approx(98.069, abs=1e-3)
    assert out["withheld"] == pytest.approx(1.931, abs=1e-3)
    assert withholding(45.0, 80.0, 100.0, h, nu, 80.0)["B"] == 1.0
    assert sb_best_response(-50.0, 10.0, 100.0, h, nu, 80.0) == 0.0
    assert payment_derivative_wrt_receipts(45.0, 65.0, 100.0, h, nu, 80.0, 1e-6) == pytest.approx(1 + nu, abs=1e-5)


def test_deposit_pair_fixed_point() -> None:
    bills = (deposits.deposit_bill(0.0020, 0.4), deposits.deposit_bill(0.0040, 0.8))
    assert [b["bill"] for b in bills] == pytest.approx([10.2, 10.8])
    bills = (bills[0]["bill"], bills[1]["bill"])
    p = np.asarray(deposits.solve_pair(bills))
    assert p == pytest.approx([100.0, 99.8], abs=1e-6)
    assert np.allclose(deposits.solve_pair(bills, mechanical=True), [100.0, 100.0])


@pytest.mark.parametrize("paper,ours,expected", [(1.0, 1.0, "reproduced"), (1.0, 1.3, "partially reproduced"),
                                                 (1.0, 3.0, "not reproduced")])
def test_verdict_thresholds(paper: float, ours: float, expected: str) -> None:
    assert verdict(paper, ours, 3) == expected
