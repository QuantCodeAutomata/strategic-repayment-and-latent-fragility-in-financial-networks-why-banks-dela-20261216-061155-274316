"""Single-bank building blocks: best response, withholding wedge, amplification and scale family (Propositions 4-6, Sec. III)."""

import numpy as np

from src.clearing import clip01
from src.gpd import expected_shortfall, gpd_survival


def scale_kappa(omega: float, psi: float, delta_receipts: float) -> float:
    """kappa_i = omega_i + psi_i Delta_i with Delta_i = z_bar_i - z_i (scale family, Sec. II.B)."""
    return omega + psi * delta_receipts


def desired_reserve(h: float, nu: float, z_bar: float, z: float) -> float:
    """H_i = h_i + nu_i (z_bar_i - z_i)."""
    return h + nu * (z_bar - z)


def best_response(e: float | np.ndarray, z: float | np.ndarray, p_bar: float, h: float, nu: float,
                  z_bar: float) -> float | np.ndarray:
    """B_i = clip_[0,1]((e_i + z_i - H_i)/p_bar_i) (Proposition 4); valid also when e_i + z_i < 0."""
    return clip01((np.asarray(e) + np.asarray(z) - desired_reserve(h, nu, z_bar, np.asarray(z))) / p_bar)


def best_response_with_available_cash(e: float, z: float, p_bar: float, h: float, nu: float, z_bar: float) -> float:
    """Same operator written with a_i = max(0, e_i + z_i): clip((a_i - H_i)/p_bar_i)."""
    a = max(0.0, e + z)
    return float(clip01((a - desired_reserve(h, nu, z_bar, z)) / p_bar))


def mechanical_response(e: float, z: float, p_bar: float) -> float:
    """Phi_i = clip_[0,1](a_i/p_bar_i)."""
    return float(clip01(max(0.0, e + z) / p_bar))


def withholding(e: float, z: float, p_bar: float, h: float, nu: float, z_bar: float) -> dict[str, float]:
    """Wedge d_i = Phi_i - B_i and monetary withholding w_i = p_bar_i d_i, with the payment and desired reserve."""
    H = desired_reserve(h, nu, z_bar, z)
    B = best_response(e, z, p_bar, h, nu, z_bar)
    Phi = mechanical_response(e, z, p_bar)
    return {"a": max(0.0, e + z), "H": H, "B": float(B), "payment": p_bar * float(B), "Phi": Phi, "d": Phi - float(B),
            "withheld": p_bar * (Phi - float(B))}


def wedge_condition(e: float, z: float, p_bar: float, kappa: float, mu: float, xi: float) -> bool:
    """Proposition 5: d_i > 0 iff chi G_bar(R^Phi/kappa) > delta, i.e. mu * S_xi(R^Phi/kappa) > 1, R^Phi = [a - p_bar]^+."""
    R_phi = max(0.0, max(0.0, e + z) - p_bar)
    return bool(mu * gpd_survival(R_phi / kappa, xi) > 1.0 + 1e-12)


def payment_derivative_wrt_receipts(e: float, z: float, p_bar: float, h: float, nu: float, z_bar: float,
                                    step: float) -> float:
    """Central finite difference of p_bar B_i in z_i (Proposition 6: equals 1 + nu_i in the interior regime)."""
    up = p_bar * best_response(e, z + step, p_bar, h, nu, z_bar)
    dn = p_bar * best_response(e, z - step, p_bar, h, nu, z_bar)
    return float((up - dn) / (2.0 * step))


def net_payoff(s_i: float, s_j: float, link: float, z_other: float, e: float, p_bar: float, omega: float, psi: float,
               z_bar: float, delta: float, chi: float, xi: float) -> float:
    """U_i^net(s) = -chi E[(kappa Y - R)^+] - delta p_bar (1 - s_i) with receipts z = z_other + link s_j and R = e + z - p_bar s_i."""
    z = z_other + link * s_j
    kappa = scale_kappa(omega, psi, z_bar - z)
    R = e + z - p_bar * s_i
    return float(-chi * expected_shortfall(R, kappa, xi) - delta * p_bar * (1.0 - s_i))


def payoff_cross_partial(R: float, kappa: float, link: float, p_bar: float, chi: float, psi: float, xi: float) -> float:
    """d^2 U/(ds_i ds_j) = chi p_bar L_ji / kappa * f(x) (1 + psi x), x = R/kappa, f(x) = (1 + xi x)^(-1/xi - 1) (Prop. 6)."""
    x = R / kappa
    density = float(gpd_survival(x, xi)) / (1.0 + xi * x)
    return chi * p_bar * link / kappa * density * (1.0 + psi * x)
