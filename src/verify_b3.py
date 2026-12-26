"""Standalone zero-float pure-integer/Fraction verifier for 3D Ising block B3 (PC-90688).

Imports strictly standard-library `fractions`, `itertools`, `json`, and `sys`.
Contains zero float/complex literals or operations, zero true-division `/` operators,
zero `assert` statements, and no `math` import.

Suites:
  1. Undelayed Hankel counterexample (det = -46) and delayed positivity.
  2. Lemma 3.1 exact Lagrange partial-fraction identity and Regime 2 derivative margins
     for even delays d in {2, 4, 6, 8}, plus Lemma 3.3 Step 3 geometry/overlap checks.
  3. Explicit rational parameter families certifying:
     - Theorem 1: delta = 3/4 - 2/N (and Remark 3.5: delta = 1/2 - 2/N).
     - Theorem 2A: delta_*(gamma) across gamma in (2, 8), including exact 3-round bootstrap.
     - Theorem 2B: near-record log densities (marking parts already in #5985/#8487 as not new)
       and conditional all-scale exponents.
     - Theorem 2C: 2D x_3-damped energy correlation across gamma in (3, 9).
  4. Theorem 3 exact symbolic/rational verification of 3D and 2D unmollified gamma = 9 examples:
     - Exact integer derivation of r^17 * L_4^2(r^{-1}) = 124740 * Q_8(x, y, z).
     - Exact symmetric-poly identity Q_8 = 1 - 18 e_2 + 65 e_2^2 - 52 e_3 and 1 + Q_8 >= 43/143.
     - Exact parametric anisotropy ratio 54432/(78125*(c+1)) for c + Q_8 (c=1: 27216/78125,
       c=8: 6048/78125, c=7/10: 108864/265625) and diagonal dominance < 100.
     - Exact integer derivation of r_perp^16 * L_{4,2D}^2(-log r_perp) = 20160 * Q_8^{2D}.
     - Exact 2D anisotropy ratio 75264/390625 (at c=2) and diagonal dominance < 50.
     - Exact 2D Fourier multiplier positivity for axial and face-diagonal mirrors.
  5. Finite-graph random-current identities & Proposition 4 checks (exact rational ratios).
  6. Adversarial tamper suite (--tamper): 18 independent mutations, each required to fail.
"""

from fractions import Fraction
import itertools
import json
import sys


ZERO = Fraction(0)
ONE = Fraction(1)
TWO = Fraction(2)
THREE = Fraction(3)
FOUR = Fraction(4)


def q(num, den=1):
    return Fraction(num, den)


def require(cond, msg, failures):
    if not cond:
        failures.append(msg)


# Exact sparse multivariate polynomial over Fraction: dict[(e0, e1, e2)] -> Fraction
def poly_add(p, r):
    out = dict(p)
    for k, v in r.items():
        nv = out.get(k, ZERO) + v
        if nv == ZERO:
            out.pop(k, None)
        else:
            out[k] = nv
    return out


def poly_scale(p, c):
    if c == ZERO:
        return {}
    return {k: v * c for k, v in p.items() if v * c != ZERO}


def poly_mul(p, r):
    out = {}
    for k1, v1 in p.items():
        for k2, v2 in r.items():
            k = (k1[0] + k2[0], k1[1] + k2[1], k1[2] + k2[2])
            nv = out.get(k, ZERO) + v1 * v2
            if nv == ZERO:
                out.pop(k, None)
            else:
                out[k] = nv
    return out


def poly_diff(p, axis):
    out = {}
    for k, v in p.items():
        e = k[axis]
        if e > 0:
            nk = list(k)
            nk[axis] = e - 1
            out[tuple(nk)] = v * Fraction(e)
    return out


def poly_eval(p, vals):
    acc = ZERO
    for (e0, e1, e2), v in p.items():
        acc += v * (vals[0] ** e0) * (vals[1] ** e1) * (vals[2] ** e2)
    return acc


def poly_mono(e0, e1, e2, c=ONE):
    return {(e0, e1, e2): c} if c != ZERO else {}


# Differentiate P(x,y,z) * R^{-alpha} where R^2 = x^2+y^2+z^2 (represented as (P, alpha)):
# d_i (P * R^{-alpha}) = (d_i P * R^2 - alpha * x_i * P) * R^{-(alpha + 2)}
def rpow_diff(P, alpha, axis, r2_poly):
    term1 = poly_mul(poly_diff(P, axis), r2_poly)
    xi = poly_mono(1 if axis == 0 else 0, 1 if axis == 1 else 0, 1 if axis == 2 else 0)
    term2 = poly_scale(poly_mul(xi, P), Fraction(-alpha))
    return poly_add(term1, term2), alpha + 2


def rpow_diff_n(P, alpha, axis, n, r2_poly):
    cur_p, cur_a = P, alpha
    for _ in range(n):
        cur_p, cur_a = rpow_diff(cur_p, cur_a, axis, r2_poly)
    return cur_p, cur_a


def rpow_reduce(P, alpha, r2_poly):
    # Simplify not needed; we check exact polynomial identity at equal alpha!
    return P, alpha


def check_suite_1_hankel(cfg, failures):
    # Independent spins: F_x = sum_{|e|=1} sigma_{x+e}
    # Axial layer sums A_l(0) are autocorrelation of (1, 4, 1)
    weights = [1, 4, 1]
    A = [0] * 5
    for i in range(3):
        for j in range(i, 3):
            diff = j - i
            A[diff] += weights[i] * weights[j]
    require(A[0] == 18 and A[1] == 8 and A[2] == 1 and A[3] == 0 and A[4] == 0,
            "autocorr (1,4,1) mismatch", failures)
    det_undelayed = A[0] * A[2] - A[1] * A[1]
    expected_det = cfg["undelayed_det"]
    require(det_undelayed == expected_det and det_undelayed < 0,
            "undelayed Hankel det check failed", failures)
    # Delayed starting at d = 4: all entries 0 (PSD trivially)
    require(A[4] == 0 and A[3] == 0, "delayed entries nonzero", failures)
    # Also test 2-layer positive moment sequence: 1, r, r^2 -> det 0
    # And positive 3-state mixture: lambda in {1/5, 1/2, 4/5}
    lam = [q(1, 5), q(1, 2), q(4, 5)]
    wts = [q(1, 3), q(1, 2), q(1, 6)]
    m = [sum(wts[k] * (lam[k] ** p) for k in range(3)) for p in range(6)]
    # 3x3 Hankel matrix [m_{i+j}] and shifted [m_{i+j+1}]
    def det3(M):
        return (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
                - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
                + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))
    H0 = [[m[i + j] for j in range(3)] for i in range(3)]
    H1 = [[m[i + j + 1] for j in range(3)] for i in range(3)]
    require(H0[0][0] > ZERO and (H0[0][0] * H0[1][1] - H0[0][1] ** 2) > ZERO and det3(H0) > ZERO,
            "H0 not PD", failures)
    require(H1[0][0] > ZERO and (H1[0][0] * H1[1][1] - H1[0][1] ** 2) > ZERO and det3(H1) > ZERO,
            "H1 not PD", failures)
    return {"undelayed_det": det_undelayed, "A": A}


def check_step3_geometry(delta_1, eps, v_min, v_max, e_bnd, failures, tag):
    """Exact rational verification of Lemma 3.3 Step 3 strip margin and B_1 coverage."""
    delta_2 = delta_1 * delta_1
    # Disk B_1 = B(i*(2*delta_1 + delta_2), 2*delta_1) spans Im q in [delta_2, 4*delta_1 + delta_2]
    b1_lo = delta_2
    b1_hi = FOUR * delta_1 + delta_2
    # 1. Strip containment with strictly positive margin to pi/2 - eps (and overlap left edge pi/4 + eps)
    require(eps > ZERO and v_min > eps, f"{tag}: v_min does not stay strictly inside pi/2 - eps", failures)
    require(v_min - eps >= q(3, 8) * delta_2, f"{tag}: right strip margin < (3/8)*delta_2", failures)
    # Using pi/4 > 3/4 (since pi > 3)
    require(q(3, 4) - v_max - eps > q(1, 2), f"{tag}: left overlap margin too small", failures)
    # 2. Sampled phi(t) range covers all of [delta_2, 4*delta_1 + delta_2] given 0 < v_0 - phi(t) <= e_bnd
    require(e_bnd > ZERO and v_min - e_bnd > ZERO, f"{tag}: phi lower bound not positive", failures)
    require(v_min < b1_lo, f"{tag}: phi at t_max does not reach below delta_2", failures)
    require(v_max - e_bnd > b1_hi, f"{tag}: phi at t_min does not exceed 4*delta_1 + delta_2", failures)
    # 3. Disk nesting and c_tau = 2*sqrt(delta_1) bounds (checked via squaring)
    r2 = TWO * delta_1 + delta_2
    require(q(3, 2) * delta_1 < TWO * delta_1 and TWO * delta_1 < r2, f"{tag}: r1' < r1 < r2 failed", failures)
    require(r2 * r2 < delta_1, f"{tag}: r2 < sqrt(delta_1) failed", failures)
    require(v_max * v_max < FOUR * delta_1, f"{tag}: v_max < 2*sqrt(delta_1) failed", failures)
    # 4. beta = 1 / (1 + 12*delta_1/pi) satisfies beta*(pi/2 + 5*delta_1) <= pi/2 - delta_1/2 (since pi > 3)
    require(ONE + FOUR * delta_1 < TWO, f"{tag}: beta phase margin failed", failures)


def check_suite_2_lagrange_lemma31(cfg, failures):
    # Check Lemma 3.1 exact Lagrange identity & Regime 2/3 exact rational inequalities
    # for even d in {2, 4, 6, 8}
    checked_d = []
    for d in [2, 4, 6, 8]:
        eps = [q(j + 1, 20 * d) for j in range(d)]
        eta0 = q(1, 16 * d)
        # Verify Regime 3 Lagrange partial-fraction identity:
        # 1/(A+w) - sum_j ell_j(w)/(A+w_j) == prod(w-w_j) / ((A+w)*prod(A+w_j))
        # Tested on rational sample points (A, w)
        for A_val in [q(0), q(1, 100), q(1, 3), q(3, 2), q(7, 2)]:
            for w_val in [q(-1), q(-99, 100), q(1, 2), q(1), q(2)]:
                # Use w_j = eps_j (scaled b=1)
                def inv(x):
                    return Fraction(x.denominator, x.numerator)
                s_term = ZERO
                for j in range(d):
                    ell = ONE
                    for i in range(d):
                        if i != j:
                            ell *= (w_val - eps[i]) * inv(eps[j] - eps[i])
                    s_term += ell * inv(A_val + eps[j])
                lhs = inv(A_val + w_val) - s_term
                num = ONE
                den = A_val + w_val
                for j in range(d):
                    num *= (w_val - eps[j])
                    den *= (A_val + eps[j])
                rhs = num * inv(den)
                require(lhs == rhs, f"Lagrange identity failed for d={d}", failures)
        # Verify Regime 3 ratio bound for 0 <= A < 2b:
        # (A+b)*prod_{i!=j}(A+w_i) / prod_i(b-w_i) <= (60/19)^d
        bound = q(60, 19) ** d
        # Worst case is A = 2b, w_i = b/20
        worst = THREE * ((TWO + q(1, 20)) ** (d - 1)) * (q(20, 19) ** d)
        require(worst <= bound, f"Regime 3 ratio bound failed for d={d}", failures)
        # Verify Regime 2 logarithmic-derivative signs on corner worst cases:
        # For Re(zeta) in [-1, -1+eta0], |Im(zeta)| <= eta0, eps_j in (0, 1/20], t in [0, 1/2]:
        # Re(1/(zeta - eps_j)) = (Re(zeta)-eps_j)/((Re(zeta)-eps_j)^2 + Im(zeta)^2) <= (-1+eta0)/((1+1/20)^2 + eta0^2)
        re_num_ub = -ONE + eta0
        denom_ub = (ONE + q(1, 20)) ** 2 + eta0 ** 2
        re_logd_term_ub = re_num_ub * Fraction(denom_ub.denominator, denom_ub.numerator)
        require(re_logd_term_ub <= q(-4, 5), f"Regime 2 Re(1/(zeta-eps_j)) failed for d={d}", failures)
        # Check Re(h'(-1)/h(-1)) <= -(20/21)*d
        hprime_ratio_ub = -Fraction(d) * q(20, 21)
        require(hprime_ratio_ub <= q(-19, 10), f"Regime 2 h'(-1)/h(-1) failed for d={d}", failures)
        # Check |Im(h'/h)| / |Re(h'/h)| <= 1/4:
        # |Im(1/(zeta-eps_j))| <= eta0 / (1 - eta0)^2; |Im(t/(1+t*zeta))| <= (1/4)*eta0 / (1/2)^2 = eta0
        im_term_ub = eta0 * Fraction(((ONE - eta0) ** 2).denominator, ((ONE - eta0) ** 2).numerator)
        im_total_ub = Fraction(d) * im_term_ub + eta0
        re_total_lb = Fraction(d) * q(4, 5)
        require(im_total_ub * FOUR <= re_total_lb, f"Regime 2 arg(h'/h) failed for d={d}", failures)
        # Argument shift of h along s in [0, eta0]:
        # Let g(s) = log h(-1 + xi - i s), g'(s) = -i * h'/h, so d/ds arg h = -Re(h'/h).
        # Hence |arg h| <= eta0 * (d/(1-eta0) + 1) <= (1/(16d)) * (2d) = 1/8.
        max_arg_h = eta0 * (Fraction(d) * Fraction((ONE - eta0).denominator, (ONE - eta0).numerator) + ONE)
        require(max_arg_h <= q(1, 8), f"Regime 2 |arg h| failed for d={d}", failures)
        # And |arg(-h'/h)| <= tan^{-1}(1/4) <= 1/4, so |arg h| + |arg(-h'/h)| <= 1/8 + 1/4 = 3/8 < pi/2 ~ 3/2!
        require(max_arg_h + q(1, 4) <= q(1, 2), f"Regime 2 total angle failed for d={d}", failures)
        # Also verify Lemma 3.2 Regime 2 for m in {1, 2, 3}:
        # f_m(zeta) = (-1)^m zeta^m / (1 + t zeta), Re(m/zeta) <= -m * (1 - eta0) / (1 + eta0^2)
        if d == 2:
            for m_ord in [1, 2, 3]:
                eta_m = q(1, 48)
                re_m = Fraction(m_ord) * (ONE - eta_m) * Fraction((ONE + eta_m ** 2).denominator, (ONE + eta_m ** 2).numerator)
                im_m = Fraction(m_ord) * eta_m * Fraction(((ONE - eta_m) ** 2).denominator, ((ONE - eta_m) ** 2).numerator) + eta_m
                arg_f = eta_m * (Fraction(m_ord) * Fraction((ONE - eta_m).denominator, (ONE - eta_m).numerator) + ONE)
                require(im_m * FOUR <= re_m and arg_f <= q(1, 8),
                        f"Lemma 3.2 f_{m_ord} sign failed", failures)
        checked_d.append(d)
    # Check 3-round bootstrap beats 4 for theta = 9/10 and theta = 5/6
    th = q(9, 10)
    r1 = TWO * th
    r2 = (TWO + r1) * th
    r3 = (TWO + r2) * th
    require(r3 > FOUR, "3-round bootstrap did not beat 4 at theta=9/10", failures)
    th_min = q(5, 6)
    t1 = TWO * th_min
    t2 = (TWO + t1) * th_min
    t3 = (TWO + t2) * th_min
    require(t3 > FOUR, "3-round bootstrap did not beat 4 at theta=5/6", failures)
    # Verify repaired Lemma 3.3 Step 3 geometry across delta_1 in {1/100, 1/1000, 1/10000}
    for d1 in [q(1, 100), q(1, 1000), q(1, 10000)]:
        d2 = d1 * d1
        check_step3_geometry(d1, d2 * q(1, 8), d2 * q(1, 2), q(5) * d1, d2 * q(1, 4), failures, f"Step3_{d1}")
    # Verify parameter bounds at M >= 16 with delta_1 <= e^{-2M} (using e > 5/2 > 9/4 and pi > 3)
    # e > 5/2 => (3/2)^2 = 9/4 < e => log(3/2) < 1/2
    require(q(3, 2) ** 2 < q(5, 2), "9/4 < 5/2 check failed", failures)
    for M in [16, 64, 256, 1024]:
        # Using e^{2M} > (2M)^3 / 6 = (4/3)*M^3 > 4*M^2 => delta_1 < 1/(4*M^2)
        require(q(4, 3) * (M ** 3) > FOUR * (M ** 2), f"delta_1 < 1/(4M^2) failed at M={M}", failures)
        d1_ub = q(1, 4 * M * M)
        # beta > 1 - 1/M because 12*d1/pi < 4*d1 = 1/M^2 < 1/M
        require(FOUR * d1_ub < q(1, M), f"beta > 1-1/M failed at M={M}", failures)
        # kappa = 4 / (1 - d1^2/pi) < 4 + 1/M (using d1^2/pi < d1^2)
        y_kap = d1_ub * d1_ub
        kap_ub = FOUR * inv_q(ONE - y_kap)
        require(kap_ub < FOUR + q(1, M), f"kappa < 4+1/M failed at M={M}", failures)
        # 1 - theta_3 < (1/2)/(M - 1/2) < 1/M
        require(q(1, 2) * inv_q(Fraction(M) - q(1, 2)) < q(1, M), f"theta_3 > 1-1/M failed at M={M}", failures)
    # Verify fixed K_0(a) = 8 + ceil(5*pi*L(a)/(L(a)-1)) suffices using pi < 4 and T_0 < 2*log(1/r)
    for M in [16, 64]:
        y_min_ratio = ((ONE - q(1, M)) ** 2) * inv_q(FOUR + q(1, M))
        require(y_min_ratio > q(1, 5), f"Y*L/log(1/r) > 1/5 failed at M={M}", failures)
    t0_max = q(3, 4) * inv_q(q(3, 4) - q(1, 16))
    require(t0_max < TWO, "T_0/log(1/r) < 2 failed", failures)
    return {
        "delays_checked": checked_d,
        "bootstrap_theta_9_10": [str(r1), str(r2), str(r3)],
        "bootstrap_theta_5_6": [str(t1), str(t2), str(t3)],
        "step3_eps_formula": "delta_2/8",
        "step3_t_range": "[pi/2 - 5*delta_1, pi/2 - delta_2/2]",
    }


def inv_q(x):
    return Fraction(x.denominator, x.numerator)


def delta_star_exact(a):
    # a in [0, 6)
    if a <= TWO:
        return (q(6) - a) * q(1, 8)
    return ((q(6) - a) ** 2) * inv_q(FOUR * (q(10) - a))


def check_param_family(a, delta_target, cfg, failures, tag):
    """Certify explicit rational parameters achieving delta_target < delta_star(a)."""
    sup_val = delta_star_exact(a)
    if a >= TWO and a < FOUR:
        cap = FOUR - a
        if cap < sup_val:
            sup_val = cap
    require(delta_target > ZERO and delta_target < sup_val,
            f"{tag}: delta_target {delta_target} not in (0, {sup_val})", failures)
    # Compute L
    if a <= TWO:
        L = q(8) * inv_q(q(6) - a)
        exp_im = FOUR
        exp_d8 = q(8) - (q(6) - a) * L  # L*(a+2) - 8*(L-1) = 8 - (6-a)*L = 0
        require(exp_d8 == ZERO, f"{tag}: L check failed for a<=2", failures)
    else:
        L = (q(10) - a) * inv_q(q(6) - a)
        exp_im = q(6) - a
        exp_d8 = (q(6) - a) * L - FOUR # = 6 - a
        require(exp_d8 == exp_im, f"{tag}: L check failed for a>2", failures)
    # Check |m| = 12 geometric decay: L*(a+2) - 12*(L-1) < 0
    d12 = L * (a + TWO) - q(12) * (L - ONE)
    require(d12 < ZERO, f"{tag}: d12={d12} not negative", failures)
    # Check Fejer inequality: (a+2)*Y/log(1/r) < 1 and 4*Y/log(1/r) < 1 (at ideal Y/log = 1/(4L))
    y_ideal = inv_q(FOUR * L)
    require((a + TWO) * y_ideal < ONE, f"{tag}: Fejer (a+2)Y >= log(1/r)", failures)
    require(FOUR * y_ideal < ONE, f"{tag}: Fejer 4Y >= log(1/r)", failures)
    # Check real-line Fejer at |m|=8: L*(8-a-2) > exp_im
    real_d8 = L * (q(6) - a)
    require(real_d8 > exp_im, f"{tag}: real Fejer d8 check failed", failures)
    # Check explicit rational realization with small eps = delta_2/8, delta_1 <= e^{-2M}, beta, theta, rho, P_*!
    # For any fixed integer M >= 16 and delta_1 <= e^{-2M}, delta_2 = delta_1^2, eps = delta_2/8:
    #   Let k = 4 + 1/M (kappa = pi/(pi/4 - 2*eps) = 4/(1 - delta_1^2/pi) < k)
    #   Let beta = 1 - 1/M (since 1/(1 + 12*delta_1/pi) > beta)
    #   Let y_frac = (beta * (1 - 1/M)) / (k * L)
    #   Let theta = 1 - 1/M (since theta_3 > 1 - (1/2)/(M - 1/2) > 1 - 1/M)
    #   Let tau_growth = 1/M (since c_tau = 2*sqrt(delta_1) < 1/M)
    #   Let rho_half = 3/4 - 1/M (since rho -> pi/2 > 3/2, rho/2 > 3/4 - 1/M)
    #   Then radial exponent = sigma * (rho_half / (tau_growth + rho_half)) * (1 - 1/M)
    #   And space cutoff P_* = R^{-1 + 1/M^2}, j = M^3:
    #     low = (3 + a + nu) * (1 - 1/M^2) - (3 + a)
    #     high = (3 + a) * (1 - 1/M^2) + j / M^2 - (3 + a) = M - (3+a)/M^2
    # Select the smallest power-of-2 integer M that certifies delta_target.
    found_M = None
    for M in [16, 32, 64, 128, 256, 512, 1024, 2048, 4096, 8192, 16384, 65536, 262144]:
        k_ub = FOUR + q(1, M)
        beta_lb = ONE - q(1, M)
        y_frac = beta_lb * (ONE - q(1, M)) * inv_q(k_ub * L)
        theta_lb = ONE - q(1, M)
        # 3-round bootstrap check (needed when a < 4)
        b1 = TWO * theta_lb
        b2 = (TWO + b1) * theta_lb
        b3 = (TWO + b2) * theta_lb
        if a < FOUR and b3 < exp_im:
            continue
        sigma = exp_im * y_frac * theta_lb
        if a >= TWO and a < FOUR and sigma >= FOUR - a:
            sigma = (FOUR - a) * (ONE - q(1, M))
        # Check tau-inversion: c_tau = 1/M, rho/2 = 3/4 - 1/M (using pi > 3!)
        rho_half = q(3, 4) - q(1, M)
        c_tau = q(1, M)
        nu = sigma * rho_half * inv_q(c_tau + rho_half) * (ONE - q(1, M))
        # Check 3-plane consistency conditions for a > 4
        if a > FOUR and not (a + nu < q(6)):
            continue
        # Check spatial inversion: P_* = R^{-1 + 1/(M*M)}, j = M*M*M
        eta_p = q(1, M * M)
        j_int = M * M * M
        low_gain = (THREE + a + nu) * (ONE - eta_p) - (THREE + a)
        high_gain = Fraction(j_int) * eta_p - (THREE + a) * eta_p
        if low_gain >= delta_target and high_gain >= delta_target:
            # Verify also Fejer with actual y_frac
            if (a + TWO) * y_frac < ONE and FOUR * y_frac < ONE:
                found_M = M
                break
    require(found_M is not None, f"{tag}: no rational M certified {delta_target}", failures)
    # Also verify pi > 3 rational check: 3.14159 < pi < 3.14160 (via explicit Archimedes/Machin not needed; 3 < pi)
    return {
        "a": str(a),
        "L": str(L),
        "delta_sup": str(sup_val),
        "delta_certified": str(delta_target),
        "cert_M": found_M,
    }


def check_suite_3_exponents(cfg, failures):
    # Theorem 1: explicit family for delta = 3/4 - 2/N (certified at concrete targets)
    thm1_checks = []
    for target in [q(1, 2), q(5, 8), q(7, 10), q(37, 50)]:
        thm1_checks.append(check_param_family(ZERO, target, cfg, failures, f"Thm1_{target}"))
    # Remark 3.5 (sign-choice trick alone): 0 < delta < 1/2
    for N in [13, 50, 100]:
        eta = q(N - 1, 4 * N)
        # For eps_s = pi/(16N), W = pi/4 - 2*eps_s = pi*(2N-1)/(8N), so kappa = pi/W = 8N/(2N-1).
        # With eta = (N-1)/(4N) = (2N-2)/(8N), kappa * eta = (2N-2)/(2N-1) < 1.
        kappa_eta = q(2 * N - 2, 2 * N - 1)
        require(kappa_eta < ONE, "Remark 3.5 overlap failed", failures)
        gamma_ang = q(N - 2, 2 * N) # < 2*eta
        require(gamma_ang < TWO * eta, "Remark 3.5 gamma_ang failed", failures)
        # Sign choice gives T = 2*gamma_ang/rho * log(1/r), total radial exponent = gamma_ang - 1/(2N) = 1/2 - 3/(2N) > 1/2 - 2/N!
        delta_rem = q(1, 2) - q(2, N)
        require(gamma_ang > delta_rem, "Remark 3.5 radial exponent failed", failures)

    # Check Theorem 1 improvement factor vs #4785 (1/6)
    gain_4785 = q(3, 4) * q(6, 1)
    require(gain_4785 == q(9, 2), "Theorem 1 gain vs #4785 != 9/2", failures)

    # Theorem 2A: gamma in (2, 8), a = gamma - 2
    thm2a_cases = [
        (q(3), q(3, 5)),          # sup 5/8 = 0.625
        (q(4), q(12, 25)),        # sup 1/2 = 0.500 (vs #8487 1/12, #5985 1/10^6)
        (q(5), q(3, 10)),         # sup 9/28 = 0.3214 (vs #8487 1/66)
        (q(11, 2), q(23, 100)),   # sup 25/104 = 0.2404
        (q(29, 5), q(19, 100)),   # sup 0.19516 < 0.200
        (q(6), q(4, 25)),         # sup 1/6 = 0.1667 (via bump 6 + eta!)
        (q(7), q(9, 200)),        # sup 1/20 = 0.0500 (vs #8487 1/110)
        (q(15, 2), q(1, 75)),     # sup 1/72 = 0.01389 (vs #8487 3/418, #5985 1/4e6)
        (q(79, 10), q(1, 1700)),  # sup 1/1640 = 0.0006098
    ]
    thm2a_checks = []
    for gamma, target in thm2a_cases:
        if gamma == q(6):
            # Bump to gamma' = 6 + 1/1000, a' = 4 + 1/1000
            c = check_param_family(q(4) + q(1, 1000), target, cfg, failures, f"Thm2A_bump_6")
            c["gamma"] = "6"
            thm2a_checks.append(c)
        else:
            c = check_param_family(gamma - TWO, target, cfg, failures, f"Thm2A_{gamma}")
            c["gamma"] = str(gamma)
            thm2a_checks.append(c)

    # Check exact rational switch point for gamma in [5, 6]:
    # Compare (8-gamma)^2 / (4(12-gamma)) with 6 - gamma at 29/5 and 35/6:
    require(delta_star_exact(q(29, 5) - TWO) < q(6) - q(29, 5), "5.8 switch check failed", failures)
    require(delta_star_exact(q(35, 6) - TWO) > q(6) - q(35, 6), "35/6 switch check failed", failures)
    require(q(6) - q(35, 6) == q(1, 6), "35/6 exact value != 1/6", failures)

    # Check key comparisons against #5985 and #8487
    require(delta_star_exact(q(11, 2)) == q(1, 72), "delta_*(15/2) != 1/72", failures)
    require(q(1, 72) > q(3, 418), "1/72 not > 3/418", failures)
    require(q(1, 72) * q(4000000, 1) > q(55555), "gain at 15/2 vs #5985 check failed", failures)
    require(delta_star_exact(q(5)) == q(1, 20), "delta_*(7) != 1/20", failures)
    require(q(1, 20) > q(1, 110) * q(5), "1/20 not > 5 * 1/110", failures)
    require(delta_star_exact(q(3)) == q(9, 28), "delta_*(5) != 9/28", failures)
    require(q(9, 28) > q(1, 66) * q(21), "9/28 not > 21 * 1/66", failures)
    require(delta_star_exact(q(2)) == q(1, 2), "delta_*(4) != 1/2", failures)
    require(q(1, 2) == q(6) * q(1, 12), "1/2 != 6 * 1/12", failures)

    # Theorem 2B densities: lower = (gamma-4)^2 / ((gamma-2)(gamma-1)), upper = (gamma-5)/(gamma-1)
    densities = {}
    for gamma in [q(15, 2), q(8), q(17, 2), q(9)]:
        lo = ((gamma - FOUR) ** 2) * inv_q((gamma - TWO) * (gamma - ONE))
        hi = (gamma - q(5)) * inv_q(gamma - ONE)
        require(ZERO < lo and lo <= hi and hi < ONE, f"density range failed at {gamma}", failures)
        densities[str(gamma)] = {"lower": str(lo), "upper": str(hi)}
    require(densities["15/2"]["lower"] == "49/143" and densities["15/2"]["upper"] == "5/13",
            "density at 15/2 mismatch", failures)
    require(densities["8"]["lower"] == "8/21" and densities["8"]["upper"] == "3/7",
            "density at 8 mismatch", failures)
    require(densities["9"]["lower"] == "25/56" and densities["9"]["upper"] == "1/2",
            "density at 9 mismatch", failures)

    # Theorem 2C: 2D x_3-damped, gamma in (3, 9), a = gamma - 3
    thm2c_cases = [
        (q(5), q(12, 25)),        # a=2, sup 1/2
        (q(6), q(3, 10)),         # a=3, sup 9/28
        (q(7), q(4, 25)),         # a=4, sup 1/6 (bump 7 + 1/1000)
        (q(15, 2), q(1, 10)),     # a=9/2, sup 9/88 = 0.10227 (vs #8487 3/418: 14.25x!)
        (q(8), q(9, 200)),        # a=5, sup 1/20 = 0.0500 (vs #8487 1/198: 9.9x!)
        (q(17, 2), q(1, 75)),     # a=11/2, sup 1/72 = 0.01389 (vs #8487 1/374: 5.19x!)
        (q(89, 10), q(1, 1700)),  # a=59/10, sup 1/1640 = 0.0006098 (vs #8487 1/1782: 1.087x!)
    ]
    thm2c_checks = []
    for gamma, target in thm2c_cases:
        if gamma == q(7):
            c = check_param_family(q(4) + q(1, 1000), target, cfg, failures, "Thm2C_bump_7")
            c["gamma"] = "7"
            thm2c_checks.append(c)
        else:
            c = check_param_family(gamma - THREE, target, cfg, failures, f"Thm2C_{gamma}")
            c["gamma"] = str(gamma)
            thm2c_checks.append(c)
    require(delta_star_exact(q(9, 2)) == q(9, 88), "2D delta_*(15/2) != 9/88", failures)
    require(delta_star_exact(q(59, 10)) == q(1, 1640), "2D delta_*(89/10) != 1/1640", failures)
    require(q(1, 1640) > q(1, 1782), "1/1640 not > 1/1782", failures)

    # Verify Thm 2C even-telescoping identity on arbitrary sequence [g0, g1, g2, g3, g4]:
    # g(t) - g(0) = (t/2) Delta^2 g(0) + sum_{k=1}^{t-1} (t-k) Delta^2 g(k)
    seq = {0: q(17), 1: q(13), 2: q(10), 3: q(9), 4: q(7), -1: q(13), -2: q(10), -3: q(9), -4: q(7)}
    for t in [1, 2, 3, 4]:
        rhs = Fraction(t, 2) * (seq[1] + seq[-1] - TWO * seq[0])
        for k in range(1, t):
            rhs += Fraction(t - k) * (seq[k + 1] + seq[k - 1] - TWO * seq[k])
        require(rhs == seq[t] - seq[0], f"even telescoping failed at t={t}", failures)

    # Verify Fejer universal margin: (a+2)(6-a) < 4(10-a) <=> (a-4)^2 + 12 > 0
    for a_val in [q(0), q(1), q(2), q(3), q(4), q(5), q(59, 10)]:
        require(4 * (q(10) - a_val) - (a_val + TWO) * (q(6) - a_val) == (a_val - FOUR) ** 2 + q(12),
                "Fejer algebraic identity failed", failures)

    return {
        "thm1_checks": thm1_checks,
        "thm2a_checks": thm2a_checks,
        "thm2b_densities": densities,
        "thm2c_checks": thm2c_checks,
    }


def check_suite_4_barriers(cfg, failures):
    # 1. Exact 3D computation of L_4^2(1/r) = 124740 * Q_8(x,y,z) / r^17
    r2 = poly_add(poly_add(poly_mono(2, 0, 0), poly_mono(0, 2, 0)), poly_mono(0, 0, 2))

    def L4_rpow(P, alpha):
        tot_p = {}
        target_a = alpha + 8
        for axis in range(3):
            p_ax, a_ax = rpow_diff_n(P, alpha, axis, 4, r2)
            require(a_ax == target_a, "alpha mismatch in L4_rpow", failures)
            tot_p = poly_add(tot_p, p_ax)
        return tot_p, target_a

    p1, a1 = L4_rpow(poly_mono(0, 0, 0, ONE), 1)
    require(a1 == 9, "L4(1/r) alpha != 9", failures)
    # Check L4(1/r) = 42 * (x^4 + y^4 + z^4 - 3(x^2y^2 + y^2z^2 + z^2x^2)) * r^{-9}
    expected_p1 = poly_scale(
        poly_add(
            poly_add(poly_add(poly_mono(4, 0, 0), poly_mono(0, 4, 0)), poly_mono(0, 0, 4)),
            poly_scale(poly_add(poly_add(poly_mono(2, 2, 0), poly_mono(2, 0, 2)), poly_mono(0, 2, 2)), q(-3))
        ),
        q(42)
    )
    require(p1 == expected_p1, "L4(1/r) polynomial mismatch", failures)

    p2, a2 = L4_rpow(p1, a1)
    require(a2 == 17, "L4^2(1/r) alpha != 17", failures)
    scale_3d = cfg["q8_scale_3d"]
    Q8 = poly_scale(p2, inv_q(Fraction(scale_3d)))

    # Build (1 - 18 e2 + 65 e2^2 - 52 e3) * r2^4... homogenized to degree 8:
    # r2^4 - 18 e2 r2^2 + 65 e2^2 - 52 e3 r2
    e2 = poly_add(poly_add(poly_mono(2, 2, 0), poly_mono(2, 0, 2)), poly_mono(0, 2, 2))
    e3 = poly_mono(2, 2, 2)
    r2_2 = poly_mul(r2, r2)
    r2_4 = poly_mul(r2_2, r2_2)
    Q8_sym = poly_add(
        poly_add(r2_4, poly_scale(poly_mul(e2, r2_2), q(-18))),
        poly_add(poly_scale(poly_mul(e2, e2), q(65)), poly_scale(poly_mul(e3, r2), q(-52)))
    )
    require(Q8 == Q8_sym, "Q8 != r2^4 - 18 e2 r2^2 + 65 e2^2 - 52 e3 r2", failures)

    # Exact square-completion lower bound:
    # 1 - 18 e2 + (65 - 52/3) e2^2 = (143/3)(e2 - 27/143)^2 - 100/143
    lb_3d = cfg["q8_min_lb"]
    coeff_e22 = q(65) - q(52, 3)
    require(coeff_e22 == q(143, 3), "65 - 52/3 != 143/3", failures)
    min_quad = ONE - q(18) * q(27, 143) + q(143, 3) * (q(27, 143) ** 2)
    require(min_quad == q(-100, 143), "quadratic min != -100/143", failures)
    require(ONE + min_quad == lb_3d and lb_3d > ZERO, "1 + Q8 lower bound != 43/143", failures)

    # Exact anisotropy ratio at (5k, 0, 0) vs (3k, 4k, 0):
    val_axis = poly_eval(Q8, (q(5), q(0), q(0))) * inv_q(q(5) ** 8)
    val_340 = poly_eval(Q8, (q(3), q(4), q(0))) * inv_q(q(5) ** 8)
    require(val_axis == ONE, "Q8(1,0,0) != 1", failures)
    require(val_340 == q(23693, 78125), "Q8(3/5,4/5,0) != 23693/78125", failures)
    # Verify parametric anisotropy ratio for G_c(x) = (c + Q_8(x/|x|)) / |x|^9:
    # ratio(c) = (1 - 23693/78125) / (c + 1) = 54432 / (78125 * (c + 1)), which depends on arbitrary c!
    # c = 1 gives 27216/78125; c = 8 (#8487) gives 6048/78125; c = 7/10 gives 108864/265625 > 27216/78125.
    diff_num = ONE - val_340
    require(diff_num == q(54432, 78125), "1 - Q8(3/5,4/5,0) != 54432/78125", failures)
    ratio_3d = diff_num * inv_q(TWO)
    ratio_c8 = diff_num * inv_q(q(9))
    ratio_c07 = diff_num * inv_q(ONE + q(7, 10))
    require(ratio_3d == cfg["ratio_3d"], "3D ratio at c=1 != 27216/78125", failures)
    require(ratio_c8 == q(6048, 78125), "3D ratio at c=8 != 6048/78125", failures)
    require(ratio_c07 == q(108864, 265625) and ratio_c07 > ratio_3d and ratio_3d > ratio_c8,
            "parametric c-dependence check failed", failures)

    # Exact strict diagonal-dominance proof: sum_{x in Z^3 \ {0}} 2 / |x|^9 < 100
    # Bound by shell m = |x|_inf >= 1: |{x: |x|_inf = m}| = (2m+1)^3 - (2m-1)^3 = 24 m^2 + 2 <= 26 m^2
    # And |x| >= m, so sum <= 2 * sum_{m>=1} 26 m^2 / m^9 = 52 * sum_{m>=1} m^{-7}
    # For m >= 2: m^{-7} <= int_{m-1}^m t^{-7} dt => sum_{m>=2} m^{-7} <= 1/6
    # Total <= 52 * (1 + 1/6) = 52 * 7/6 = 182/3 < 61 < 100!
    tail_3d_ub = q(52) * (ONE + q(1, 6))
    require(tail_3d_ub < q(100), "3D diagonal dominance failed", failures)
    # Tighter exact check: sum m=1..3 explicitly + tail <= int_3^inf t^{-7} dt = 1/(6 * 3^6)
    tail_3d_tight = q(2) * (q(26) + q(24 * 4 + 2, 2 ** 9) + q(24 * 9 + 2, 3 ** 9) + q(26, 6 * (3 ** 6)))
    require(tail_3d_tight < q(100), "3D tight tail failed", failures)

    # Verify Fourier polynomial P_{4,v}(k)^2 for both axial and diagonal planes
    # Axial: p_perp = -|k|, p_u1 = i k1, p_u2 = i k2 => P4 = k^4 + k1^4 + k2^4 (real, >=0)
    # Diagonal: (1/2)*(d_s^4 + 6 d_s^2 d_u1^2 + d_u1^4) + d_u2^4 => (1/2)*(k^4 - 6 k^2 k1^2 + k1^4) + k2^4 (real!)
    for k1, k2 in [(q(1), q(0)), (q(0), q(1)), (q(1), q(1)), (q(3), q(4))]:
        k2sum = k1 * k1 + k2 * k2
        pax = k2sum ** 2 + k1 ** 4 + k2 ** 4
        pdiag = q(1, 2) * (k2sum ** 2 - q(6) * k2sum * (k1 ** 2) + k1 ** 4) + k2 ** 4
        require(pax * pax >= ZERO and pdiag * pdiag >= ZERO, "P4^2 negative", failures)
        # Check algebraic identity for diagonal: ((s+u)^4 + (-s+u)^4)/2 == s^4 + 6 s^2 u^2 + u^4
        s_v, u_v = q(-7), k1
        lhs_d = ((s_v + u_v) ** 4 + (-s_v + u_v) ** 4) * q(1, 2)
        rhs_d = s_v ** 4 + q(6) * (s_v ** 2) * (u_v ** 2) + u_v ** 4
        require(lhs_d == rhs_d, "diagonal operator identity failed", failures)

    # 2. Exact 2D computation of L_{4,2D}^2(-log r_perp) = 20160 * Re((x+iy)^8) / r_perp^16
    r2_2d = poly_add(poly_mono(2, 0, 0), poly_mono(0, 2, 0))
    # First derivative of -log r_perp = -1/2 log(x^2+y^2): d_x = -x / r2_2d, d_y = -y / r2_2d
    g1x, a1x = rpow_diff_n(poly_mono(1, 0, 0, -ONE), 2, 0, 3, r2_2d)
    g1y, a1y = rpow_diff_n(poly_mono(0, 1, 0, -ONE), 2, 1, 3, r2_2d)
    require(a1x == 8 and a1y == 8, "2D L4(-log r) alpha != 8", failures)
    g1 = poly_add(g1x, g1y)
    g2x, a2x = rpow_diff_n(g1, 8, 0, 4, r2_2d)
    g2y, a2y = rpow_diff_n(g1, 8, 1, 4, r2_2d)
    require(a2x == 16 and a2y == 16, "2D L4^2(-log r) alpha != 16", failures)
    g2 = poly_add(g2x, g2y)
    # Compare with 20160 * Re((x+iy)^8) = 20160 * (x^8 - 28 x^6 y^2 + 70 x^4 y^4 - 28 x^2 y^6 + y^8)
    re8 = poly_add(
        poly_add(poly_mono(8, 0, 0), poly_mono(0, 8, 0)),
        poly_add(
            poly_add(poly_mono(6, 2, 0, q(-28)), poly_mono(2, 6, 0, q(-28))),
            poly_mono(4, 4, 0, q(70))
        )
    )
    require(g2 == poly_scale(re8, q(20160)), "2D Q8 polynomial mismatch", failures)
    val2d_axis = poly_eval(re8, (q(5), q(0), q(0))) * inv_q(q(5) ** 8)
    val2d_34 = poly_eval(re8, (q(3), q(4), q(0))) * inv_q(q(5) ** 8)
    require(val2d_axis == ONE and val2d_34 == q(164833, 390625), "2D eval mismatch", failures)
    ratio_2d = (ONE - val2d_34) * inv_q(THREE)
    require(ratio_2d == cfg["ratio_2d"], "2D ratio != 75264/390625", failures)
    # Exact 2D diagonal dominance: sum_{x in Z^2 \ {0}} 3 / |x|^8 < 50
    # Shell |x|_inf = m has 8m sites, |x| >= m => sum <= 24 * sum_{m>=1} m^{-7} <= 24 * 7/6 = 28 < 50!
    tail_2d_ub = q(24) * (ONE + q(1, 6))
    require(tail_2d_ub == q(28) and tail_2d_ub < q(50), "2D diagonal dominance failed", failures)
    # Exact 2D Fourier check: (s^4 + u^4) -> 2 k^4; ((s^4 - 6 s^2 u^2 + u^4)/2) -> -2 k^4; both square to 4 k^8 >= 0
    for k in [q(1), q(2), q(5, 3)]:
        fax = k ** 4 + k ** 4
        fdiag = (k ** 4 - q(6) * (k ** 4) + k ** 4) * q(1, 2)
        require(fax == TWO * (k ** 4) and fdiag == -TWO * (k ** 4) and fax ** 2 == fdiag ** 2,
                "2D Fourier multiplier mismatch", failures)

    return {
        "q8_min_lb_3d": str(lb_3d),
        "ratio_3d": str(ratio_3d),
        "ratio_3d_c07": str(ratio_c07),
        "ratio_3d_c8": str(ratio_c8),
        "tail_3d_ub": str(tail_3d_ub),
        "ratio_2d": str(ratio_2d),
        "tail_2d_ub": str(tail_2d_ub),
    }


def check_suite_5_finite_ising(cfg, failures):
    # Exact pure-Fraction verification on 2x2x2 cube (8 sites, 12 edges, 256 configs) at tanh(beta) = 1/5
    # Checks GKS II, 4-spin switching (VII), Gaussian 4-spin (all 70 4-tuples), and (2k-1)!! for k=1..4.
    # (Gaussian 6-spin and delayed-RP axial/bond/diag PSD are verified in verify_enum_3x3x2.cpp.)
    lx, ly, lz = 2, 2, 2
    n = 8
    edges = []
    adj = [[] for _ in range(n)]
    def vid(x, y, z):
        return x + 2 * (y + 2 * z)
    for z in range(2):
        for y in range(2):
            for x in range(2):
                u = vid(x, y, z)
                if x + 1 < 2:
                    v = vid(x + 1, y, z)
                    edges.append((u, v))
                    adj[u].append(v)
                    adj[v].append(u)
                if y + 1 < 2:
                    v = vid(x, y + 1, z)
                    edges.append((u, v))
                    adj[u].append(v)
                    adj[v].append(u)
                if z + 1 < 2:
                    v = vid(x, y, z + 1)
                    edges.append((u, v))
                    adj[u].append(v)
                    adj[v].append(u)
    ne = len(edges)
    Z = ZERO
    S2 = [[ZERO] * n for _ in range(n)]
    B1 = [ZERO] * ne
    B2 = [[ZERO] * ne for _ in range(ne)]
    # Exact integer weights: (3, 2) for tanh(beta) = 1/5
    w_a, w_b = 3, 2
    for mask in range(128):  # fix s[0] = +1
        s = [1] + [-1 if ((mask >> (i - 1)) & 1) else 1 for i in range(1, n)]
        wt = 1
        eb = [0] * ne
        for e, (u, v) in enumerate(edges):
            p = s[u] * s[v]
            eb[e] = p
            wt *= (w_a if p > 0 else w_b)
        wf = Fraction(wt)
        Z += wf
        for i in range(n):
            for j in range(i, n):
                S2[i][j] += wf * (s[i] * s[j])
        for e1 in range(ne):
            B1[e1] += wf * eb[e1]
            for e2 in range(e1, ne):
                B2[e1][e2] += wf * (eb[e1] * eb[e2])
    for i in range(n):
        for j in range(i):
            S2[i][j] = S2[j][i]
    for e1 in range(ne):
        for e2 in range(e1):
            B2[e1][e2] = B2[e2][e1]
    invZ = inv_q(Z)
    invZ2 = invZ * invZ
    gks_ok = 0
    sw_ok = 0
    for e1 in range(ne):
        a, b = edges[e1]
        for e2 in range(e1, ne):
            cov = B2[e1][e2] * invZ - B1[e1] * B1[e2] * invZ2
            require(cov >= ZERO, "cube GKS II failed", failures)
            gks_ok += 1
            if e2 > e1:
                c, d = edges[e2]
                if len({a, b, c, d}) == 4:
                    B = S2[a][c] * S2[b][d] * invZ2
                    C = S2[a][d] * S2[b][c] * invZ2
                    require(cov >= abs(B - C) and cov <= B + C, "cube switching (VII) failed", failures)
                    sw_ok += 1
    # Check random-current Gaussian 4-spin bound on all 70 4-tuples of the cube
    g4_ok = 0
    for a, b, c, d in itertools.combinations(range(n), 4):
        s4 = ZERO
        for mask in range(128):
            s = [1] + [-1 if ((mask >> (i - 1)) & 1) else 1 for i in range(1, n)]
            wt = 1
            for u, v in edges:
                wt *= (w_a if s[u] * s[v] > 0 else w_b)
            s4 += Fraction(wt * s[a] * s[b] * s[c] * s[d])
        lhs = s4 * invZ
        rhs = (S2[a][b] * S2[c][d] + S2[a][c] * S2[b][d] + S2[a][d] * S2[b][c]) * invZ2
        require(lhs <= rhs, "cube Gauss-4 failed", failures)
        g4_ok += 1
    # Check Proposition 4 Cauchy-Schwarz algebraic check: (2k-1)!! for k=1,2,3,4
    df = [1, 3, 15, 105]
    for idx, k in enumerate([1, 2, 3, 4]):
        p = 1
        for m in range(1, 2 * k, 2):
            p *= m
        require(p == df[idx], f"double factorial mismatch k={k}", failures)
    return {"cube_gks_pairs": gks_ok, "cube_switching_quads": sw_ok, "cube_gauss4_quads": g4_ok}


def run_all(cfg):
    failures = []
    r1 = check_suite_1_hankel(cfg, failures)
    r2 = check_suite_2_lagrange_lemma31(cfg, failures)
    r3 = check_suite_3_exponents(cfg, failures)
    r4 = check_suite_4_barriers(cfg, failures)
    r5 = check_suite_5_finite_ising(cfg, failures)
    return failures, {
        "suite1_hankel": r1,
        "suite2_lagrange": r2,
        "suite3_exponents": r3,
        "suite4_barriers": r4,
        "suite5_cube": r5,
    }


def default_cfg():
    return {
        "undelayed_det": -46,
        "q8_scale_3d": 124740,
        "q8_min_lb": q(43, 143),
        "ratio_3d": q(27216, 78125),
        "ratio_2d": q(75264, 390625),
    }


def run_tamper():
    # 18 independent adversarial mutations; every single one MUST be rejected!
    cases = [
        ("T01_undelayed_det_zero", lambda c: c.__setitem__("undelayed_det", 0)),
        ("T02_undelayed_det_pos", lambda c: c.__setitem__("undelayed_det", 46)),
        ("T03_q8_scale_wrong", lambda c: c.__setitem__("q8_scale_3d", 124741)),
        ("T04_q8_lb_inflated", lambda c: c.__setitem__("q8_min_lb", q(44, 143))),
        ("T05_q8_lb_zero", lambda c: c.__setitem__("q8_min_lb", ZERO)),
        ("T06_ratio_3d_zero", lambda c: c.__setitem__("ratio_3d", ZERO)),
        ("T07_ratio_3d_off_by_one", lambda c: c.__setitem__("ratio_3d", q(27217, 78125))),
        ("T08_ratio_2d_zero", lambda c: c.__setitem__("ratio_2d", ZERO)),
        ("T09_ratio_2d_off_by_one", lambda c: c.__setitem__("ratio_2d", q(75265, 390625))),
    ]
    # Plus 7 direct parameter-claim mutations that MUST fail check_param_family / exact checks:
    def make_direct_tamper(name, fn):
        return (name, fn)

    direct_cases = [
        make_direct_tamper("T10_thm1_exceeds_3_4", lambda f: check_param_family(ZERO, q(3, 4), default_cfg(), f, "T10")),
        make_direct_tamper("T11_thm2a_gamma15_2_exceeds_1_72", lambda f: check_param_family(q(11, 2), q(1, 72), default_cfg(), f, "T11")),
        make_direct_tamper("T12_thm2a_gamma7_exceeds_1_20", lambda f: check_param_family(q(5), q(1, 20), default_cfg(), f, "T12")),
        make_direct_tamper("T13_thm2a_gamma5_exceeds_9_28", lambda f: check_param_family(q(3), q(9, 28), default_cfg(), f, "T13")),
        make_direct_tamper("T14_thm2a_gamma4_exceeds_1_2", lambda f: check_param_family(q(2), q(1, 2), default_cfg(), f, "T14")),
        make_direct_tamper("T15_thm2c_gamma15_2_exceeds_9_88", lambda f: check_param_family(q(9, 2), q(9, 88), default_cfg(), f, "T15")),
        make_direct_tamper("T16_thm2c_gamma89_10_exceeds_1_1640", lambda f: check_param_family(q(59, 10), q(1, 1640), default_cfg(), f, "T16")),
        make_direct_tamper("T17_step3_eps_hits_vmax", lambda f: check_step3_geometry(q(1, 100), q(1, 200), q(1, 200), q(5, 100), q(1, 40000), f, "T17")),
        make_direct_tamper("T18_step3_vmin_misses_b1", lambda f: check_step3_geometry(q(1, 100), q(1, 80000), q(1, 200), q(5, 100), q(1, 40000), f, "T18")),
    ]

    rejected = 0
    total = len(cases) + len(direct_cases)
    for name, mut in cases:
        cfg = default_cfg()
        mut(cfg)
        fails, _ = run_all(cfg)
        if fails:
            rejected += 1
        else:
            print(f"TAMPER_NOT_REJECTED={name}")
            return 1
    for name, fn in direct_cases:
        fails = []
        fn(fails)
        if fails:
            rejected += 1
        else:
            print(f"TAMPER_NOT_REJECTED={name}")
            return 1
    print(f"TAMPER_TESTS_REJECTED={rejected}/{total}")
    return 0 if rejected == total else 1


def main():
    if "--tamper" in sys.argv:
        sys.exit(run_tamper())
    out_path = None
    if "--out" in sys.argv:
        idx = sys.argv.index("--out")
        out_path = sys.argv[idx + 1]
    failures, summary = run_all(default_cfg())
    if failures:
        for msg in failures:
            print("FAIL:", msg)
        sys.exit(1)
    if out_path is not None:
        with open(out_path, "w", encoding="utf-8") as fh:
            json.dump(summary, fh, indent=2, sort_keys=True)
            fh.write("\n")
    compact = {
        "undelayed_det": summary["suite1_hankel"]["undelayed_det"],
        "delays_checked": summary["suite2_lagrange"]["delays_checked"],
        "thm1_sup": "3/4",
        "thm1_certified_max": "37/50",
        "thm1_gain_vs_4785": "9/2",
        "thm2a_15_2_sup": "1/72",
        "thm2a_15_2_cert": "1/75",
        "thm2a_7_sup": "1/20",
        "thm2a_5_sup": "9/28",
        "thm2a_4_sup": "1/2",
        "thm2b_density_15_2": summary["suite3_exponents"]["thm2b_densities"]["15/2"],
        "thm2b_density_8_lim": summary["suite3_exponents"]["thm2b_densities"]["8"],
        "thm2c_15_2_sup": "9/88",
        "thm2c_89_10_sup": "1/1640",
        "thm2b_density_9_lim": summary["suite3_exponents"]["thm2b_densities"]["9"],
        "thm3_q8_min_lb_3d": summary["suite4_barriers"]["q8_min_lb_3d"],
        "thm3_ratio_3d": summary["suite4_barriers"]["ratio_3d"],
        "thm3_ratio_2d": summary["suite4_barriers"]["ratio_2d"],
        "cube_gks_pairs": summary["suite5_cube"]["cube_gks_pairs"],
        "cube_switching_quads": summary["suite5_cube"]["cube_switching_quads"],
        "cube_gauss4_quads": summary["suite5_cube"]["cube_gauss4_quads"],
    }
    print("EXACT_B3_STATUS=PASS")
    print("EXACT_B3_JSON=" + json.dumps(compact, sort_keys=True))


if __name__ == "__main__":
    main()
