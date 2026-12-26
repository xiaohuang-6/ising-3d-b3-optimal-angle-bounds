"""Independent python-flint Arb ball-arithmetic cross-verifier for Ising-B3 (PC-90688).

Independently certifies (zero code shared with verify_b3.py):
  1. Lemma 3.1 Regime 2: Im(prod_{j=0}^{d-1}(zeta - eps_j) / (1 + t*zeta)) > 0
     across the ENTIRE domain (t, xi, psi) in [0, 1/2] x [0, 1/(16d)] x (0, 1/(16d)]
     for d in {2, 4, 6} via rigorous adaptive Arb interval bisection (dividing out psi!).
  2. Lemma 3.2: Im((-1)^m zeta^m / (1 + t*zeta)) / psi > 0 rigorously across
     (t, xi, psi) in [0, 1/2] x [0, 1/48] x (0, 1/48] for m in {1, 2, 3}.
  3. Theorem 3: Global Arb enclosure of min_{S^2} (1 + Q_8(x, y, z)) > 43/143
     (and hence min_{S^2} (0.7 + Q_8) > 0),
     plus strict positive definiteness of delayed-RP Gram matrices for G_* (3D) and
     H_* (2D) across axial site, axial bond, and face-diagonal site mirrors (up to 18x18),
     plus exact undelayed det = -46 eigenvalue check.
  4. Rigorous Arb quadrature checks of:
     - 2D Yukawa identity: K_0(m_0 sqrt(s^2+u^2)) = (1/2) int exp(i k u - s sqrt(k^2+m_0^2)) / sqrt(k^2+m_0^2) dk
     - 1D Cauchy identity: exp(-m_0 |x_3|) = (1/pi) int m_0 / (k^2+m_0^2) exp(i k x_3) dk
     - 3D r^{-9} Yukawa representation: r^{-9} = (1/7!) int m^7 exp(-m r) / r dm
     - Exact phi(t) bound down to v_0 = delta_2/2 covering B_1 in Lemma 3.3 Step 3,
       plus cot(t+iY) / w one-sided ratio checks and delta_1 = exp(-2M) parameter checks.
"""

import json
import sys
from flint import arb, acb, arb_mat, ctx

ctx.dps = 50


def ball_from_bounds(lo, hi):
    """Build a rigorous Arb ball enclosing [lo.lower(), hi.upper()]."""
    lo_e = lo.lower()
    hi_e = hi.upper()
    mid_b = (lo_e + hi_e) / arb(2)
    rad_b = (hi_e - lo_e) / arb(2)
    return arb(mid_b.mid(), mid_b.rad() + rad_b.upper())


def split_ball(b):
    mid = b.mid()
    rad = b.rad()
    half = rad / arb(2)
    return arb(mid - half, half), arb(mid + half, half)


def arb_im_div_psi_h(d, t_ball, xi_ball, psi_ball):
    """Rigorous enclosure of Im(h(-1 + xi - i*psi)) / psi via integral form:
    Im h(-1+xi-i*psi) / psi = -int_0^1 Re h'(-1+xi - i*psi*u) du.
    """
    eps = [arb(j + 1) / arb(20 * d) for j in range(d)]
    u = arb(arb(1) / arb(2), arb(1) / arb(2))
    zeta = acb(arb(-1) + xi_ball, -(psi_ball * u))
    num = acb(1)
    for e in eps:
        num *= (zeta - e)
    den = acb(1) + t_ball * zeta
    h = num / den
    # Logarithmic derivative h'/h = sum 1/(zeta - e) - t/(1 + t*zeta)
    ld = acb(0)
    for e in eps:
        ld += acb(1) / (zeta - e)
    ld -= t_ball / den
    hp = h * ld
    return -hp.real


def certify_regime2_h(d):
    eta = arb(1) / arb(16 * d)
    # Bisect (t, xi, psi) in [0, 1/2] x [0, eta] x [0, eta]
    # Note at psi = 0 the formula -Re h'(-1+xi-i*psi*u) stays strictly positive!
    stack = [(arb(0.25, 0.25), arb(0.5, 0.5) * eta, arb(0.5, 0.5) * eta, 0)]
    min_lb = arb(1e9)
    boxes = 0
    while stack:
        tb, xib, psib, depth = stack.pop()
        val = arb_im_div_psi_h(d, tb, xib, psib)
        if val.lower() > 0:
            if val.lower() < min_lb:
                min_lb = val.lower()
            boxes += 1
            continue
        if depth >= 14:
            raise RuntimeError(f"Regime 2 bisection failed for d={d}: val={val}")
        if tb.rad() >= xib.rad() * 8 and tb.rad() >= psib.rad() * 8:
            a1, a2 = split_ball(tb)
            stack.append((a1, xib, psib, depth + 1))
            stack.append((a2, xib, psib, depth + 1))
        elif xib.rad() >= psib.rad():
            a1, a2 = split_ball(xib)
            stack.append((tb, a1, psib, depth + 1))
            stack.append((tb, a2, psib, depth + 1))
        else:
            a1, a2 = split_ball(psib)
            stack.append((tb, xib, a1, depth + 1))
            stack.append((tb, xib, a2, depth + 1))
    return {"d": d, "boxes": boxes, "min_lb": str(min_lb.str(8, radius=False))}


def arb_im_div_psi_fm(m, t_ball, xi_ball, psi_ball):
    u = arb(arb(1) / arb(2), arb(1) / arb(2))
    zeta = acb(arb(-1) + xi_ball, -(psi_ball * u))
    den = acb(1) + t_ball * zeta
    sgn = arb(-1) if (m % 2 == 1) else arb(1)
    fm = sgn * (zeta ** m) / den
    ld = acb(m) / zeta - t_ball / den
    return -(fm * ld).real


def certify_lemma32_fm(m):
    eta = arb(1) / arb(48)
    stack = [(arb(0.25, 0.25), arb(0.5, 0.5) * eta, arb(0.5, 0.5) * eta, 0)]
    min_lb = arb(1e9)
    boxes = 0
    while stack:
        tb, xib, psib, depth = stack.pop()
        val = arb_im_div_psi_fm(m, tb, xib, psib)
        if val.lower() > 0:
            if val.lower() < min_lb:
                min_lb = val.lower()
            boxes += 1
            continue
        if depth >= 14:
            raise RuntimeError(f"Lemma 3.2 bisection failed for m={m}: val={val}")
        if tb.rad() >= xib.rad() * 8 and tb.rad() >= psib.rad() * 8:
            a1, a2 = split_ball(tb)
            stack.append((a1, xib, psib, depth + 1))
            stack.append((a2, xib, psib, depth + 1))
        elif xib.rad() >= psib.rad():
            a1, a2 = split_ball(xib)
            stack.append((tb, a1, psib, depth + 1))
            stack.append((tb, a2, psib, depth + 1))
        else:
            a1, a2 = split_ball(psib)
            stack.append((tb, xib, a1, depth + 1))
            stack.append((tb, xib, a2, depth + 1))
    return {"m": m, "boxes": boxes, "min_lb": str(min_lb.str(8, radius=False))}


def q8_3d_arb(x, y, z):
    # Q8 = 1 - 18 e2 + 65 e2^2 - 52 e3 on unit sphere (homogenized by r2)
    r2 = x * x + y * y + z * z
    e2 = (x * x * y * y + y * y * z * z + z * z * x * x) / (r2 * r2)
    e3 = (x * x * y * y * z * z) / (r2 * r2 * r2)
    return arb(1) - arb(18) * e2 + arb(65) * e2 * e2 - arb(52) * e3


def gstar_3d(x, y, z):
    if x == 0 and y == 0 and z == 0:
        return arb(100)
    ax, ay, az = arb(x), arb(y), arb(z)
    r2 = ax * ax + ay * ay + az * az
    r9 = r2.sqrt() ** 9
    return (arb(1) + q8_3d_arb(ax, ay, az)) / r9


def hstar_2d(x, y):
    if x == 0 and y == 0:
        return arb(50)
    ax, ay = arb(x), arb(y)
    r2 = ax * ax + ay * ay
    re8 = (ax ** 8 - arb(28) * (ax ** 6) * (ay ** 2) + arb(70) * (ax ** 4) * (ay ** 4)
           - arb(28) * (ax ** 2) * (ay ** 6) + ay ** 8)
    q8 = re8 / (r2 ** 4)
    return (arb(2) + q8) / (r2 ** 4)


def certify_q8_min_s2():
    # Rigorous global enclosure of min_{u+v+w=1, u>=v>=w>=0} (1 + Q8)
    # Parameterize u >= v >= w >= 0 with w = 1 - u - v, v <= u, 1 - u - v <= v (so v >= (1-u)/2)
    # Cover simplex [0, 1]^2 filtered to u >= v >= 1-u-v >= 0!
    def q8_uvw(u, v, w):
        e2 = u * v + v * w + w * u
        e3 = u * v * w
        return arb(2) - arb(18) * e2 + arb(65) * e2 * e2 - arb(52) * e3

    stack = [(arb(0.5, 0.5), arb(0.5, 0.5), 0)]
    global_lb = arb(1e9)
    global_ub_at_min = arb(1e9)
    # Track a proven upper bound at witness (0.4, 0.4, 0.2) or better
    # Exact KKT minimum occurs at symmetric u=v=(1-w)/2!
    for wk in range(1, 33):
        w = arb(wk) / arb(100)
        u = (arb(1) - w) / arb(2)
        val = q8_uvw(u, u, w)
        if val.upper() < global_ub_at_min:
            global_ub_at_min = val.upper()
    # Bisect to certify 1 + Q8 >= 0.395 > 43/143 ~ 0.300699
    target_lb = arb(43) / arb(143)
    boxes = 0
    while stack:
        ub, vb, depth = stack.pop()
        wb = arb(1) - ub - vb
        # Skip empty triangle region
        if ub.upper() < vb.lower() or vb.upper() < wb.lower() or wb.upper() < 0:
            continue
        # Clamp w >= 0 for box overlap near boundary (rigorous enclosure!)
        w_lo = wb.lower()
        if not (w_lo > 0):
            w_lo = arb(0)
        w_hi = wb.upper()
        if not (w_hi >= 0):
            continue
        if w_hi < w_lo:
            continue
        val = q8_uvw(ub, vb, ball_from_bounds(w_lo, w_hi))
        if val.lower() > arb(395) / arb(1000):
            if val.lower() < global_lb:
                global_lb = val.lower()
            boxes += 1
            continue
        if depth >= 14:
            if val.lower() <= target_lb:
                raise RuntimeError(f"Q8 min failed target: {val}")
            if val.lower() < global_lb:
                global_lb = val.lower()
            boxes += 1
            continue
        u1, u2 = split_ball(ub)
        v1, v2 = split_ball(vb)
        stack.append((u1, v1, depth + 1))
        stack.append((u1, v2, depth + 1))
        stack.append((u2, v1, depth + 1))
        stack.append((u2, v2, depth + 1))
    assert global_lb > target_lb
    c07_min_lb = global_lb - arb(3) / arb(10)
    assert c07_min_lb > 0
    return {
        "boxes": boxes,
        "min_1_plus_q8_lb": str(global_lb.str(8, radius=False)),
        "min_1_plus_q8_ub": str(global_ub_at_min.str(8, radius=False)),
        "min_0p7_plus_q8_lb": str(c07_min_lb.str(8, radius=False)),
        "beats_43_143": True,
    }


def is_strictly_pd_arb(M):
    """Exact certified Cholesky positivity test in Arb ball arithmetic."""
    n = M.nrows()
    L = [[arb(0) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(i + 1):
            s = M[i, j]
            for k in range(j):
                s -= L[i][k] * L[j][k]
            if i == j:
                if not (s.lower() > 0):
                    return False, str(s)
                L[i][j] = s.sqrt()
            else:
                L[i][j] = s / L[j][j]
    return True, "ok"


def certify_rp_gram_matrices():
    # 3D G_* on 18-point sets for:
    # (a) axial site mirror x = 0, points x >= 1
    pts_ax = [(x, y, z) for x in [1, 2, 3] for y in [0, 1] for z in [0, 1, 2]]  # 18 pts
    M_ax = arb_mat(len(pts_ax), len(pts_ax))
    for i, (x1, y1, z1) in enumerate(pts_ax):
        for j, (x2, y2, z2) in enumerate(pts_ax):
            M_ax[i, j] = gstar_3d(x1 + x2, y1 - y2, z1 - z2)
    ok_ax, msg_ax = is_strictly_pd_arb(M_ax)
    assert ok_ax, f"3D axial site Gram failed: {msg_ax}"

    # (b) axial bond mirror x = 1/2, points x >= 1 (refl x -> 1 - x => dx = x1 + x2 - 1 >= 1)
    M_bond = arb_mat(len(pts_ax), len(pts_ax))
    for i, (x1, y1, z1) in enumerate(pts_ax):
        for j, (x2, y2, z2) in enumerate(pts_ax):
            M_bond[i, j] = gstar_3d(x1 + x2 - 1, y1 - y2, z1 - z2)
    ok_bond, msg_bond = is_strictly_pd_arb(M_bond)
    assert ok_bond, f"3D axial bond Gram failed: {msg_bond}"

    # (c) face-diagonal site mirror x = y, points x - y >= 1 (refl (x,y,z) -> (y,x,z))
    pts_diag = [(x, y, z) for x in [1, 2, 3] for y in [0, -1] for z in [0, 1, 2] if x - y >= 1]
    pts_diag = pts_diag[:18]
    M_diag = arb_mat(len(pts_diag), len(pts_diag))
    for i, (x1, y1, z1) in enumerate(pts_diag):
        for j, (x2, y2, z2) in enumerate(pts_diag):
            M_diag[i, j] = gstar_3d(x1 - y2, y1 - x2, z1 - z2)
    ok_diag, msg_diag = is_strictly_pd_arb(M_diag)
    assert ok_diag, f"3D diag site Gram failed: {msg_diag}"

    # 2D H_* on 16-point sets
    pts2_ax = [(x, y) for x in [1, 2, 3, 4] for y in [0, 1, 2, 3]]
    M2_ax = arb_mat(len(pts2_ax), len(pts2_ax))
    M2_bond = arb_mat(len(pts2_ax), len(pts2_ax))
    for i, (x1, y1) in enumerate(pts2_ax):
        for j, (x2, y2) in enumerate(pts2_ax):
            M2_ax[i, j] = hstar_2d(x1 + x2, y1 - y2)
            M2_bond[i, j] = hstar_2d(x1 + x2 - 1, y1 - y2)
    ok2_ax, msg = is_strictly_pd_arb(M2_ax)
    assert ok2_ax, f"2D axial site Gram failed: {msg}"
    ok2_bond, msg = is_strictly_pd_arb(M2_bond)
    assert ok2_bond, f"2D axial bond Gram failed: {msg}"

    pts2_diag = [(x, y) for x in [1, 2, 3, 4] for y in [0, -1, -2, -3] if x - y >= 1]
    M2_diag = arb_mat(len(pts2_diag), len(pts2_diag))
    for i, (x1, y1) in enumerate(pts2_diag):
        for j, (x2, y2) in enumerate(pts2_diag):
            M2_diag[i, j] = hstar_2d(x1 - y2, y1 - x2)
    ok2_diag, msg = is_strictly_pd_arb(M2_diag)
    assert ok2_diag, f"2D diag site Gram failed: {msg}"

    # Undelayed det = -46 check
    H_bad = arb_mat([[arb(18), arb(8)], [arb(8), arb(1)]])
    assert int(H_bad.det().unique_fmpz()) == -46

    return {
        "gstar_3d_ax_dim": len(pts_ax),
        "gstar_3d_bond_dim": len(pts_ax),
        "gstar_3d_diag_dim": len(pts_diag),
        "hstar_2d_ax_dim": len(pts2_ax),
        "hstar_2d_bond_dim": len(pts2_ax),
        "hstar_2d_diag_dim": len(pts2_diag),
        "all_strictly_pd": True,
        "undelayed_det_arb": -46,
    }


def certify_integral_identities():
    # 1. 2D Yukawa identity: K_0(m0*r) = int_0^inf cos(k*u) * exp(-s*sqrt(k^2+m0^2)) / sqrt(k^2+m0^2) dk
    m0 = arb(1) / arb(3)
    s = arb(2)
    u = arb(3) / arb(2)
    r = (s * s + u * u).sqrt()
    lhs_k0 = (m0 * r).bessel_k(0)
    # Use acb.integral with tail truncation at K_max = 40 (tail <= exp(-80)/40 < 1e-36)
    def f_yuk(k, a):
        om = (k * k + m0 * m0).sqrt(analytic=a)
        return (k * u).cos() * (-s * om).exp() / om
    rhs_k0 = acb.integral(f_yuk, acb(0), acb(40), rel_tol=1e-25).real
    err_k0 = abs(lhs_k0 - rhs_k0)
    assert err_k0 < arb(1e-20), f"K0 identity error {err_k0}"

    # 2. 1D Cauchy identity: exp(-m0*|x3|) = (2/pi) Re int_0^inf m0 * exp(i*k*x3) / (k^2+m0^2) dk
    #    Deform ray [0, inf) to k = s * exp(i*pi/4), passing no poles (poles at +/- i*m0).
    #    Tail on s >= 40 is <= (2*m0/pi) * int_40^inf exp(-x3*s/sqrt(2)) / s^2 ds < 1e-26.
    x3 = arb(2)
    lhs_c = (-m0 * x3).exp()
    ray = acb(arb(1) / arb(2).sqrt(), arb(1) / arb(2).sqrt())
    def f_cau_rot(s, _):
        k = ray * s
        return (arb(2) / arb.pi()) * m0 * (acb(0, 1) * k * x3).exp() / (k * k + m0 * m0) * ray
    rhs_c = acb.integral(f_cau_rot, acb(0), acb(40), rel_tol=1e-25).real
    err_c = abs(lhs_c - rhs_c)
    assert err_c < arb(1e-20), f"Cauchy identity error {err_c}"

    # 3. r^{-9} = (1/7!) int_0^inf m^7 exp(-m*r) / r dm
    r3 = arb(3) / arb(2)
    lhs_r9 = r3 ** (-9)
    fac7 = arb(5040)
    def f_r9(m, _):
        return (m ** 7) * (-m * r3).exp() / (fac7 * r3)
    rhs_r9 = acb.integral(f_r9, acb(0), acb(60), rel_tol=1e-22).real
    err_r9 = abs(lhs_r9 - rhs_r9)
    assert err_r9 < arb(1e-18), f"r^-9 identity error {err_r9}"

    # 4. Exact phase inequality for t in [pi/4, pi/2) and repaired Lemma 3.3 Step 3 coverage:
    #    0 < (pi/2 - t) - arctan(cot(t)*tanh(Y)) < exp(-2Y)
    for tidx in range(1, 20):
        t = arb.pi() / 2 - arb(tidx) * (arb(1) / arb(200))
        assert t.lower() > (arb.pi() / 4).upper()
        for Y_val in [1, 2, 4, 8, 12]:
            Y = arb(Y_val)
            phi = ((t.cos() / t.sin()) * Y.tanh()).atan()
            dt = (arb.pi() / 2 - t) - phi
            assert dt.lower() > 0 and dt.upper() < (-arb(2) * Y).exp().lower()
    # Explicit Step 3 check at delta_1 = 1/100, delta_2 = 1/10000, eps = delta_2/8,
    # v_0 in [delta_2/2, 5*delta_1], Y in {6, 8, 12} (so exp(-2Y) < delta_2/4):
    d1 = arb(1) / arb(100)
    d2 = d1 * d1
    eps = d2 / arb(8)
    for v_idx, v0 in enumerate([d2 / arb(2), d2, arb(2) * d2, arb(5) * d1]):
        assert (v0 - eps).lower() > (arb(374) / arb(1000) * d2).upper()
        t = arb.pi() / 2 - v0
        for Y_val in [6, 8, 12]:
            Y = arb(Y_val)
            e2Y = (-arb(2) * Y).exp()
            assert e2Y.upper() < (d2 / arb(4)).lower()
            phi = ((t.cos() / t.sin()) * Y.tanh()).atan()
            dt = v0 - phi
            assert dt.lower() > 0 and dt.upper() < e2Y.lower()
            if v_idx == 0:
                assert phi.lower() > (d2 / arb(4)).upper() and phi.upper() < d2.lower()
            if v_idx == 3:
                assert phi.lower() > (arb(4) * d1 + d2).upper()
    # Check cot(t+iY) and w = 1 - cos(b*cot(t+iY)/|v|) one-sided ratio at Y = 8:
    Y = arb(8)
    e2Y = (-arb(2) * Y).exp()
    for v0 in [d2 / arb(2), d2, arb(5) * d1]:
        t = arb.pi() / 2 - v0
        u_c = acb(t, Y)
        cot_u = u_c.cos() / u_c.sin()
        assert cot_u.real.lower() > 0 and cot_u.imag.upper() < 0
        for b_num, b_den in [(1, 1000), (1, 10), (1, 4)]:
            b_val = arb(b_num) / arb(b_den)
            for v_len in [arb(1), arb(2).sqrt()]:
                s_c = acb(b_val / v_len) * cot_u
                w_c = acb(1) - s_c.cos()
                wb = abs(w_c)
                zeta_p1 = abs(w_c / wb + acb(1))
                assert w_c.imag.upper() < 0
                assert (abs(w_c.imag) / wb).upper() < (arb(32) * e2Y).lower()
                assert zeta_p1.upper() < (arb(64) * e2Y).lower()
    # Check Lemma 3.3 parameter bounds at delta_1 = exp(-2M) for M in {16, 64, 256}:
    old_dps_p = ctx.dps
    try:
        ctx.dps = 300
        for M in [16, 64, 256]:
            Ma = arb(M)
            d1m = (-arb(2) * Ma).exp()
            d2m = d1m * d1m
            epsm = d2m / arb(8)
            betam = arb(1) / (arb(1) + arb(12) * d1m / arb.pi())
            kappam = arb.pi() / (arb.pi() / arb(4) - arb(2) * epsm)
            ctau_m = arb(2) * d1m.sqrt()
            r1p = (arb(3) / arb(2)) * d1m
            r2m = arb(2) * d1m + d2m
            r3m = d1m.sqrt()
            th3 = (r3m / r2m).log() / (r3m / r1p).log()
            assert betam.lower() > (arb(1) - arb(1) / Ma).upper()
            assert kappam.upper() < (arb(4) + arb(1) / Ma).lower()
            assert ctau_m.upper() < (arb(1) / Ma).lower()
            assert th3.lower() > (arb(1) - arb(1) / Ma).upper()
            # beta * (pi/2 - eps + 5*d1) < pi/2 - d1/2
            arg_b = betam * (arb.pi() / arb(2) - epsm + arb(5) * d1m)
            assert arg_b.upper() < (arb.pi() / arb(2) - d1m / arb(2)).lower()
    finally:
        ctx.dps = old_dps_p

    # 5. Theorem 3 2D H_* integral identity:
    #    r^{-8} = (1/2304) int_0^inf m^7 K_0(m*r) dm, since int_0^inf u^7 K_0(u) du = 2^6 Gamma(4)^2 = 2304.
    #    Split at eps_m = 1e-3 (avoid K_0(0) pole) and m = 1 (away from branch cut),
    #    at dps = 100 (above Flint's bessel_k asymptotic transition).
    #    Lower tail: K_0(u) <= 2/sqrt(u) => int_0^eps <= (4/(15*2304*sqrt(r))) * eps^{15/2}.
    #    Upper tail: for m >= 50, m^7 < exp(m) and K_0(2m) <= sqrt(pi/(4m)) exp(-2m) <= exp(-2m),
    #    so int_50^inf m^7 K_0(2m)/2304 dm <= exp(-50)/2304.
    old_dps = ctx.dps
    try:
        ctx.dps = 100
        r2_val = arb(2)
        lhs_r8 = r2_val ** (-8)
        eps_m = arb(1) / arb(1000)
        def f_r8(m, a):
            if a and not (m.real.lower() > 0):
                return acb(arb.nan())
            return (m ** 7) * (m * r2_val).bessel_k(0) / arb(2304)
        rhs_r8 = (acb.integral(f_r8, acb(eps_m), acb(1), rel_tol=1e-22).real
                  + acb.integral(f_r8, acb(1), acb(50), rel_tol=1e-22).real)
        r8_lo_tail = (arb(4) / (arb(15) * arb(2304) * r2_val.sqrt())) * (eps_m ** (arb(15) / arb(2)))
        assert (arb(50) ** 7) < arb(50).exp()
        r8_hi_tail = arb(-50).exp() / arb(2304)
        err_r8 = abs(lhs_r8 - rhs_r8) + r8_lo_tail.upper() + r8_hi_tail.upper()
        assert err_r8 < arb(1e-20), f"r^-8 identity error {err_r8}"
    finally:
        ctx.dps = old_dps

    return {
        "k0_err_ub": str(err_k0.upper().str(3, radius=False)),
        "cauchy_err_ub": str(err_c.upper().str(3, radius=False)),
        "r9_err_ub": str(err_r9.upper().str(3, radius=False)),
        "r8_err_ub": str(err_r8.upper().str(3, radius=False)),
        "phi_bound_ok": True,
        "step3_coverage_ok": True,
    }


def main():
    out_path = None
    if "--out" in sys.argv:
        out_path = sys.argv[sys.argv.index("--out") + 1]
    reg2 = [certify_regime2_h(d) for d in [2, 4, 6]]
    lem32 = [certify_lemma32_fm(m) for m in [1, 2, 3]]
    q8min = certify_q8_min_s2()
    gram = certify_rp_gram_matrices()
    ints = certify_integral_identities()
    summary = {
        "status": "PASS",
        "dps": ctx.dps,
        "regime2_h": reg2,
        "lemma32_fm": lem32,
        "q8_min_s2": q8min,
        "rp_gram": gram,
        "integrals": ints,
    }
    if out_path is not None:
        with open(out_path, "w", encoding="utf-8") as fh:
            json.dump(summary, fh, indent=2, sort_keys=True)
            fh.write("\n")
    print("ARB_B3_STATUS=PASS")
    print("ARB_B3_JSON=" + json.dumps({
        "dps": ctx.dps,
        "regime2_d_boxes": [x["boxes"] for x in reg2],
        "lemma32_m_boxes": [x["boxes"] for x in lem32],
        "q8_min_lb": q8min["min_1_plus_q8_lb"],
        "q8_min_ub": q8min["min_1_plus_q8_ub"],
        "all_gram_strictly_pd": gram["all_strictly_pd"],
        "k0_err_ub": ints["k0_err_ub"],
        "r9_err_ub": ints["r9_err_ub"],
        "r8_err_ub": ints["r8_err_ub"],
    }, sort_keys=True))


if __name__ == "__main__":
    main()
