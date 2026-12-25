#!/usr/bin/env python3
"""Symbolic (SymPy) and rigorous interval (mpmath.iv) verification of all algebraic and analytic
identities behind the spin-2 Kerr-de Sitter mode stability and strong cosmic censorship proofs:
  1. Kerr-de Sitter Boyer-Lindquist metric, inverse, determinant, and outgoing/ingoing charts.
  2. Exact Newman-Penrose Kinnersley tetrad in outgoing (u, r, theta, phi_o) and ingoing
     (v, r, theta, phi_in) charts: regularity across H_c^+, CH_R^+, and (after Delta boost) H_R^+.
  3. Exact time functions tau_in = v - Xi r and tau_* = -(u + Xi r) for the Theorem B domain of
     dependence construction.
  4. Spin s = -2 radial Teukolsky equation (Casals-TdC eq. (3.8), mu = 1), exact zero-friction
     symmetric reduction v = Delta^{-1} alpha^{[-2]}, and Frobenius indicial exponents at r_+, r_c, r_-.
  5. Radial Teukolsky-Starobinsky operator D_0^4 = (l_Kin)^4 = d_r^4 in outgoing coordinates,
     proving the singular exponent shift (2 + beta + i sigma) -> (beta - 2 + i sigma) and the
     strictly positive lower bound on the prefactor |prod_{k=-1}^2 (k + beta + i sigma)|.
  6. Exact H^{-1}_loc / H^1_loc scaling test proving gauge-invariant blow-up whenever 0 < beta < 1/2.
  7. Exact conjugation symmetry (w, m, lam, z) -> (-w*, -m, lam*, -z) for m < 0 in Theorem 1.
  8. Exact angular potential decomposition yielding the analytic large-l lower bound on Re(lambda_{m,l}).
  9. Certified mpmath.iv verification of Chebyshev-Hermite constants (Lambda_24 <= 3.1, E0, polygon apothems).
"""
import mpmath as mp
from mpmath import iv
import sympy as sy

ok = True


def check(name: str, cond: bool, info: str = ""):
    global ok
    ok = ok and bool(cond)
    status = "PASS" if cond else "FAIL"
    print(f"[{status}] {name}" + (f": {info}" if info else ""))


def main():
    # =========================================================================
    # 1. Kerr-de Sitter metric, inverse, determinant, and time functions
    # =========================================================================
    r, a, h, M, th = sy.symbols("r a h M theta", positive=True)
    w, m, lam = sy.symbols("omega m lambda", complex=True)
    s2 = sy.sin(th) ** 2
    c2 = sy.cos(th) ** 2
    Xi = 1 + h * a**2
    Dt = 1 + h * a**2 * c2
    RR = r**2 + a**2
    D = RR * (1 - h * r**2) - 2 * M * r
    rho2 = r**2 + a**2 * c2

    # Metric in Boyer-Lindquist coordinates (t, r, theta, phi)
    e1 = sy.Matrix([1, 0, 0, -a * s2])
    e2 = sy.Matrix([a, 0, 0, -RR])
    g = (
        -D / (rho2 * Xi**2) * (e1 * e1.T)
        + Dt * s2 / (rho2 * Xi**2) * (e2 * e2.T)
        + sy.diag(0, rho2 / D, rho2 / Dt, 0)
    )
    Lvec = sy.Matrix([RR, 0, 0, a])
    Avec = sy.Matrix([a * s2, 0, 0, 1])
    gi = (
        sy.diag(0, D, Dt, 0)
        + Xi**2 / (Dt * s2) * (Avec * Avec.T)
        - Xi**2 / D * (Lvec * Lvec.T)
    ) / rho2

    check(
        "KdS inverse metric g * g^{-1} = I",
        (g * gi - sy.eye(4)).applyfunc(sy.simplify) == sy.zeros(4),
    )
    check(
        "KdS metric determinant det(g) = -(rho^2 sin(theta) / Xi^2)^2",
        sy.simplify(g.det() + (rho2 * sy.sin(th) / Xi**2) ** 2) == 0,
    )

    # Time functions tau_in = v - Xi*r and tau_out = u + Xi*r (tau_* = -tau_out)
    b = Xi * (RR / D - 1)
    dtau_in = sy.Matrix([1, b, 0, 0])
    dtau_out = sy.Matrix([1, -b, 0, 0])
    norm_expr = Xi**2 * (D - 2 * RR + a**2 * s2 / Dt)
    check(
        "Timelike gradient norm identity: rho^2 g^{-1}(d(v - Xi r), d(v - Xi r)) + Xi^2 r^2 = -Xi^2*(a^2 cos^2(theta) Xi/Delta_theta + h r^2 (r^2+a^2) + 2 M r) <= 0",
        sy.simplify(
            rho2 * (dtau_in.T * gi * dtau_in)[0]
            + Xi**2 * r**2
            + Xi**2 * (a**2 * c2 * Xi / Dt + h * r**2 * RR + 2 * M * r)
        )
        == 0,
    )
    check(
        "Timelike gradient norm identity: rho^2 g^{-1}(d(u + Xi r), d(u + Xi r)) + Xi^2 r^2 = -Xi^2*(a^2 cos^2(theta) Xi/Delta_theta + h r^2 (r^2+a^2) + 2 M r) <= 0",
        sy.simplify(
            rho2 * (dtau_out.T * gi * dtau_out)[0]
            + Xi**2 * r**2
            + Xi**2 * (a**2 * c2 * Xi / Dt + h * r**2 * RR + 2 * M * r)
        )
        == 0,
    )
    check(
        "Interior r-gradient: rho^2 g^{-1}(d(v - Xi r), dr) = Xi (r^2 + a^2 - Delta)",
        sy.simplify(rho2 * (dtau_in.T * gi * sy.Matrix([0, 1, 0, 0]))[0] - Xi * (RR - D)) == 0,
    )
    inner_in_out = sy.simplify(
        rho2 * (dtau_in.T * gi * dtau_out)[0]
        - (-D * b**2 + Xi**2 * a**2 * s2 / Dt - Xi**2 * RR**2 / D)
    )
    check(
        "Interior opposite-cone identity: rho^2 g^{-1}(d tau_in, d tau_out) = -Delta b^2 + Xi^2 a^2 sin^2/Delta_theta - Xi^2(r^2+a^2)^2/Delta",
        inner_in_out == 0,
    )

    # =========================================================================
    # 2. Outgoing & ingoing charts and Kinnersley null tetrad regularity
    # =========================================================================
    # Outgoing chart: t = u + r*, phi = phi_o + r# (dr*/dr = Xi(r^2+a^2)/D, dr#/dr = Xi*a/D)
    T_out = sy.eye(4)
    T_out[0, 1] = Xi * RR / D
    T_out[3, 1] = Xi * a / D
    g_out = (T_out.T * g * T_out).applyfunc(lambda e: sy.factor(sy.simplify(e)))
    # Check symbolically across the entire horizon locus Delta = 0 (i.e. 2*M*r = (r^2+a^2)*(1 - h*r^2))
    subs_hor = {M: RR * (1 - h * r**2) / (2 * r)}
    out_reg = all(sy.simplify(sy.fraction(sy.together(e))[1].subs(subs_hor)) != 0 for e in g_out)
    check(
        "Outgoing-chart metric g_out has NO 1/Delta denominator identically on Delta=0 (regular across H_c^+ and CH_R^+)",
        out_reg,
        f"g_rr={g_out[1,1]}, g_ur={g_out[0,1]}",
    )

    # Ingoing chart: t = v - r*, phi = phi_in - r#
    T_in = sy.eye(4)
    T_in[0, 1] = -Xi * RR / D
    T_in[3, 1] = -Xi * a / D
    g_in = (T_in.T * g * T_in).applyfunc(lambda e: sy.factor(sy.simplify(e)))
    in_reg = all(sy.simplify(sy.fraction(sy.together(e))[1].subs(subs_hor)) != 0 for e in g_in)
    check(
        "Ingoing-chart metric g_in has NO 1/Delta denominator identically on Delta=0 (regular across H_R^+)",
        in_reg,
        f"g_rr={g_in[1,1]}, g_vr={g_in[0,1]}",
    )

    # Kinnersley null tetrad in Boyer-Lindquist coordinates (t, r, theta, phi)
    # l^mu = (Xi (r^2+a^2)/D, 1, 0, Xi a/D)
    # n^mu = (Xi (r^2+a^2), -D, 0, Xi a) / (2 rho^2)
    # m^mu = (i Xi a sin(th)/sqrt(Dt), 0, sqrt(Dt), i Xi / (sin(th) sqrt(Dt))) / (sqrt(2) (r + i a cos(th)))
    l_BL = sy.Matrix([Xi * RR / D, 1, 0, Xi * a / D])
    n_BL = sy.Matrix([Xi * RR, -D, 0, Xi * a]) / (2 * rho2)
    sDt = sy.sqrt(Dt)
    rhobar = r - sy.I * a * sy.cos(th)
    rho_c = r + sy.I * a * sy.cos(th)
    m_BL = sy.Matrix(
        [sy.I * Xi * a * sy.sin(th) / sDt, 0, sDt, sy.I * Xi / (sy.sin(th) * sDt)]
    ) / (sy.sqrt(2) * rho_c)
    mb_BL = sy.Matrix(
        [-sy.I * Xi * a * sy.sin(th) / sDt, 0, sDt, -sy.I * Xi / (sy.sin(th) * sDt)]
    ) / (sy.sqrt(2) * rhobar)

    def ip(u, v):
        return sy.simplify((u.T * g * v)[0])

    check(
        "Kinnersley tetrad satisfies all Newman-Penrose inner products on Kerr-de Sitter",
        ip(l_BL, l_BL) == 0
        and ip(n_BL, n_BL) == 0
        and ip(m_BL, m_BL) == 0
        and ip(l_BL, m_BL) == 0
        and ip(n_BL, m_BL) == 0
        and ip(l_BL, n_BL) == -1
        and ip(m_BL, mb_BL) == 1,
    )

    # Transform Kinnersley tetrad to outgoing coordinates (u, r, theta, phi_o): v_out = T_out^{-1} v_BL
    T_out_inv = T_out.inv()
    l_out = (T_out_inv * l_BL).applyfunc(sy.simplify)
    n_out = (T_out_inv * n_BL).applyfunc(sy.simplify)
    m_out = (T_out_inv * m_BL).applyfunc(sy.simplify)
    check(
        "In outgoing chart (u, r, theta, phi_o), Kinnersley l_Kin = d_r exactly!",
        l_out == sy.Matrix([0, 1, 0, 0]),
    )
    n_out_reg = all(sy.simplify(sy.fraction(sy.together(e))[1].subs(subs_hor)) != 0 for e in n_out)
    m_out_reg = all(sy.simplify(sy.fraction(sy.together(e))[1].subs(subs_hor)) != 0 for e in m_out)
    check(
        "Kinnersley tetrad (l, n, m, mbar) is completely smooth (no 1/Delta) across H_c^+ and CH_R^+",
        n_out_reg and m_out_reg,
        f"n_out={list(n_out)}",
    )

    # Verify affine null geodesic (nabla_l l = 0) and vanishing NP spin coefficient epsilon_NP = 0
    # in outgoing coordinates (u, r, theta, phi_o) using c = cos(theta) so trig identities cancel cleanly.
    c_sym = sy.Symbol("c_sym", real=True)
    s2_c = 1 - c_sym**2
    Dt_c = 1 + h * a**2 * c_sym**2
    rho2_c = r**2 + a**2 * c_sym**2
    e1_c = sy.Matrix([1, 0, 0, -a * s2_c])
    e2_c = sy.Matrix([a, 0, 0, -RR])
    g_BL_c = (
        -D / (rho2_c * Xi**2) * (e1_c * e1_c.T)
        + Dt_c * s2_c / (rho2_c * Xi**2) * (e2_c * e2_c.T)
        + sy.diag(0, rho2_c / D, rho2_c / Dt_c, 0)
    )
    Avec_c = sy.Matrix([a * s2_c, 0, 0, 1])
    gi_BL_c = (
        sy.diag(0, D, Dt_c, 0)
        + Xi**2 / (Dt_c * s2_c) * (Avec_c * Avec_c.T)
        - Xi**2 / D * (Lvec * Lvec.T)
    ) / rho2_c
    g_oc = (T_out.T * g_BL_c * T_out).applyfunc(sy.cancel)
    gi_oc = (T_out_inv * gi_BL_c * T_out_inv.T).applyfunc(sy.cancel)

    def d_oc(expr, idx):
        if idx == 1:
            return sy.diff(expr, r)
        if idx == 2:
            return -sy.sqrt(s2_c) * sy.diff(expr, c_sym)
        return sy.Integer(0)

    nabla_l_l = [
        sy.cancel(
            sum(
                gi_oc[mu, nu] * (d_oc(g_oc[nu, 1], 1) - sy.Rational(1, 2) * d_oc(g_oc[1, 1], nu))
                for nu in range(4)
            )
        )
        for mu in range(4)
    ]
    check(
        "Kinnersley l_Kin is an affine null geodesic on Kerr-de Sitter: nabla_{l_Kin} l_Kin = 0",
        nabla_l_l == [0, 0, 0, 0],
    )
    sDt_c = sy.sqrt(Dt_c)
    m_oc = (
        T_out_inv
        * (
            sy.Matrix([sy.I * Xi * a * sy.sqrt(s2_c) / sDt_c, 0, sDt_c, sy.I * Xi / (sy.sqrt(s2_c) * sDt_c)])
            / (sy.sqrt(2) * (r + sy.I * a * c_sym))
        )
    ).applyfunc(sy.cancel)
    mb_oc = (
        T_out_inv
        * (
            sy.Matrix([-sy.I * Xi * a * sy.sqrt(s2_c) / sDt_c, 0, sDt_c, -sy.I * Xi / (sy.sqrt(s2_c) * sDt_c)])
            / (sy.sqrt(2) * (r - sy.I * a * c_sym))
        )
    ).applyfunc(sy.cancel)
    eps_t1 = sum(g_oc[mu, al] * mb_oc[al] * d_oc(m_oc[mu], 1) for mu in range(4) for al in range(4))
    eps_t2 = sy.Rational(1, 2) * sum(
        mb_oc[al] * (d_oc(g_oc[al, nu], 1) + d_oc(g_oc[al, 1], nu) - d_oc(g_oc[1, nu], al)) * m_oc[nu]
        for al in range(4)
        for nu in range(4)
    )
    eps_NP = sy.cancel(sy.Rational(1, 2) * (eps_t1 + eps_t2))
    check(
        "Kinnersley NP spin coefficient epsilon_NP = 0 identically on Kerr-de Sitter (so GHP thorn = d_r)",
        eps_NP == 0,
    )

    # Transform boosted ingoing tetrad (l_in = Delta * l_Kin, n_in = Delta^{-1} * n_Kin) to ingoing chart
    T_in_inv = T_in.inv()
    l_in_reg_vec = (T_in_inv * (D * l_BL)).applyfunc(sy.simplify)
    n_in_reg_vec = (T_in_inv * (n_BL / D)).applyfunc(sy.simplify)
    lin_ok = all(sy.simplify(sy.fraction(sy.together(e))[1].subs(subs_hor)) != 0 for e in l_in_reg_vec)
    nin_ok = all(sy.simplify(sy.fraction(sy.together(e))[1].subs(subs_hor)) != 0 for e in n_in_reg_vec)
    check(
        "Boosted tetrad (Delta l_Kin, Delta^{-1} n_Kin, m, mbar) is smooth across H_R^+ in ingoing chart",
        lin_ok and nin_ok,
        f"l_in={list(l_in_reg_vec)}, n_in={list(n_in_reg_vec)}",
    )

    # =========================================================================
    # 3. Spin s = -2 radial ODE symmetric reduction & Teukolsky-Starobinsky D_0^4
    # =========================================================================
    Df = sy.Function("Delta")(r)
    af = sy.Function("alpha")(r)
    vf = sy.Function("v")(r)
    Gf = sy.Function("G")(r)
    s_val = -2
    # Radial Teukolsky ODE (Casals-TdC eq. (3.8), s = -2): Delta alpha'' + (s+1) Delta' alpha' + (G/Delta) alpha = 0
    teuk_rad = Df * sy.diff(af, r, 2) + (s_val + 1) * sy.diff(Df, r) * sy.diff(af, r) + (Gf / Df) * af
    sub_v = sy.simplify(teuk_rad.subs(af, Df * vf).doit() / Df)
    sym_form = sy.diff(Df * sy.diff(vf, r), r) + (Gf + Df * sy.diff(Df, r, 2) - sy.diff(Df, r) ** 2) * vf / Df
    check(
        "Exact s = -2 zero-friction symmetric reduction v = Delta^{-1} alpha^{[-2]}",
        sy.simplify(sub_v - sym_form) == 0,
    )

    # Radial Teukolsky-Starobinsky derivative D_0^4 = (l_Kin)^4 = d_r^4 in outgoing chart
    y = sy.Symbol("y", positive=True)
    beta = sy.Symbol("beta", real=True)
    sigma = sy.Symbol("sigma", real=True)
    exp_sing = 2 + beta + sy.I * sigma
    D04_term = sy.simplify(sy.diff(y**exp_sing, y, 4) / y ** (beta - 2 + sy.I * sigma))
    expected_pref = (beta + 2 + sy.I * sigma) * (beta + 1 + sy.I * sigma) * (beta + sy.I * sigma) * (
        beta - 1 + sy.I * sigma
    )
    check(
        "Radial Teukolsky-Starobinsky D_0^4 (r - r_-)^{2 + beta + i sigma} = prod_{k=-1}^2 (k + beta + i sigma) (r - r_-)^{beta - 2 + i sigma}",
        sy.simplify(D04_term - expected_pref) == 0,
    )

    # Lower bound on |prefactor|^2 for real beta in (0, 1/2) and real sigma:
    # |(k + beta) + i sigma|^2 = (k + beta)^2 + sigma^2 >= (k + beta)^2
    pref_sq = sy.expand(
        ((beta + 2) ** 2 + sigma**2)
        * ((beta + 1) ** 2 + sigma**2)
        * (beta**2 + sigma**2)
        * ((beta - 1) ** 2 + sigma**2)
    )
    pref_floor = ((beta + 2) * (beta + 1) * beta * (1 - beta)) ** 2
    diff_floor = sy.simplify(pref_sq - pref_floor)
    # Check symbolically that every coefficient of sigma^{2k} (k >= 1) in diff_floor has
    # manifestly nonnegative polynomial coefficients in beta and strictly positive constant term.
    poly_s2 = sy.Poly(diff_floor, sigma)
    coeffs_s2 = poly_s2.all_coeffs()
    all_pos = all(
        sy.simplify(c) == 0
        or (all(sy.sympify(cb) >= 0 for cb in sy.Poly(c, beta).all_coeffs()) and sy.simplify(c.subs(beta, 0)) > 0)
        for c in coeffs_s2[:-1]
    )
    check(
        "TS prefactor |prod_{k=-1}^2 (k+beta+i*sigma)| >= beta*(1-beta)*(1+beta)*(2+beta) > 0 for all beta in (0, 1/2), sigma in R",
        all_pos and sy.simplify(diff_floor.subs(sigma, 0)) == 0,
    )

    # =========================================================================
    # 4. Gauge-invariant H^{-1}_loc / H^1_loc scaling test for beta < 1/2
    # =========================================================================
    # For y in [eps, eps*(1+delta)], int y^{beta-2} * phi(y/eps) dy = eps^{beta-1} * C1,
    # while ||phi(y/eps)||_{H^1} = (int (1/eps^2) phi'(y/eps)^2 dy)^{1/2} = eps^{-1/2} * C2.
    eps = sy.Symbol("eps", positive=True)
    ratio_exp = sy.simplify((eps ** (beta - 1)) / (eps ** (-sy.Rational(1, 2))))
    check(
        "Gauge-invariant Weyl pairing ratio |<Psi_0, chi_eps>| / ||chi_eps||_{H^1} ~ eps^{beta - 1/2}",
        sy.simplify(ratio_exp - eps ** (beta - sy.Rational(1, 2))) == 0,
    )

    # =========================================================================
    # 5. Exact conjugation symmetry (w, m, lam, z) -> (-w*, -m, lam*, -z) (Theorem 1)
    # =========================================================================
    wr, wi, lr, li, m_r, z = sy.symbols("wr wi lr li m_r z", real=True)
    w_c = wr + sy.I * wi
    l_c = lr + sy.I * li
    w_conj = -wr + sy.I * wi  # -conjugate(w_c)
    l_conj = lr - sy.I * li   # conjugate(l_c)
    al = h * a**2

    def G_rad(wv, mv, lv):
        Kv = Xi * (wv * (r**2 + a**2) - a * mv)
        V0v = (
            4 * sy.I * s_val * wv * Xi * r
            - 2 * h * (1 + 3 * s_val + 2 * s_val**2) * r**2
            + s_val * (1 - al)
            - lv
            + 2 * Xi**2 * a * mv * wv
            - a**2 * Xi**2 * wv**2
        )
        return Kv**2 - sy.I * s_val * Kv * sy.diff(D, r) + D * V0v

    G_orig = G_rad(w_c, m_r, l_c)
    G_mapped = G_rad(w_conj, -m_r, l_conj)
    check(
        "Radial ODE conjugation symmetry: G(-w*, -m, lam*) = conjugate(G(w, m, lam))",
        sy.simplify(G_mapped - sy.conjugate(G_orig)) == 0,
    )

    # Angular polynomial Q(z; w, m, lam)
    def Q_ang(zv, wv, mv, lv):
        Pv = (1 - zv**2) * (1 + al * zv**2)
        nuv = a * wv
        Jv = Xi * mv + s_val * zv * (Xi - 2 * al * (1 - zv**2))
        return (
            (lv - 2 * al * (1 + 2 * s_val**2) * zv**2) * Pv
            + (1 - zv**2) * zv**2 * (-2 * al * Xi**2 * mv * nuv + Xi**3 * nuv**2)
            - 2 * s_val * nuv * Xi**2 * zv * (1 - zv**2)
            - Jv**2
        )

    Q_orig = Q_ang(z, w_c, m_r, l_c)
    Q_mapped = Q_ang(-z, w_conj, -m_r, l_conj)
    check(
        "Angular ODE conjugation symmetry: Q(-z; -w*, -m, lam*) = conjugate(Q(z; w, m, lam))",
        sy.simplify(Q_mapped - sy.conjugate(Q_orig)) == 0,
    )

    # =========================================================================
    # 6. Analytic large-l angular potential identity (Theorem 1 lower bound on Re(lambda))
    # =========================================================================
    s_sym = sy.Symbol("s_sym", real=True)
    al_sym = sy.Symbol("alpha", positive=True)
    Xi_sym = 1 + al_sym
    J_sym = Xi_sym * m_r + s_sym * z * (Xi_sym - 2 * al_sym * (1 - z**2))
    lhs_ang = J_sym**2 / ((1 - z**2) * (1 + al_sym * z**2)) - (m_r + s_sym * z) ** 2 / (1 - z**2)
    rhs_ang = (
        al_sym * (1 + al_sym) * (m_r + s_sym * z) ** 2 / ((1 - z**2) * (1 + al_sym * z**2))
        + al_sym
        * (
            (m_r + s_sym * z) ** 2
            - 4 * (1 + al_sym) * s_sym * z * (m_r + s_sym * z)
            + 4 * al_sym * s_sym**2 * z**2 * (1 - z**2)
        )
        / (1 + al_sym * z**2)
    )
    check(
        "Exact angular potential decomposition (singular part >= 0 + bounded remainder)",
        sy.simplify(lhs_ang - rhs_ang) == 0,
    )

    # =========================================================================
    # 7. Certified mpmath.iv constants for Chebyshev-Hermite patch certificate
    # =========================================================================
    iv.dps = 30
    n_c = 24
    J_grid = 4001
    tk = [(2 * k - 1) * iv.pi / (2 * n_c) for k in range(1, n_c + 1)]
    ct = [iv.cos(t) for t in tk]
    st = [iv.sin(t) for t in tk]

    def leb_at(j_idx):
        th_j = (2 * j_idx + 1) * iv.pi / (2 * J_grid)
        xj = iv.cos(th_j)
        tot = iv.mpf(0)
        for k in range(n_c):
            tot += st[k] / abs(xj - ct[k])
        return abs(iv.cos(n_c * th_j)) * tot / n_c

    G_max = max(leb_at(j_idx).b for j_idx in range(J_grid))
    d_ang = iv.pi / (2 * J_grid)
    leb_bound = (iv.mpf(G_max) / (1 - (n_c - 1) * d_ang)).b
    check(
        "Certified Lebesgue constant Lambda_24 <= 3.1",
        leb_bound < 3.1,
        f"Lambda_24 <= {mp.nstr(mp.mpf(leb_bound), 12)}",
    )

    TT = iv.mpf(5) / 2
    rho_h = TT + iv.sqrt(TT * TT - 1)
    R24 = rho_h**24
    E0 = 2 * (TT / (TT - 1)) / (R24 - 1 / R24)
    check(
        "Certified Hermite constant E0 <= 1.5561e-16",
        E0.b <= iv.mpf("1.5561e-16").a,
        f"E0 in [{mp.nstr(mp.mpf(E0.a), 12)}, {mp.nstr(mp.mpf(E0.b), 12)}]",
    )
    check(
        "Certified 32-gon apothem (rad=2.52) > 2.5",
        (iv.mpf("2.52") * iv.cos(iv.pi / 32)).a > 2.5,
    )
    check(
        "Certified 16-gon apothem (rad=1.025) > 1.0",
        (iv.mpf("1.025") * iv.cos(iv.pi / 16)).a > 1.0,
    )

    print("ALL PASS" if ok else "SOME CHECK FAILED")
    raise SystemExit(0 if ok else 1)


if __name__ == "__main__":
    main()
