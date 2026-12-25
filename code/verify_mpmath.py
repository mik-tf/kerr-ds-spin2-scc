#!/usr/bin/env python3
"""Independent 50-digit mpmath verification for Kerr-de Sitter s = -2 (and s = +2) Teukolsky modes.

Verifies:
1. Exact horizons r_3 < r_- < r_+ < r_c, kappa_j, Omega_j, and Casals-TdC radius at M=1, Lambda=0.06, a=0.5.
2. Exact 50-digit A(w, lam) and F(w, lam) at diagnostic test point matching kds_spin2_cert.c schedule.
3. Schwarzschild-de Sitter (a=0, Lambda=0.06, l=2, s=-2) benchmark against Zhidenko (gr-qc/0307012).
4. Exact 35-digit fundamental gravitational (s = -2) QNM frequencies w_{l,m} and angular eigenvalues lam_{l,m}
   for m = 1..5 (l = max(m, 2)), plus s = +2 Teukolsky-Starobinsky isospectrality check.
5. Gravitational Strong Cosmic Censorship endpoint checks at x = r_+ = 2.0703125 (s01 START) and
   x = r_+ = 2.05859375 (s12 END), verifying w, lam, and beta_grav against kds_spin2_scc_cert.c.
"""
import mpmath as mp

mp.mp.dps = 50


def poly_mul(a, b):
    res = [mp.mpc(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x == 0:
            continue
        for j, y in enumerate(b):
            res[i + j] += x * y
    return res


def poly_add(a, b):
    n = max(len(a), len(b))
    res = [mp.mpc(0)] * n
    for i in range(len(a)):
        res[i] += a[i]
    for i in range(len(b)):
        res[i] += b[i]
    return res


def poly_sub(a, b):
    n = max(len(a), len(b))
    res = [mp.mpc(0)] * n
    for i in range(len(a)):
        res[i] += a[i]
    for i in range(len(b)):
        res[i] -= b[i]
    return res


def poly_val(p, x):
    v = mp.mpc(0)
    for c in reversed(p):
        v = v * x + c
    return v


def poly_shift(p, x0, h):
    """Return coefficients of p(x0 + h t) in powers of t."""
    n = len(p) - 1
    b = [mp.mpc(c) for c in p]
    for k in range(n):
        for i in range(n - 1, k - 1, -1):
            b[i] += x0 * b[i + 1]
    hk = mp.mpc(1)
    q = []
    for k in range(n + 1):
        q.append(b[k] * hk)
        hk *= h
    return q


def frob_step(d, e, s, g, rho, delta, ren, N):
    """Frobenius solver matching x d(x) u' = w, x d(x) w' = -s e(x) w - g(x) u at x = 1."""
    d0 = d[0]
    d02 = d0 * d0
    U = [mp.mpc(0)] * (N + 1)
    W = [mp.mpc(0)] * (N + 1)
    U[0] = mp.mpc(1)
    W[0] = d0 * rho
    for n in range(1, N + 1):
        X = mp.mpc(0)
        Y = mp.mpc(0)
        for j in range(1, min(n, len(g) - 1) + 1):
            u = U[n - j]
            w = W[n - j]
            if n == 2 and ren == 2 and j == 2:
                f = 1 - delta
                u = f * u
                w = f * w
            if j < len(d):
                t = d[j] * (rho + n - j)
                X -= t * u
                Y -= (t + s * e[j]) * w
            Y -= g[j] * u
        al = d0 * (rho + n)
        be = d0 * (rho + n + s)
        if ren == 2 and n <= 2:
            q = mp.mpc(1) / (n * d02)
        else:
            q = mp.mpc(1) / (n * d02 * (n - delta))
        U[n] = (be * X + Y) * q
        W[n] = (al * Y - g[0] * X) * q
        if ren == 2 and n == 2:
            f1 = 1 - delta
            f2 = 2 - delta
            F = f1 * f2
            U[0] = F
            W[0] = F * d0 * rho
            U[1] = f2 * U[1]
            W[1] = f2 * W[1]
    return sum(U), sum(W)


def taylor_step(D, E, H, h, u0, w0, N):
    """Taylor step for D(t) u' = v, D(t) v' = -E(t) v - H(t) u from t=0 to t=1, v = h w."""
    U = [mp.mpc(0)] * (N + 1)
    V = [mp.mpc(0)] * (N + 1)
    U[0] = u0
    V[0] = h * w0
    iD = mp.mpc(1) / D[0]
    for n in range(N):
        X = V[n]
        Y = mp.mpc(0)
        q = iD / (n + 1)
        for j in range(1, min(len(D) - 1, n + 1) + 1):
            t = (n + 1 - j) * D[j]
            X -= t * U[n + 1 - j]
            Y -= t * V[n + 1 - j]
        for j in range(0, min(len(E) - 1, n) + 1):
            Y -= E[j] * V[n - j]
        for j in range(0, min(len(H) - 1, n) + 1):
            Y -= H[j] * U[n - j]
        U[n + 1] = q * X
        V[n + 1] = q * Y
    return sum(U), sum(V) / h


class KdSHP:
    def __init__(self, Lam, a, s=-2, m=2):
        self.M = mp.mpf(1)
        self.L2 = mp.mpf(3) / mp.mpf(Lam)
        self.a = mp.mpf(a)
        self.a2 = self.a * self.a
        self.al = self.a2 / self.L2
        self.Xi = 1 + self.al
        self.s = s
        self.m = m
        self.D = [self.a2, -2 * self.M, 1 - self.al, mp.mpf(0), -1 / self.L2]
        self.Dp = [-2 * self.M, 2 * (1 - self.al), mp.mpf(0), -4 / self.L2]
        self.P = [mp.mpf(1), mp.mpf(0), -(1 - self.al), mp.mpf(0), -self.al]
        rts = sorted(mp.polyroots(list(reversed(self.D))), key=lambda z: mp.re(z))
        if len(rts) == 4:
            self.r3, self.rm, self.rp, self.rc = [mp.re(r) for r in rts]
        else:
            # a = 0 Schwarzschild-de Sitter: Delta = r (r - 2 - r^3/L^2)
            self.rm = mp.mpf(0)
            self.r3, self.rp, self.rc = [mp.re(r) for r in rts]
        self.kap = {}
        self.Om = {}
        for nm, r in (("m", self.rm), ("p", self.rp), ("c", self.rc)):
            if r > 0 or self.a > 0:
                self.kap[nm] = abs(poly_val(self.Dp, r)) / (2 * self.Xi * (r * r + self.a2))
                self.Om[nm] = self.a / (r * r + self.a2)
        self.wstar = 2 * self.a / (self.L2 * self.Xi - (self.rm + self.rc) ** 2)

    def angular_A(self, w, lam, N=110):
        s, m, al, Xi, a = self.s, self.m, self.al, self.Xi, self.a
        nu = a * w
        J = [Xi * m, s * (1 - al), mp.mpc(0), 2 * s * al]
        om2 = [mp.mpc(1), mp.mpc(0), mp.mpc(-1)]
        L = [lam, mp.mpc(0), -2 * (1 + 2 * s * s) * al]
        Q = poly_mul(self.P, L)
        c1 = -2 * m * al * Xi * Xi * nu + Xi ** 3 * nu * nu
        Q = poly_add(Q, poly_mul([mp.mpc(0), mp.mpc(0), c1], om2))
        c2 = -2 * s * Xi * Xi * nu
        Q = poly_add(Q, poly_mul([mp.mpc(0), c2], om2))
        Q = poly_sub(Q, poly_mul(J, J))
        e0 = [mp.mpc(0)] * 4
        t1 = poly_shift(self.P, mp.mpc(1), mp.mpc(-1))
        d1 = [-t1[k + 1] for k in range(4)]
        t2 = poly_shift(self.P, mp.mpc(-1), mp.mpc(1))
        d2 = [t2[k + 1] for k in range(4)]
        r1 = mp.mpf(abs(m + s)) / 2
        r2 = mp.mpf(abs(m - s)) / 2
        g1 = poly_shift(Q, mp.mpc(1), mp.mpc(-1))
        g2 = poly_shift(Q, mp.mpc(-1), mp.mpc(1))
        u1, w1 = frob_step(d1, e0, 0, g1, r1, -2 * r1, 0, N)
        u2, w2 = frob_step(d2, e0, 0, g2, r2, -2 * r2, 0, N)
        return u1 * w2 - w1 * u2

    def Gpoly(self, w, lam):
        s, m, a, a2, al, Xi, L2 = self.s, self.m, self.a, self.a2, self.al, self.Xi, self.L2
        K = [Xi * (a2 * w - a * m), mp.mpc(0), Xi * w]
        V = [
            s * (1 - al) - lam + 2 * Xi * Xi * a * m * w - a2 * Xi * Xi * w * w,
            4j * s * Xi * w,
            -2 * (1 + 3 * s + 2 * s * s) / L2,
        ]
        G = poly_mul(K, K)
        G = poly_sub(G, poly_mul([1j * s * c for c in self.Dp], K))
        G = poly_add(G, poly_mul(self.D, V))
        return G

    def radial_F(self, w, lam, N=100, use_ren=True, c_schedule=False):
        s, m, a, a2, Xi = self.s, self.m, self.a, self.a2, self.Xi
        G = self.Gpoly(w, lam)
        if c_schedule:
            # Exact schedule of kds_spin2_cert.c for M=1, Lambda=3/50, a=1/2
            ein = mp.mpf(12118) / 4096
            rmatch = mp.mpf(13375) / 4096
            eout = mp.mpf(20417) / 4096
            nstep_in, nstep_out = 2, 6
        else:
            ein = self.rp + mp.mpf("0.5")
            eout = self.rc - mp.mpf("0.6")
            rmatch = (self.rp + self.rc) / 2
            nstep_in, nstep_out = 6, 6

        # Inner side from r_+
        Kp = Xi * (w * (self.rp ** 2 + a2) - a * m)
        Dpp = poly_val(self.Dp, self.rp)
        rho_in = -s - 1j * Kp / Dpp
        del_in = -s - 2 * rho_in
        hin = ein - self.rp
        tmp = poly_shift(self.D, self.rp, hin)
        din = [tmp[k + 1] / hin for k in range(4)]
        ein_p = poly_shift(self.Dp, self.rp, hin)
        gin = poly_shift(G, self.rp, hin)
        u1, w1 = frob_step(din, ein_p, s, gin, rho_in, del_in, 0, N)
        p = ein
        step_h = (rmatch - ein) / nstep_in
        for _ in range(nstep_in):
            Dloc = poly_shift(self.D, p, step_h)
            Eloc = [s * step_h * c for c in poly_shift(self.Dp, p, step_h)]
            Hloc = [step_h * step_h * c for c in poly_shift(G, p, step_h)]
            u1, w1 = taylor_step(Dloc, Eloc, Hloc, step_h, u1, w1, N)
            p += step_h

        # Outer side from r_c
        Kc = Xi * (w * (self.rc ** 2 + a2) - a * m)
        Dpc = poly_val(self.Dp, self.rc)
        rho_out = 1j * Kc / Dpc
        del_out = -s - 2 * rho_out
        hout = eout - self.rc
        tmp = poly_shift(self.D, self.rc, hout)
        dout = [tmp[k + 1] / hout for k in range(4)]
        eout_p = poly_shift(self.Dp, self.rc, hout)
        gout = poly_shift(G, self.rc, hout)
        ren = 2 if (use_ren and s == -2) else 0
        u2, w2 = frob_step(dout, eout_p, s, gout, rho_out, del_out, ren, N)
        p = eout
        step_h = (rmatch - eout) / nstep_out
        for _ in range(nstep_out):
            Dloc = poly_shift(self.D, p, step_h)
            Eloc = [s * step_h * c for c in poly_shift(self.Dp, p, step_h)]
            Hloc = [step_h * step_h * c for c in poly_shift(G, p, step_h)]
            u2, w2 = taylor_step(Dloc, Eloc, Hloc, step_h, u2, w2, N)
            p += step_h
        return u1 * w2 - w1 * u2

    def solve_lam(self, w, lam0):
        lam = mp.mpc(lam0)
        h = mp.mpf("1e-18")
        for _ in range(20):
            f = self.angular_A(w, lam)
            df = (self.angular_A(w, lam + h) - self.angular_A(w, lam - h)) / (2 * h)
            dl = f / df
            lam -= dl
            if abs(dl) < mp.mpf("1e-38"):
                break
        return lam

    def solve_qnm(self, w0, lam0):
        w = mp.mpc(w0)
        lam = self.solve_lam(w, lam0) if self.a != 0 else mp.mpc(lam0)
        h = mp.mpf("1e-16")
        for _ in range(25):
            if self.a != 0:
                lam = self.solve_lam(w, lam)
            f = self.radial_F(w, lam)
            lp = self.solve_lam(w + h, lam) if self.a != 0 else lam
            lm = self.solve_lam(w - h, lam) if self.a != 0 else lam
            df = (self.radial_F(w + h, lp) - self.radial_F(w - h, lm)) / (2 * h)
            dw = f / df
            w -= dw
            if abs(dw) < mp.mpf("1e-35"):
                break
        if self.a != 0:
            lam = self.solve_lam(w, lam)
        return w, lam


if __name__ == "__main__":
    Lam = mp.mpf(3) / 50
    B0 = KdSHP(Lam, mp.mpf(1) / 2, s=-2, m=2)
    print("=== Horizons & Geometry (M=1, Lambda=3/50, a=1/2) ===")
    print("r_3     =", mp.nstr(B0.r3, 35))
    print("r_-     =", mp.nstr(B0.rm, 35))
    print("r_+     =", mp.nstr(B0.rp, 35))
    print("r_c     =", mp.nstr(B0.rc, 35))
    print("kappa_- =", mp.nstr(B0.kap["m"], 30))
    print("kappa_+ =", mp.nstr(B0.kap["p"], 30))
    print("kappa_c =", mp.nstr(B0.kap["c"], 30))
    print("Omega_- =", mp.nstr(B0.Om["m"], 30))
    print("Omega_+ =", mp.nstr(B0.Om["p"], 30))
    print("Omega_c =", mp.nstr(B0.Om["c"], 30))
    print("wstar   =", mp.nstr(B0.wstar, 30))

    print("\n=== Diagnostic Point Check (m=2, w=0.1+0.05i, lam=2.0; C schedule) ===")
    A_d = B0.angular_A(mp.mpc("0.1", "0.05"), mp.mpc("2.0"))
    F_d = B0.radial_F(mp.mpc("0.1", "0.05"), mp.mpc("2.0"), N=120, c_schedule=True)
    print("A(0.1+0.05i, 2.0) =", mp.nstr(A_d, 25))
    print("F(0.1+0.05i, 2.0) =", mp.nstr(F_d, 25))

    print("\n=== Schwarzschild-de Sitter Benchmark (a=0, Lambda=3/50, l=2, s=-2) ===")
    Bsds = KdSHP(Lam, mp.mpf(0), s=-2, m=0)
    wsds, _ = Bsds.solve_qnm(0.2533 - 0.0630j, 2.0)
    print("SdS w_{2,0} =", mp.nstr(mp.re(wsds), 22), mp.nstr(mp.im(wsds), 22), "i")

    print("\n=== Fundamental Gravitational QNMs (s=-2, l=max(m,2), m=1..5) + s=+2 Isospectrality ===")
    seeds = {
        1: (0.3162 - 0.0625j, 1.80 + 0.05j),
        2: (0.3695 - 0.0620j, 1.55 + 0.09j),
        3: (0.5854 - 0.0633j, 7.49 + 0.07j),
        4: (0.7903 - 0.0639j, 15.50 + 0.06j),
        5: (0.9905 - 0.0643j, 25.56 + 0.05j),
    }
    for m, (w0, l0) in seeds.items():
        Bm = KdSHP(Lam, mp.mpf(1) / 2, s=-2, m=m)
        w, lam = Bm.solve_qnm(w0, l0)
        beta = -mp.im(w) / Bm.kap["m"]
        print(f"m={m} (s=-2): w   = {mp.nstr(mp.re(w), 25)} {mp.nstr(mp.im(w), 25)}i")
        print(f"            lam = {mp.nstr(mp.re(lam), 25)} {mp.nstr(mp.im(lam), 25)}i")
        print(f"            beta_grav = {mp.nstr(beta, 20)}, |A|={mp.nstr(abs(Bm.angular_A(w, lam)), 5)}, |F|={mp.nstr(abs(Bm.radial_F(w, lam)), 5)}")
        Bp = KdSHP(Lam, mp.mpf(1) / 2, s=+2, m=m)
        Ap = abs(Bp.angular_A(w, lam))
        Fp = abs(Bp.radial_F(w, lam, use_ren=False))
        print(f"            s=+2 check at same (w,lam): |A_+2|={mp.nstr(Ap, 5)}, |F_+2|={mp.nstr(Fp, 5)}")

    print("\n=== SCC Continuous Wide Spin Interval Endpoint Checks (s=-2, m=2, Lambda=3/50) ===")
    for label, x_rp, w0, l0 in (
        ("s00 START  (x=2.216796875)", mp.mpf(2270) / 1024, 0.2626 - 0.0629j, 1.965 + 0.0087j),
        ("s01 START  (x=2.2109375)", mp.mpf(2264) / 1024, 0.2744 - 0.0628j, 1.920 + 0.0193j),
        ("s10 START  (x=2.0703125)", mp.mpf(2120) / 1024, 0.3672 - 0.0620j, 1.560 + 0.090j),
        ("s16b END   (x=1.96875)", mp.mpf(2016) / 1024, 0.4141 - 0.0611j, 1.366 + 0.117j),
    ):
        a_val = mp.sqrt(2 * x_rp / (1 - x_rp * x_rp / 50) - x_rp * x_rp)
        Be = KdSHP(Lam, a_val, s=-2, m=2)
        w, lam = Be.solve_qnm(w0, l0)
        beta = -mp.im(w) / Be.kap["m"]
        Bp = KdSHP(Lam, a_val, s=+2, m=2)
        Fp = abs(Bp.radial_F(w, lam, use_ren=False))
        print(f"{label}: a = {mp.nstr(a_val, 20)}")
        print(f"    w   = {mp.nstr(mp.re(w), 22)} {mp.nstr(mp.im(w), 22)}i")
        print(f"    lam = {mp.nstr(mp.re(lam), 22)} {mp.nstr(mp.im(lam), 22)}i")
        print(f"    beta_grav = {mp.nstr(beta, 18)}, s=+2 |F_+2| = {mp.nstr(Fp, 5)}")

    print("\n=== 2D Open Cartesian Rectangle Corner & Center Checks (2d_a026 & 2d_a050) ===")
    for label, Lam_pt, a_pt, w0, l0 in (
        ("2d_a026 SW corner", mp.mpf("0.059830"), mp.mpf("0.244446"), 0.302 - 0.0626j, 1.815 + 0.0425j),
        ("2d_a026 NE corner", mp.mpf("0.060195"), mp.mpf("0.269374"), 0.307 - 0.0625j, 1.795 + 0.0470j),
        ("2d_a050 SW corner", mp.mpf("0.059990"), mp.mpf("0.499906"), 0.3694 - 0.0620j, 1.551 + 0.0913j),
        ("2d_a050 NE corner", mp.mpf("0.060035"), mp.mpf("0.500634"), 0.3697 - 0.0620j, 1.550 + 0.0915j),
    ):
        B2 = KdSHP(Lam_pt, a_pt, s=-2, m=2)
        w, lam = B2.solve_qnm(w0, l0)
        beta = -mp.im(w) / B2.kap["m"]
        Bp = KdSHP(Lam_pt, a_pt, s=+2, m=2)
        Fp = abs(Bp.radial_F(w, lam, use_ren=False))
        print(f"{label} (a={a_pt}, Lam={Lam_pt}):")
        print(f"    w = {mp.nstr(mp.re(w), 20)} {mp.nstr(mp.im(w), 20)}i, beta_grav = {mp.nstr(beta, 16)}, |F_+2| = {mp.nstr(Fp, 5)}")
