/* kds_spin2_cert.c
 *
 * Certified count of mode solutions of the spin s = -2 Teukolsky equation on one subextremal
 * Kerr-de Sitter black hole, inside a compact rectangle of complex frequencies.
 *
 * Black hole: M = 1, Lambda = 3/50 (L^2 = 3/Lambda = 50), a = 1/2.  All three are exact.
 * Equations (Casals and Teixeira da Costa, arXiv:2105.13329, Section 3, mu = 1):
 *
 *   radial : Delta R'' + (s+1) Delta' R' + [ (K^2 - i s K Delta')/Delta + V0 ] R = 0,
 *            Delta = (r^2+a^2)(1 - r^2/L^2) - 2r,  Xi = 1 + a^2/L^2,  K = Xi (w (r^2+a^2) - a m),
 *            V0 = 4 i s w Xi r - (2/L^2)(1+3s+2s^2) r^2 + s(1 - a^2/L^2) - lam + 2 Xi^2 a m w
 *                 - a^2 Xi^2 w^2.
 *   angular: (P S')' + [ lam - 2 al z^2 (1+2s^2) - 2 al Xi^2 m nu z^2/(1+al z^2) - J^2/P
 *                        + Xi^3 nu^2 z^2/(1+al z^2) - 2 s nu Xi^2 z/(1+al z^2) ] S = 0,
 *            z = cos(theta), al = a^2/L^2, P = (1-z^2)(1+al z^2), nu = a w,
 *            J = Xi m + s z (Xi - 2 al (1-z^2)).
 *
 * Both are written as first order systems with the leading polynomial to the first power,
 *   Delta u' = w,  Delta w' = -s Delta' w - G u,   G = K^2 - i s K Delta' + Delta V0,
 *   P u' = w,      P w' = -Q u,                     Q = P * (bracket of the angular equation),
 * so that the Taylor and Frobenius tail lemmas (see PASS01) need only the zeros of Delta or P.
 *
 * A(w, lam)  = Wronskian of the angular solutions regular at z = +1 and at z = -1 (exponents
 *              |m+s|/2 and |m-s|/2), evaluated at z = 0.  Entire in (w, lam).
 * F(w, lam)  = Wronskian (times Delta) at a fixed matching radius of
 *              R_in  ~ (r - r_+)^(-s - i K_+/Delta'_+)  (smooth at the future event horizon),
 *              R_out ~ (r_c - r)^(i K_c/Delta'_c)        (smooth at the future cosmological horizon),
 *              R_out multiplied by (1-delta)(2-delta), delta = exponent difference at r_c, which
 *              removes the two resonant points of the Frobenius normalisation in Im w >= 0.
 *              Both are analytic in w on Im w > -min(kappa_c, 3 kappa_+).
 * lam(w)     = the angular eigenvalue certified to be the unique zero of A(w, .) in a fixed square.
 * The mode count of the branch lam(w) in a rectangle is the winding number of w -> F(w, lam(w)).
 *
 * Arithmetic: binary64 with the SSE rounding mode set to upward through MXCSR for the whole run;
 * intervals are stored as (-lo, hi).  No libm, no FMA, no hardware square root, no x87.
 * HEURISTIC marks code whose output is only a guess that a later certified test checks.
 *
 * Usage:  kds_spin2_cert cert m=K [nsub=] [N=]      winding on the window rectangle
 *         kds_spin2_cert sab m=K q=re,im [hw=]       winding on a square around a damped mode
 *         kds_spin2_cert lamtest m=K                  lambda square holding two eigenvalues
 *         kds_spin2_cert diag m=K w=re,im lam=re,im   point values (for comparison with floats)
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int bad = 0;                 /* sticky failure flag */
typedef struct { double n, h; } I;  /* [-n, h] */
typedef struct { I r, i; } C;       /* rectangle */

static void set_upward(void) {
    unsigned int csr = 0;
    __asm__ __volatile__("stmxcsr %0" : "=m"(csr));
    csr = (csr & ~0x6000u) | 0x4000u;           /* RC = 10: toward +infinity */
    __asm__ __volatile__("ldmxcsr %0" : : "m"(csr));
}
static unsigned int get_csr(void) { unsigned int csr = 0; __asm__ __volatile__("stmxcsr %0" : "=m"(csr)); return csr; }

static double mx(double a, double b) { return a > b ? a : b; }
static double mn(double a, double b) { return a < b ? a : b; }
static double ab(double a) { return a < 0 ? -a : a; }

/* ---------- real intervals (core shared with the P43 / KdS-SCC certifiers) ---------- */
static I pt(double x) { I r; r.n = -x; r.h = x; return r; }
static I iv(double a, double b) { I r; r.n = -a; r.h = b; if (!(a <= b)) bad = 1; return r; }
static double lo(I a) { return -a.n; }
static I add(I a, I b) { I r; r.n = a.n + b.n; r.h = a.h + b.h; return r; }
static I neg(I a) { I r; r.n = a.h; r.h = a.n; return r; }
static I sub(I a, I b) { return add(a, neg(b)); }
static I mul(I a, I b) {
    I r; double an = a.n, ah = a.h, bn = b.n, bh = b.h;
    r.h = mx(mx(an * bn, ah * bh), mx((-an) * bh, ah * (-bn)));
    r.n = mx(mx(an * (-bn), (-ah) * bh), mx(an * bh, ah * bn));
    if (!(r.h <= 1e300) || !(r.n <= 1e300)) bad = 1;
    return r;
}
static I inv(I a) {
    I r;
    if (!(-a.n > 0 || a.h < 0)) { bad = 1; r.n = r.h = 1e300; return r; }
    r.h = 1.0 / (-a.n); r.n = (-1.0) / a.h;
    if (!(r.h <= 1e300) || !(r.n <= 1e300)) bad = 1;
    return r;
}
static I dv(I a, I b) { return mul(a, inv(b)); }
static I sq(I a) {
    I r; double l = -a.n, h = a.h, m = mx(ab(l), ab(h)), s = mn(ab(l), ab(h));
    r.h = m * m; r.n = (l <= 0 && h >= 0) ? 0.0 : (-s) * s;
    if (!(r.h <= 1e300)) bad = 1;
    return r;
}
static I rat(double p, double q) { return dv(pt(p), pt(q)); }  /* p,q exact integers */
static double mag(I a) { return mx(ab(a.n), ab(a.h)); }
static double mid(I a) { return 0.5 * (a.h - a.n); }
static double nsqrt(double x) { /* HEURISTIC Newton iteration */
    double y; int k; if (!(x > 0)) return 0;
    y = x > 1 ? x : 1; for (k = 0; k < 200; k++) { double z = 0.5 * (y + x / y); if (ab(z - y) <= 1e-16 * z) break; y = z; }
    return y;
}
static double sqrtup(double x) { /* y with y*y >= x */
    double y, e; if (!(x > 0)) return 0;
    if (!(x < 1e300)) { bad = 1; return x; }
    y = nsqrt(x); e = 1e-16 * y;
    for (;;) { double s = -((-y) * y); if (s >= x) return y; y += e; e *= 2; }
}
static I isqrt(I a) {
    I r; double x = lo(a), y, e; if (!(x > 1e-200 && a.h < 1e300)) { bad = 1; return pt(0); }
    r.h = sqrtup(a.h);
    y = nsqrt(x); e = 1e-16 * y; while (!(y * y <= x)) { y = -((-y) + e); e *= 2; }
    r.n = -y; return r;
}
/* ---------- complex rectangles ---------- */
static C cc(I a, I b) { C r; r.r = a; r.i = b; return r; }
static C cre(I a) { return cc(a, pt(0)); }
static C cadd(C a, C b) { return cc(add(a.r, b.r), add(a.i, b.i)); }
static C csub(C a, C b) { return cc(sub(a.r, b.r), sub(a.i, b.i)); }
static C cmul(C a, C b) { return cc(sub(mul(a.r, b.r), mul(a.i, b.i)), add(mul(a.r, b.i), mul(a.i, b.r))); }
static C cs(I a, C b) { return cc(mul(a, b.r), mul(a, b.i)); }
static I cabs2(C a) { return add(sq(a.r), sq(a.i)); }
static double cmag(C a) { double x = mag(a.r), y = mag(a.i); return sqrtup(x * x + y * y); }
static C cinv(C z) { /* 1/z about the midpoint c: |1/z - 1/c| <= rho/(|c|(|c|-rho)) */
    double x = mid(z.r), y = mid(z.i), rx, ry, rho, m; C c = cc(pt(x), pt(y)); I d = cabs2(c), t; C o;
    if (!(lo(d) > 0)) { bad = 1; return z; }
    rx = mx(z.r.h - x, z.r.n + x); ry = mx(z.i.h - y, z.i.n + y); rho = sqrtup(rx * rx + ry * ry);
    m = lo(isqrt(d)); t = sub(pt(m), pt(rho));
    if (!(lo(t) > 0)) { bad = 1; return z; }
    o = cc(dv(c.r, d), dv(neg(c.i), d)); rho = dv(pt(rho), mul(pt(m), t)).h;
    o.r.n += rho; o.r.h += rho; o.i.n += rho; o.i.h += rho; return o;
}
static double dmul(double a, double b) { return -((-a) * b); }            /* product rounded down */
static double dsub(double a, double b) { return -(b - a); }               /* a-b rounded down */
static double cmin(C a) { I s = cabs2(a); return lo(s) > 0 ? lo(isqrt(s)) : 0; } /* <= |a| */
static C cw(C a, double e) { I b = iv(-e, e); return cc(add(a.r, b), add(a.i, b)); }
static C cp(double x) { return cre(pt(x)); }
static C cz(double x, double y) { return cc(pt(x), pt(y)); }
static C czero(void) { return cp(0); }
static C cneg(C a) { return cc(neg(a.r), neg(a.i)); }
static C csc(double s, C a) { return cs(pt(s), a); }
static C cdv(C a, C b) { return cmul(a, cinv(b)); }
static C ctr(C a) { return cc(pt(mid(a.r)), pt(mid(a.i))); }
static C cmuli(C a) { return cc(neg(a.i), a.r); }                          /* i a */
static int sub_i(I a, I b) { return lo(a) >= lo(b) && a.h <= b.h; }
static int sub_c(C a, C b) { return sub_i(a.r, b.r) && sub_i(a.i, b.i); }
static C cbox(double ar, double ai, double br, double bi) { return cc(iv(mn(ar, br), mx(ar, br)), iv(mn(ai, bi), mx(ai, bi))); }

/* ---------- polynomials with rectangle coefficients ---------- */
#define PD 9
static void pzero(C *p, int n) { int i; for (i = 0; i <= n; i++) p[i] = czero(); }
/* q(t) = p(x0 + h t), degree n */
static void pshift(const C *p, int n, C x0, C h, C *q) {
    C b[PD]; C hk = cp(1); int i, k;
    for (i = 0; i <= n; i++) b[i] = p[i];
    for (k = 0; k < n; k++) for (i = n - 1; i >= k; i--) b[i] = cadd(b[i], cmul(x0, b[i + 1]));
    for (k = 0; k <= n; k++) { q[k] = cmul(b[k], hk); hk = cmul(hk, h); }
}

/* ---------- black hole data ---------- */
static int S_ = -2, M_ = 2, L_ = 0;
static double ALO_ = 0.5, AHI_ = 0.5, LAMLO_ = 0.06, LAMHI_ = 0.06;
static I A_, A2_, HH_, AL_, XI_, L2_;      /* a, a^2, h=Lambda/3, a^2/L^2, Xi, L^2 */
static C DG[5], DPG[4], PG[5];             /* Delta(r), Delta'(r), P(z) */
static I RP, RC, RM;                       /* r_+, r_c, r_- */
static I KAPP, KAPC, OMP, OMC;             /* surface gravities and angular velocities */
static long NA = 0, NF = 0;                /* evaluation counters */
static int NTR = 60, NTA = 72;             /* series lengths */
static const double YT = 1.25;             /* tail ratio 1/theta */

static I Dval(I r) { /* -h r^4 + (1 - al) r^2 - 2 r + a^2 */
    I v = mul(neg(HH_), r); v = mul(v, r); v = add(v, sub(pt(1), AL_)); v = mul(v, r); v = add(v, pt(-2)); v = mul(v, r); return add(v, A2_);
}
static I DPval(I r) { /* -4 h r^3 + 2 (1 - al) r - 2 */
    I v = mul(mul(pt(-4), HH_), r); v = mul(v, r); v = add(v, mul(pt(2), sub(pt(1), AL_))); v = mul(v, r); return add(v, pt(-2));
}
/* simple real root near g, interval Newton (valid for both point and interval (a, Lambda) boxes) */
static I rroot(double g) {
    double x = g, e; int k; I X, N;
    for (k = 0; k < 60; k++) { double f = mid(Dval(pt(x))), d = mid(DPval(pt(x))), z = x - f / d; if (ab(z - x) <= 1e-15 * (1 + ab(x))) { x = z; break; } x = z; } /* HEURISTIC */
    e = 1e-13 * (1 + ab(x));
    for (k = 0; k < 45; k++) {
        X = iv(x - e, x + e); N = sub(pt(x), dv(Dval(pt(x)), DPval(X)));
        if (!bad && lo(N) > lo(X) && N.h < X.h) {
            int it;
            for (it = 0; it < 8; it++) {
                I M = N; x = mid(M); N = sub(pt(x), dv(Dval(pt(x)), DPval(M)));
                if (bad) return M;
                N = iv(mx(lo(N), lo(M)), mn(N.h, M.h));
            }
            return N;
        }
        bad = 0; e *= 2;
    }
    bad = 1; return pt(x);
}
static void setup(void) {
    A_ = (ALO_ == AHI_) ? pt(ALO_) : iv(ALO_, AHI_);
    A2_ = sq(A_);
    if (LAMLO_ == 0.06 && LAMHI_ == 0.06) { HH_ = rat(1, 50); L2_ = pt(50); }
    else { HH_ = dv(iv(LAMLO_, LAMHI_), pt(3)); L2_ = inv(HH_); }
    AL_ = mul(HH_, A2_); XI_ = add(pt(1), AL_);
    DG[0] = cre(A2_); DG[1] = cp(-2); DG[2] = cre(sub(pt(1), AL_)); DG[3] = czero(); DG[4] = cre(neg(HH_));
    DPG[0] = cp(-2); DPG[1] = cre(mul(pt(2), sub(pt(1), AL_))); DPG[2] = czero(); DPG[3] = cre(mul(pt(-4), HH_));
    PG[0] = cp(1); PG[1] = czero(); PG[2] = cre(sub(AL_, pt(1))); PG[3] = czero(); PG[4] = cre(neg(AL_));
    RM = rroot(0.1339); RP = rroot(2.0655); RC = rroot(5.7119);
    if (!(lo(RM) > 0 && RM.h < lo(RP) && RP.h < lo(RC))) bad = 1;
    /* kappa_j = |Delta'(r_j)| / (2 Xi (r_j^2 + a^2)),  Omega_j = a/(r_j^2 + a^2) */
    KAPP = dv(DPval(RP), mul(pt(2), mul(XI_, add(sq(RP), A2_))));
    KAPC = dv(neg(DPval(RC)), mul(pt(2), mul(XI_, add(sq(RC), A2_))));
    OMP = dv(A_, add(sq(RP), A2_)); OMC = dv(A_, add(sq(RC), A2_));
}

/* ---------- first order Taylor models in (w, lam) ----------
 * A model {v + a x + b y + z : |x| <= RW, |y| <= RL, |z| <= r} with rectangle coefficients v, a, b
 * encloses a function of w = wc + x, lam = lc + y on the two discs.  Products keep the linear terms
 * exactly and bound the rest, which removes the first order dependency growth of plain intervals. */
static double RW = 0, RL = 0;
typedef struct { C v, a, b; double r; } T;
static double mg(C z) { return mx(ab(z.r.n), ab(z.r.h)) + mx(ab(z.i.n), ab(z.i.h)); }   /* >= |z| on z */
static double mgl(C z) { /* <= |z| on z */
    double x = lo(z.r) > 0 ? lo(z.r) : (z.r.h < 0 ? -z.r.h : 0), y = lo(z.i) > 0 ? lo(z.i) : (z.i.h < 0 ? -z.i.h : 0);
    return mx(mx(x, y), dmul(-((-x) - y), 0.7071067811865));
}
static double ex(T t) { return mg(t.a) * RW + mg(t.b) * RL + t.r; }
static C tbox(T t) { return cw(t.v, ex(t)); }
static double tmag(T t) { return mg(t.v) + ex(t); }
static T tc(C c) { T t; t.v = c; t.a = t.b = czero(); t.r = 0; return t; }
static T tadd(T x, T y) { T t; t.v = cadd(x.v, y.v); t.a = cadd(x.a, y.a); t.b = cadd(x.b, y.b); t.r = x.r + y.r; return t; }
static T tsub(T x, T y) { T t; t.v = csub(x.v, y.v); t.a = csub(x.a, y.a); t.b = csub(x.b, y.b); t.r = x.r + y.r; return t; }
static T tsm(C c, T x) { T t; t.v = cmul(c, x.v); t.a = cmul(c, x.a); t.b = cmul(c, x.b); t.r = mg(c) * x.r; return t; }
static T tmul(T x, T y) {
    T t; t.v = cmul(x.v, y.v); t.a = cadd(cmul(x.v, y.a), cmul(x.a, y.v)); t.b = cadd(cmul(x.v, y.b), cmul(x.b, y.v));
    t.r = mg(x.v) * y.r + mg(y.v) * x.r + (mg(x.a) * RW + mg(x.b) * RL + x.r) * (mg(y.a) * RW + mg(y.b) * RL + y.r);
    return t;
}
static C cinvt(C z) { I d = add(sq(z.r), sq(z.i)); if (!(lo(d) > 0)) { bad = 1; return z; } return cc(dv(z.r, d), dv(neg(z.i), d)); }
static T tinv(T x) { /* 1/(v+t) = 1/v - t/v^2 + t^2/(v^2 (v+t)), |t| <= e < |v| */
    T t; double m = mgl(x.v), e = ex(x), m2 = dmul(m, m), q = dsub(m, e); C iv_ = cinvt(x.v), i2 = cneg(cmul(iv_, iv_));
    if (!(q > 0) || !(m2 > 0)) { bad = 1; return x; }
    t.v = iv_; t.a = cmul(i2, x.a); t.b = cmul(i2, x.b); t.r = x.r / m2 + e * e / dmul(m2, q); return t;
}
static T ti(T x) { return tsm(cz(0, 1), x); }
static T tsc(double s, T x) { return tsm(cp(s), x); }
static void tshift(const T *p, int n, C x0, C h, T *q) { /* q(t) = p(x0 + h t) */
    T b[PD]; C hk = cp(1); int i, k;
    for (i = 0; i <= n; i++) b[i] = p[i];
    for (k = 0; k < n; k++) for (i = n - 1; i >= k; i--) b[i] = tadd(b[i], tsm(x0, b[i + 1]));
    for (k = 0; k <= n; k++) { q[k] = tsm(hk, b[k]); hk = cmul(hk, h); }
}

/* ---------- series solvers ---------- */
#define NMAX 400
typedef struct { T u, w; } UW;
static double ypow(int j) { double v = 1; int k; for (k = 0; k < j; k++) v *= YT; return v; }  /* upward */
static double tailfac(int N) { /* theta^(N+1)/(1-theta), theta = 1/YT, upper bound */
    double th = 1 / YT, t = 1, e1; int k; for (k = 0; k <= N; k++) t *= th;
    e1 = dsub(1, th); if (!(e1 > 0)) { bad = 1; return 1e300; } return t / e1;
}
/* Frobenius solution x^rho sum (u_n, w_n) x^n of
 *     x d(x) u' = w,     x d(x) w' = -s e(x) w - g(x) u,
 * normalised by u_0 = 1 (ren = 0) or u_0 = (1-del)(2-del) (ren = 2), summed at x = 1.
 * d: degree 3, e: degree 3 (constants), g: degree 6; del = -s - 2 rho is the exponent difference. */
static UW frob(const C *d, const C *e, int s, const T *g, T rho, T del, int ren, int N) {
    static T U[NMAX + 1], W[NMAX + 1]; int n, j; UW o; C d0 = d[0], d02 = cmul(d0, d0); T rd = tsm(d0, rho);
    double dl = mgl(d0), du = mg(d0), Sd = 0, Se = 0, Sg = 0, G0 = tmag(g[0]), aro = tmag(rho), ade = tmag(del), as = ab(s), nu, B, eta, c1, c2, Cc = 0, tf;
    if (N > NMAX) N = NMAX;
    U[0] = tc(cp(1)); W[0] = rd;
    for (n = 1; n <= N; n++) {
        T X = tc(czero()), Y = tc(czero()), al, be, q;
        for (j = 1; j <= n && j <= 6; j++) {
            T u = U[n - j], w = W[n - j];
            if (n == 2 && ren == 2 && j == 2) { T f = tsub(tc(cp(1)), del); u = tmul(f, u); w = tmul(f, w); }   /* (1-del) u_0 */
            if (j <= 3) { T t = tsm(d[j], tadd(rho, tc(cp(n - j)))); X = tsub(X, tmul(t, u)); Y = tsub(Y, tmul(tadd(t, tc(csc(s, e[j]))), w)); }
            Y = tsub(Y, tmul(g[j], u));
        }
        al = tsm(d0, tadd(rho, tc(cp(n)))); be = tsm(d0, tadd(rho, tc(cp(n + s))));
        if (ren == 2 && n <= 2) q = tc(cs(inv(pt(n)), cinvt(d02)));                         /* det without (n - del) */
        else q = tinv(tsm(csc(n, d02), tsub(tc(cp(n)), del)));
        U[n] = tmul(tadd(tmul(be, X), Y), q); W[n] = tmul(tsub(tmul(al, Y), tmul(g[0], X)), q);
        if (ren == 2 && n == 2) { T f1 = tsub(tc(cp(1)), del), f2 = tsub(tc(cp(2)), del), F = tmul(f1, f2);  /* now every (U_k, W_k) is F (u_k, w_k) */
            U[0] = F; W[0] = tmul(F, rd); U[1] = tmul(f2, U[1]); W[1] = tmul(f2, W[1]); }
    }
    /* tail lemma (PASS01, Lemma 2): |u_n| <= Cc theta^n, |w_n| <= Cc eta theta^n for every n > N */
    for (j = 1; j <= 3; j++) { Sd += mg(d[j]) * ypow(j); Se += mg(e[j]) * ypow(j); }
    for (j = 1; j <= 6; j++) Sg += tmag(g[j]) * ypow(j);
    nu = (N + 1) + aro;
    { double q = dsub(N + 1, ade); if (!(q > 0) || N < 9) { bad = 1; q = 1; } B = dmul(dmul(dl, dl), dmul(N + 1, q)); }
    eta = sqrtup((G0 * nu * Sd + du * nu * Sg) / (nu * Sd + as * Se + 1e-300)) + 1e-300;
    c1 = du * (nu + as) * nu * Sd + eta * (nu * Sd + as * Se) + Sg;
    c2 = G0 * nu * Sd / eta + du * nu * (nu * Sd + as * Se) + du * nu * Sg / eta;
    if (!(c1 <= B) || !(c2 <= B)) bad = 1;
    for (n = N - 5; n <= N; n++) { double yp = ypow(n); Cc = mx(Cc, tmag(U[n]) * yp); Cc = mx(Cc, tmag(W[n]) * yp / eta); }
    tf = Cc * tailfac(N);
    if (!(tf < 1e200)) bad = 1;
    o.u = o.w = tc(czero()); for (n = N; n >= 0; n--) { o.u = tadd(o.u, U[n]); o.w = tadd(o.w, W[n]); }
    o.u.r += tf; o.w.r += tf * eta; return o;
}
/* Taylor step for  D(t) u' = v,  D(t) v' = -E(t) v - H(t) u  (D degree 4, E degree 3 constants, H degree 6),
 * from t = 0 to t = 1.  in: (u, w) with v = h w;  out: (u, w) at t = 1.  (PASS01, Lemma 1)     */
static UW taylor(const C *D, const C *E, const T *H, C h, UW in, int N) {
    static T U[NMAX + 1], V[NMAX + 1]; int n, j; UW o; C iD = cinvt(D[0]);
    double dl = mgl(D[0]), SD = 0, SE = 0, SH = 0, eta, Cc = 0, tf;
    if (N > NMAX) N = NMAX;
    U[0] = in.u; V[0] = tsm(h, in.w);
    for (n = 0; n < N; n++) {
        T X = V[n], Y = tc(czero()); C q = cs(inv(pt(n + 1)), iD);
        for (j = 1; j <= 4 && j <= n + 1; j++) { C t = csc(n + 1 - j, D[j]); X = tsub(X, tsm(t, U[n + 1 - j])); Y = tsub(Y, tsm(t, V[n + 1 - j])); }
        for (j = 0; j <= 3 && j <= n; j++) Y = tsub(Y, tsm(E[j], V[n - j]));
        for (j = 0; j <= 6 && j <= n; j++) Y = tsub(Y, tmul(H[j], U[n - j]));
        U[n + 1] = tsm(q, X); V[n + 1] = tsm(q, Y);
    }
    for (j = 1; j <= 4; j++) SD += mg(D[j]) * ypow(j);
    for (j = 0; j <= 3; j++) SE += mg(E[j]) * ypow(j);
    for (j = 0; j <= 6; j++) SH += tmag(H[j]) * ypow(j);
    eta = SH > 0 ? sqrtup(SH) : 1;
    if (!(dl > 0) || N < 9) { bad = 1; dl = 1; }
    if (!(eta * YT / dmul(dl, N + 1) + SD / dl <= 1)) bad = 1;
    if (!((SE + SH / eta) * YT / dmul(dl, N + 1) + SD / dl <= 1)) bad = 1;
    for (n = N - 6; n <= N; n++) { double yp = ypow(n); Cc = mx(Cc, tmag(U[n]) * yp); Cc = mx(Cc, tmag(V[n]) * yp / eta); }
    tf = Cc * tailfac(N);
    if (!(tf < 1e200)) bad = 1;
    o.u = o.w = tc(czero()); for (n = N; n >= 0; n--) { o.u = tadd(o.u, U[n]); o.w = tadd(o.w, V[n]); }
    o.u.r += tf; o.w.r += tf * eta; o.w = tsm(cinvt(h), o.w); return o;
}

/* ---------- radial schedule (HEURISTIC choice of points; every step is checked by the tail lemma) ---------- */
#define MSTEP 40
typedef struct { double p; double h; C D[5], E0[4]; } Stp;     /* regular step: Delta, Delta' Taylor coefficients times h^k */
static Stp IN[MSTEP], OUT[MSTEP]; static int NIN = 0, NOUT = 0;
static double EIN, EOUT, RMATCH;                               /* ends of the two Frobenius steps, matching radius */
static C FDin[4], FEin[4], FDout[4], FEout[4]; static C HIN, HOUT; /* Frobenius data d, e and steps */
static void tayD(double x0, double *c) { /* float Taylor coefficients of Delta at x0 (HEURISTIC use only) */
    double h = mid(HH_), oma = 1.0 - mid(AL_);
    c[0] = mid(Dval(pt(x0))); c[1] = mid(DPval(pt(x0))); c[2] = oma - 6.0 * h * x0 * x0; c[3] = -4.0 * h * x0; c[4] = -h;
}
static double sfrac(const double *c, int j0, double h) { double s = 0, t = 1; int k; for (k = j0 + 1; k <= 4; k++) { t *= ab(h) * YT; s += ab(c[k]) * t; } return s / ab(c[j0]); }
static double maxh(double x0, int j0, double lim) { /* largest |h| with sfrac <= lim  (HEURISTIC) */
    double c[5], a = 0, b = 20; int it; tayD(x0, c);
    for (it = 0; it < 60; it++) { double h = 0.5 * (a + b); if (sfrac(c, j0, h) > lim) b = h; else a = h; }
    return a;
}
static double grid(double x) { double q = 1.0 / 4096; long k = (long)(x / q); return k * q; }
static void mkstep(Stp *s, double p, double h) {
    C c0 = cp(p), hh = cp(h); s->p = p; s->h = h;
    pshift(DG, 4, c0, hh, s->D); pshift(DPG, 3, c0, hh, s->E0);
}
static void schedule(void) {
    double rp = mid(RP), rc = mid(RC), hp, hc, p, q; C tmp[5]; int k;
    hp = maxh(rp, 1, 0.55); hc = maxh(rc, 1, 0.55);
    EIN = grid(rp + hp); EOUT = grid(rc - hc) + 1.0 / 4096;
    p = EIN; q = EOUT; NIN = NOUT = 0;
    while (p < q) {
        double a = grid(maxh(p, 0, 0.55)), b = grid(maxh(q, 0, 0.55));
        if (!(a > 0 && b > 0) || NIN >= MSTEP - 1 || NOUT >= MSTEP - 1) { bad = 1; break; }
        if (p + a >= q) { mkstep(&IN[NIN++], p, q - p); p = q; break; }
        if (q - b <= p) { mkstep(&OUT[NOUT++], q, p - q); q = p; break; }
        if (a >= b) { mkstep(&IN[NIN++], p, a); p += a; } else { mkstep(&OUT[NOUT++], q, -b); q -= b; }
    }
    RMATCH = p;
    /* Frobenius data at the horizons: Delta(r_h + h x) = h x d(x), e(x) = Delta'(r_h + h x) */
    HIN = cre(sub(pt(EIN), RP)); HOUT = cre(sub(pt(EOUT), RC));
    pshift(DG, 4, cre(RP), HIN, tmp); for (k = 0; k <= 3; k++) FDin[k] = cdv(tmp[k + 1], HIN);
    pshift(DPG, 3, cre(RP), HIN, FEin);
    pshift(DG, 4, cre(RC), HOUT, tmp); for (k = 0; k <= 3; k++) FDout[k] = cdv(tmp[k + 1], HOUT);
    pshift(DPG, 3, cre(RC), HOUT, FEout);
}

/* ---------- the two Wronskians ---------- */
static void Gpoly(T w, T lam, T *G) { /* G(r) = K^2 - i s K Delta' + Delta V0, degree 6 */
    T K[3], V[3]; int i, j; double s = S_, m = M_; I am = mul(A_, pt(m));
    K[0] = tsm(cre(XI_), tsub(tsm(cre(A2_), w), tc(cre(am)))); K[1] = tc(czero()); K[2] = tsm(cre(XI_), w);
    /* V0 = s(1 - a^2/L^2) - lam + 2 Xi^2 a m w - a^2 Xi^2 w^2 */
    V[0] = tadd(tsub(tc(cre(mul(pt(s), sub(pt(1), AL_)))), lam), tsub(tsm(cre(mul(pt(2), mul(sq(XI_), am))), w), tsm(cre(mul(A2_, sq(XI_))), tmul(w, w))));
    V[1] = ti(tsm(cre(mul(pt(4 * s), XI_)), w));
    V[2] = tc(cre(neg(dv(pt(2 * (1 + 3 * s + 2 * s * s)), L2_))));
    for (i = 0; i <= 6; i++) G[i] = tc(czero());
    for (i = 0; i <= 2; i++) for (j = 0; j <= 2; j++) G[i + j] = tadd(G[i + j], tmul(K[i], K[j]));
    for (i = 0; i <= 2; i++) for (j = 0; j <= 3; j++) G[i + j] = tsub(G[i + j], ti(tsc(s, tsm(DPG[j], K[i]))));
    for (i = 0; i <= 2; i++) for (j = 0; j <= 4; j++) G[i + j] = tadd(G[i + j], tsm(DG[j], V[i]));
}
static T Kat(T w, I r) { return tsm(cre(XI_), tsub(tsm(cre(add(sq(r), A2_)), w), tc(cre(mul(A_, pt(M_)))))); }
static UW radial_side(T w, T lam, int out) {
    T G[7], g[7], rho, del, K; C iDp; UW y; int i, k; double s = S_;
    Gpoly(w, lam, G);
    if (!out) { K = Kat(w, RP); iDp = cinv(cre(DPval(RP))); rho = tsub(tc(cp(-s)), ti(tsm(iDp, K))); }   /* -s - i K/Delta' */
    else { K = Kat(w, RC); iDp = cinv(cre(DPval(RC))); rho = ti(tsm(iDp, K)); }                       /* i K/Delta'      */
    del = tsub(tc(cp(-s)), tsc(2, rho));
    tshift(G, 6, cre(out ? RC : RP), out ? HOUT : HIN, g);
    y = frob(out ? FDout : FDin, out ? FEout : FEin, S_, g, rho, del, (out && S_ == -2) ? 2 : 0, NTR);
    for (i = 0; i < (out ? NOUT : NIN); i++) { Stp *st = out ? &OUT[i] : &IN[i]; C E[4], hh = cp(st->h), h2 = cmul(hh, hh); T H[7];
        tshift(G, 6, cp(st->p), hh, g);
        for (k = 0; k <= 3; k++) E[k] = cmul(csc(s, hh), st->E0[k]);
        for (k = 0; k <= 6; k++) H[k] = tsm(h2, g[k]);
        y = taylor(st->D, E, H, hh, y, NTR); }
    return y;
}
static T radial(T w, T lam) { UW a = radial_side(w, lam, 0), b = radial_side(w, lam, 1); NF++; return tsub(tmul(a.u, b.w), tmul(a.w, b.u)); }

static void Qpoly(T w, T lam, T *Q) { /* angular polynomial Q(z), degree 6 */
    T nu = tsm(cre(A_), w), L[3]; C J[4], om2[3]; int i, j; double s = S_, m = M_; I Xi2 = sq(XI_), Xi3 = mul(Xi2, XI_);
    J[0] = cre(mul(XI_, pt(m))); J[1] = cre(mul(pt(s), sub(pt(1), AL_))); J[2] = czero(); J[3] = cre(mul(pt(2 * s), AL_));
    om2[0] = cp(1); om2[1] = czero(); om2[2] = cp(-1);
    for (i = 0; i <= 6; i++) Q[i] = tc(czero());
    /* (lam - 2 al (1+2s^2) z^2) P */
    L[0] = lam; L[1] = tc(czero()); L[2] = tc(cre(neg(mul(pt(2 * (1 + 2 * s * s)), AL_))));
    for (i = 0; i <= 2; i++) for (j = 0; j <= 4; j++) Q[i + j] = tadd(Q[i + j], tsm(PG[j], L[i]));
    /* z^2 (1-z^2) [ -2 al Xi^2 m nu + Xi^3 nu^2 ] */
    { T c = tadd(tsm(cre(mul(neg(mul(pt(2 * m), AL_)), Xi2)), nu), tsm(cre(Xi3), tmul(nu, nu)));
      for (j = 0; j <= 2; j++) Q[2 + j] = tadd(Q[2 + j], tsm(om2[j], c)); }
    /* -2 s nu Xi^2 z (1-z^2) */
    { T c = tsm(cre(mul(pt(-2 * s), Xi2)), nu); for (j = 0; j <= 2; j++) Q[1 + j] = tadd(Q[1 + j], tsm(om2[j], c)); }
    /* - J^2 */
    for (i = 0; i <= 3; i++) for (j = 0; j <= 3; j++) Q[i + j] = tsub(Q[i + j], tc(cmul(J[i], J[j])));
}
static C ADin[4], ADout[4]; /* angular d(x) at z = +1 (h = -1) and z = -1 (h = +1) */
static void angsetup(void) {
    C t[5]; int k;
    pshift(PG, 4, cp(1), cp(-1), t); for (k = 0; k <= 3; k++) ADin[k] = cneg(t[k + 1]);
    pshift(PG, 4, cp(-1), cp(1), t); for (k = 0; k <= 3; k++) ADout[k] = t[k + 1];
}
static T angular(T w, T lam) {
    T Q[7], g[7]; C e0[4]; UW a, b; double r1 = ab(M_ + S_) * 0.5, r2 = ab(M_ - S_) * 0.5;
    pzero(e0, 3); Qpoly(w, lam, Q);
    tshift(Q, 6, cp(1), cp(-1), g); a = frob(ADin, e0, 0, g, tc(cp(r1)), tc(cp(-2 * r1)), 0, NTA);
    tshift(Q, 6, cp(-1), cp(1), g); b = frob(ADout, e0, 0, g, tc(cp(r2)), tc(cp(-2 * r2)), 0, NTA);
    NA++;
    return tsub(tmul(a.u, b.w), tmul(a.w, b.u));
}
/* enclosures of A and F for w in the disc |w - wc| <= rw and lam in |lam - lc| <= rl */
static T TW_, TL_;
static C SLOPE;   /* lam = lc + SLOPE (w - wc) + y: a linear model of lam(w) on the w disc (0 if unused) */
static void tvars(C wc, double rw, C lc, double rl) {
    RW = rw; RL = rl; TW_ = tc(wc); TW_.a = cp(1); TL_ = tc(lc); TL_.a = SLOPE; TL_.b = cp(1);
}
static C Aenc(C wc, double rw, C lc, double rl) { tvars(wc, rw, lc, rl); return tbox(angular(TW_, TL_)); }
static C Fenc(C wc, double rw, C lc, double rl) { tvars(wc, rw, lc, rl); return tbox(radial(TW_, TL_)); }
/* centre and L1 radius (>= Euclidean radius) of the box spanned by two points */
static double crad(double ar, double ai, double br, double bi, double *cr, double *ci) {
    *cr = 0.5 * (ar + br); *ci = 0.5 * (ai + bi);
    return mx(mx(ar - *cr, *cr - ar), mx(br - *cr, *cr - br)) + mx(mx(ai - *ci, *ci - ai), mx(bi - *ci, *ci - bi));
}

/* ---------- winding numbers by half planes ---------- */
typedef struct { int first, prev, q, ok, n; } Wind;
static int hp(C E) { if (lo(E.r) > 0) return 0; if (lo(E.i) > 0) return 1; if (E.r.h < 0) return 2; if (E.i.h < 0) return 3; return -1; }
static void winit(Wind *W) { W->first = W->prev = -1; W->q = 0; W->ok = 1; W->n = 0; }
static void wadd(Wind *W, int h) {
    W->n++;
    if (W->prev < 0) { W->first = W->prev = h; return; }
    { int d = (h - W->prev + 4) % 4; if (d == 1) W->q++; else if (d == 3) W->q--; else if (d == 2) W->ok = 0; }
    W->prev = h;
}
static void wclose(Wind *W) { if (W->prev >= 0) { int d = (W->first - W->prev + 4) % 4; if (d == 1) W->q++; else if (d == 3) W->q--; else if (d == 2) W->ok = 0; } if (W->q % 4) W->ok = 0; }

/* lambda square: winding of lam -> A(B, lam) around the square of half width rho about lc */
static double WCR, WCI, WRR;   /* current w disc */
static int lampiece(double ar, double ai, double br, double bi, int dep, Wind *W) {
    C E; int h, sv = bad; double cr, ci, rl = crad(ar, ai, br, bi, &cr, &ci);
    bad = 0; E = Aenc(cz(WCR, WCI), WRR, cz(cr, ci), rl); h = hp(E);
    if (bad || h < 0) {
        double mr = 0.5 * (ar + br), mi = 0.5 * (ai + bi);
        bad = sv; if (dep <= 0) { W->ok = 0; return 0; }
        return lampiece(ar, ai, mr, mi, dep - 1, W) && lampiece(mr, mi, br, bi, dep - 1, W);
    }
    bad = sv; wadd(W, h); return 1;
}
static int lamcount(double wcr, double wci, double rw, double lr, double li, double rho, int nsub, int maxdep, C *Lb) {
    double x0 = lr - rho, x1 = lr + rho, y0 = li - rho, y1 = li + rho, P[5][2]; int e, k; Wind W;
    P[0][0] = x0; P[0][1] = y0; P[1][0] = x1; P[1][1] = y0; P[2][0] = x1; P[2][1] = y1; P[3][0] = x0; P[3][1] = y1; P[4][0] = x0; P[4][1] = y0;
    winit(&W); *Lb = cw(cbox(x0, y0, x1, y1), mg(SLOPE) * rw); WCR = wcr; WCI = wci; WRR = rw;
    for (e = 0; e < 4; e++) { double ar = P[e][0], ai = P[e][1], dr = (P[e + 1][0] - ar) / nsub, di = (P[e + 1][1] - ai) / nsub, pr = ar, pi = ai;
        for (k = 1; k <= nsub; k++) { double qr = k == nsub ? P[e + 1][0] : ar + k * dr, qi = k == nsub ? P[e + 1][1] : ai + k * di;
            if (!lampiece(pr, pi, qr, qi, maxdep, &W)) return -1;
            pr = qr; pi = qi; } }
    wclose(&W); if (!W.ok) return -1; return W.q / 4;
}

/* ---------- floating point helpers (HEURISTIC) ---------- */
typedef struct { double x, y; } Z;
static Z zz(double x, double y) { Z r; r.x = x; r.y = y; return r; }
static Z zmid(C a) { return zz(mid(a.r), mid(a.i)); }
static Z zsub(Z a, Z b) { return zz(a.x - b.x, a.y - b.y); }
static Z zdiv(Z a, Z b) { double d = b.x * b.x + b.y * b.y; return zz((a.x * b.x + a.y * b.y) / d, (a.y * b.x - a.x * b.y) / d); }
static double zab(Z a) { return nsqrt(a.x * a.x + a.y * a.y); }
static Z Apt(Z w, Z l) { Z r; int sv = bad; r = zmid(Aenc(cz(w.x, w.y), 0, cz(l.x, l.y), 0)); bad = sv; return r; }
static Z Fpt(Z w, Z l) { Z r; int sv = bad; r = zmid(Fenc(cz(w.x, w.y), 0, cz(l.x, l.y), 0)); bad = sv; return r; }
static Z lamf(Z w, Z l) { /* Newton for A(w, .) = 0 */
    int k; for (k = 0; k < 30; k++) { double h = 1e-6 * (1 + zab(l)); Z f = Apt(w, l), d = zsub(Apt(w, zz(l.x + h, l.y)), Apt(w, zz(l.x - h, l.y))), dl;
        d.x /= 2 * h; d.y /= 2 * h; dl = zdiv(f, d); l = zsub(l, dl); if (zab(dl) < 1e-13 * (1 + zab(l))) break; }
    return l;
}
static Z LG; /* running guess for lambda */
static Z Gpt(Z w) { LG = lamf(w, LG); return Fpt(w, LG); }
static Z qnmf(Z w) { /* Newton for F(w, lam(w)) = 0 */
    int k; for (k = 0; k < 40; k++) { double h = 1e-6; Z f = Gpt(w), a = Gpt(zz(w.x + h, w.y)), b = Gpt(zz(w.x - h, w.y)), d = zsub(a, b), dw;
        d.x /= 2 * h; d.y /= 2 * h; dw = zdiv(f, d); w = zsub(w, dw); if (zab(dw) < 1e-12) break; }
    LG = lamf(w, LG); return w;
}

/* ---------- certified pieces of the frequency contour ---------- */
static C LGLOB;           /* global lambda square (closed box) */
static double KRHO = 6;   /* lambda radius / (|lambda'| r_B) */
static long NPIECE = 0, NFAILP = 0; static int VERB = 0;
static int gpiece(double ar, double ai, double br, double bi, int dep, Wind *W) {
    C Lb, E; double cr, ci, rB = crad(ar, ai, br, bi, &cr, &ci), sl, rho, eps; Z c = zz(cr, ci), l0, l1; int t, h, ok = 0, sv;
    /* HEURISTIC: lam and its slope at the centre; the certified square is for mu = lam - l0 - SLOPE (w - c) */
    l0 = LG = lamf(c, LG); eps = 1e-5; l1 = lamf(zz(c.x + eps, c.y), l0); sl = zab(zsub(l1, l0)) / eps;
    SLOPE = cz((l1.x - l0.x) / eps, (l1.y - l0.y) / eps);
    rho = KRHO * (sl + 1.0) * rB * rB + 1e-11 * (1 + zab(l0)) + 2.0 * (AHI_ - ALO_) + 4.0 * (LAMHI_ - LAMLO_);
    for (t = 0; t < 6 && !ok; t++) { if (lamcount(cr, ci, rB, l0.x, l0.y, rho, 4, 3, &Lb) == 1 && sub_c(Lb, LGLOB)) ok = 1; else rho *= 8; }
    if (ok) { sv = bad; bad = 0; E = Fenc(cz(cr, ci), rB, cz(l0.x, l0.y), 2 * rho); h = hp(E); if (bad) h = -1; bad = sv; } else h = -1;
    SLOPE = czero();
    if (h < 0) {
        double mr = 0.5 * (ar + br), mi = 0.5 * (ai + bi);
        if (VERB) { fprintf(stderr, "split dep=%d w=%.6g%+.6gi rB=%.3g rho=%.3g lam-ok=%d", dep, cr, ci, rB, rho, ok); if (ok) { fprintf(stderr, " E: "); fprintf(stderr, "[%.4g,%.4g]+i[%.4g,%.4g]", lo(E.r), E.r.h, lo(E.i), E.i.h); } fprintf(stderr, "\n"); }
        if (dep <= 0) { W->ok = 0; NFAILP++; return 0; }
        return gpiece(ar, ai, mr, mi, dep - 1, W) && gpiece(mr, mi, br, bi, dep - 1, W);
    }
    NPIECE++; wadd(W, h); return 1;
}
/* winding of w -> F(w, lam(w)) around the rectangle [x0,x1] x [y0,y1], counterclockwise */
static int fcount(double x0, double x1, double y0, double y1, int nsub, int *okp) {
    double P[5][2]; int e, k; Wind W;
    P[0][0] = x0; P[0][1] = y0; P[1][0] = x1; P[1][1] = y0; P[2][0] = x1; P[2][1] = y1; P[3][0] = x0; P[3][1] = y1; P[4][0] = x0; P[4][1] = y0;
    winit(&W);
    for (e = 0; e < 4; e++) { double ar = P[e][0], ai = P[e][1], dr = (P[e + 1][0] - ar) / nsub, di = (P[e + 1][1] - ai) / nsub, pr = ar, pi = ai;
        for (k = 1; k <= nsub; k++) { double qr = k == nsub ? P[e + 1][0] : ar + k * dr, qi = k == nsub ? P[e + 1][1] : ai + k * di;
            if (!gpiece(pr, pi, qr, qi, 18, &W)) { *okp = 0; return 0; }
            pr = qr; pi = qi; } }
    wclose(&W); *okp = W.ok; return W.q / 4;
}
/* lambda(w) is the unique zero of A(w,.) in the global square for every w in the rectangle */
static long NGB = 0;
static int gcert(double x0, double x1, double y0, double y1, double lr, double li, double R, int dep) {
    C Lb; double cr, ci, rw = crad(x0, y0, x1, y1, &cr, &ci); if (lamcount(cr, ci, rw, lr, li, R, 8, 10, &Lb) == 1) { NGB++; return 1; }
    if (dep <= 0) return 0;
    { double xm = 0.5 * (x0 + x1), ym = 0.5 * (y0 + y1);
      return gcert(x0, xm, y0, ym, lr, li, R, dep - 1) && gcert(xm, x1, y0, ym, lr, li, R, dep - 1) && gcert(xm, x1, ym, y1, lr, li, R, dep - 1) && gcert(x0, xm, ym, y1, lr, li, R, dep - 1); }
}
/* poles of the normalised Frobenius solutions: r_c side delta = n >= 3 at w = m Om_c - i (n-2) kap_c,
   r_+ side delta = n >= 1 at w = m Om_+ - i (n+2) kap_+.  Returns 1 if the rectangle holds none.  */
static int nopoles(double x0, double x1, double y0, double y1) {
    int n; I xr = iv(x0, x1), yr = iv(y0, y1), lc = mul(pt(M_), OMC), lp = mul(pt(M_), OMP);
    for (n = 3; n < 4000; n++) { I im = mul(pt(-(n - 2)), KAPC); if (im.h < y0) break; if (!(lc.h < x0 || lo(lc) > x1) && !(im.h < y0 || lo(im) > y1)) return 0; }
    for (n = 1; n < 4000; n++) { I im = mul(pt(-(n + 2)), KAPP); if (im.h < y0) break; if (!(lp.h < x0 || lo(lp) > x1) && !(im.h < y0 || lo(im) > y1)) return 0; }
    (void)xr; (void)yr; return 1;
}
/* decimal output that stays a valid bound whatever rounding printf uses: widen by 2^-28 relative
   (more than the 5e-11 relative error of %.10g), then print */
static const char *dn(double v) { static char s[8][40]; static int i; double w = dsub(dsub(v, ab(v) * 3.7252902984619141e-09), 1e-300); i = (i + 1) & 7; snprintf(s[i], 40, "%.10g", w); return s[i]; }
static const char *up(double v) { static char s[8][40]; static int i; double w = v + ab(v) * 3.7252902984619141e-09 + 1e-300; i = (i + 1) & 7; snprintf(s[i], 40, "%.10g", w); return s[i]; }
static void pc(const char *t, C a) { printf("%s [%s, %s] + i [%s, %s]\n", t, dn(lo(a.r)), up(a.r.h), dn(lo(a.i)), up(a.i.h)); }

static double lamstart(void) { int l = L_ > 0 ? L_ : (M_ > 2 ? M_ : 2); return (double)(l * (l + 1) - S_ * S_); }

int main(int ac, char **av) {
    const char *mode = ac > 1 ? av[1] : "cert"; int i, nsub = 16; double dw = 0, dl = 0, qr = 0, qi = 0, hw = 1.0 / 128, wr = 0.1, wi = 0.05, lr = 0, li = 0, RG = 2;
    for (i = 2; i < ac; i++) {
        if (!strncmp(av[i], "m=", 2)) M_ = atoi(av[i] + 2);
        else if (!strncmp(av[i], "l=", 2)) L_ = atoi(av[i] + 2);
        else if (!strcmp(av[i], "-v")) VERB = 1;
        else if (!strncmp(av[i], "s=", 2)) S_ = atoi(av[i] + 2);
        else if (!strncmp(av[i], "nsub=", 5)) nsub = atoi(av[i] + 5);
        else if (!strncmp(av[i], "N=", 2)) NTR = atoi(av[i] + 2);
        else if (!strncmp(av[i], "NA=", 3)) NTA = atoi(av[i] + 3);
        else if (!strncmp(av[i], "krho=", 5)) KRHO = strtod(av[i] + 5, 0);
        else if (!strncmp(av[i], "rg=", 3)) RG = strtod(av[i] + 3, 0);
        else if (!strncmp(av[i], "hw=", 3)) hw = strtod(av[i] + 3, 0);
        else if (!strncmp(av[i], "dw=", 3)) dw = strtod(av[i] + 3, 0);
        else if (!strncmp(av[i], "dl=", 3)) dl = strtod(av[i] + 3, 0);
        else if (!strncmp(av[i], "q=", 2)) sscanf(av[i] + 2, "%lf,%lf", &qr, &qi);
        else if (!strncmp(av[i], "w=", 2)) sscanf(av[i] + 2, "%lf,%lf", &wr, &wi);
        else if (!strncmp(av[i], "lam=", 4)) sscanf(av[i] + 4, "%lf,%lf", &lr, &li);
        else if (!strncmp(av[i], "a=", 2)) { if (strchr(av[i] + 2, ',')) sscanf(av[i] + 2, "%lf,%lf", &ALO_, &AHI_); else ALO_ = AHI_ = strtod(av[i] + 2, 0); }
        else if (!strncmp(av[i], "Lam=", 4)) { if (strchr(av[i] + 4, ',')) sscanf(av[i] + 4, "%lf,%lf", &LAMLO_, &LAMHI_); else LAMLO_ = LAMHI_ = strtod(av[i] + 4, 0); }
    }
    set_upward(); SLOPE = czero();
    if ((get_csr() & 0x6000u) != 0x4000u) { printf("rounding mode not set\n"); return 2; }
    setup(); angsetup(); schedule();
    if (bad) { printf("setup failure\n"); return 2; }
    if (ALO_ == AHI_ && LAMLO_ == LAMHI_)
        printf("KdS Teukolsky s=%d, M=1, Lambda=%.10g, a=%.10g, m=%d\n", S_, LAMLO_, ALO_, M_);
    else
        printf("KdS Teukolsky s=%d, M=1, Lambda in [%.10g, %.10g], a in [%.10g, %.10g], m=%d\n", S_, LAMLO_, LAMHI_, ALO_, AHI_, M_);
    printf("r_- in [%s, %.17g]\nr_+ in [%s, %.17g]\nr_c in [%s, %.17g]\n", dn(lo(RM)), RM.h, dn(lo(RP)), RP.h, dn(lo(RC)), RC.h);
    printf("kappa_+ in [%s, %.12g], kappa_c in [%s, %.12g], Omega_+ in [%s, %.12g], Omega_c in [%s, %.12g]\n", dn(lo(KAPP)), KAPP.h, dn(lo(KAPC)), KAPC.h, dn(lo(OMP)), OMP.h, dn(lo(OMC)), OMC.h);
    printf("radial schedule: Frobenius r_+ -> %.10g, %d steps, match at r = %.10g, %d steps, Frobenius %.10g <- r_c; N = %d, angular N = %d\n", EIN, NIN, RMATCH, NOUT, EOUT, NTR, NTA);
    if (!strcmp(mode, "diag")) {
        C a, f; bad = 0;
        a = Aenc(cz(wr, wi), dw, cz(lr, li), dl); printf("bad after A: %d\n", bad); bad = 0;
        { UW p; tvars(cz(wr, wi), dw, cz(lr, li), dl); p = radial_side(TW_, TL_, 0); printf("bad after inner: %d\n", bad); bad = 0; p = radial_side(TW_, TL_, 1); printf("bad after outer: %d\n", bad); bad = 0; (void)p; }
        f = Fenc(cz(wr, wi), dw, cz(lr, li), dl); pc("A =", a); pc("F =", f); printf("bad=%d\n", bad);
        { UW p, q; tvars(cz(wr, wi), dw, cz(lr, li), dl); p = radial_side(TW_, TL_, 0); q = radial_side(TW_, TL_, 1); pc("Rin =", tbox(p.u)); pc("DRin' =", tbox(p.w)); pc("Rout =", tbox(q.u)); pc("DRout' =", tbox(q.w)); }
        return 0;
    }
    if (!strcmp(mode, "qnm")) { Z q; LG = zz(lamstart(), 0); q = qnmf(zz(qr, qi)); printf("float mode (HEURISTIC, not certified): w = %.12f %+.12f i, lambda = %.12f %+.12f i, |F| = %.3g\n", q.x, q.y, LG.x, LG.y, zab(Fpt(q, LG))); return 0; }
    if (!strcmp(mode, "cert") || !strcmp(mode, "sab") || !strcmp(mode, "ctl") || !strcmp(mode, "pole")) {
        I ws = dv(mul(pt(2), A_), sub(add(mul(L2_, XI_), pt(0)), sq(add(RM, RC))));   /* 2a/(L^2 Xi - (r_- + r_c)^2) */
        double x0, x1, y0, y1, R; Z l0; int nz, ok, ng; long na0, nf0;
        if (bad) { printf("ws failure\n"); return 2; }
        if (!strcmp(mode, "cert")) {
            R = (double)((long)(mul(pt(ab(M_)), ws).h * 1024) + 2) / 1024;
            x0 = -R; x1 = R; y0 = 0; y1 = R;
            printf("Casals-Teixeira da Costa radius |m| * 2a/(L^2 Xi - (r_- + r_c)^2) in [%s, %.12g]; rectangle [-%.10g, %.10g] x [0, %.10g]\n",
                   dn(lo(mul(pt(ab(M_)), ws))), mul(pt(ab(M_)), ws).h, R, R, R);
        } else if (!strcmp(mode, "pole")) {
            double px = mid(mul(pt(M_), OMC)), py = -mid(KAPC);
            double cx = (double)(long)(px * 65536 + (px >= 0 ? 0.5 : -0.5)) / 65536;
            double cy = (double)(long)(py * 65536 + (py >= 0 ? 0.5 : -0.5)) / 65536;
            x0 = cx - hw; x1 = cx + hw; y0 = cy - hw; y1 = cy + hw;
            printf("pole sabotage square [%.10g, %.10g] x [%.10g, %.10g]\n", x0, x1, y0, y1);
        } else {
            Z q; double cx, cy; LG = zz(lamstart(), 0); q = qnmf(zz(qr, qi));
            printf("float mode (HEURISTIC, not certified): w = %.12f %+.12f i, lambda = %.12f %+.12f i\n", q.x, q.y, LG.x, LG.y);
            if (!strcmp(mode, "ctl")) q.x += 3 * hw;
            cx = (double)(long)(q.x * 65536 + (q.x >= 0 ? 0.5 : -0.5)) / 65536;
            cy = (double)(long)(q.y * 65536 + (q.y >= 0 ? 0.5 : -0.5)) / 65536;
            x0 = cx - hw; x1 = cx + hw; y0 = cy - hw; y1 = cy + hw;
            printf("%s square [%.10g, %.10g] x [%.10g, %.10g]\n", strcmp(mode, "ctl") ? "sabotage" : "control", x0, x1, y0, y1);
        }
        if (!nopoles(x0, x1, y0, y1)) { printf("FAIL: Frobenius pole inside\n"); return 1; }
        LG = zz(lamstart(), 0); l0 = lamf(zz(0.5 * (x0 + x1), 0.5 * (y0 + y1)), LG); LG = l0;
        l0.x = (double)(long)(l0.x * 1024) / 1024; l0.y = (double)(long)(l0.y * 1024) / 1024;
        na0 = NA; ng = gcert(x0, x1, y0, y1, l0.x, l0.y, RG, 8);
        LGLOB = cbox(l0.x - RG, l0.y - RG, l0.x + RG, l0.y + RG);
        printf("lambda branch: unique zero of A(w,.) in the square |Re - (%.6g)|, |Im - (%.6g)| <= %.4g for all w in the rectangle: %s (%ld boxes, %ld A-evaluations)\n",
               l0.x, l0.y, RG, ng ? "CERTIFIED" : "FAILED", NGB, NA - na0);
        if (!ng) return 1;
        na0 = NA; nf0 = NF; LG = lamf(zz(x0, y0), LG);
        nz = fcount(x0, x1, y0, y1, nsub, &ok);
        printf("contour: %ld certified pieces, %ld A-evaluations, %ld F-evaluations\n", NPIECE, NA - na0, NF - nf0);
        if (!ok) { printf("RESULT m=%d: FAILED (%ld unresolved pieces)\n", M_, NFAILP); return 1; }
        printf("RESULT m=%d: winding number W = %d, i.e. exactly %d zero(s) of F(w, lam(w)) in the closed rectangle\n", M_, nz, nz);
        printf("TOTAL m=%d: %ld A-evaluations, %ld F-evaluations, %ld lambda boxes, %ld contour pieces\n", M_, NA, NF, NGB, NPIECE);
        return 0;
    }
    if (!strcmp(mode, "lamtest")) { /* a square around two angular eigenvalues must give 2 */
        C Lb; int c1, c2; double l1 = lamstart(); int l = M_ > 2 ? M_ : 2; double l2 = (l + 1) * (l + 2) - S_ * S_, cxr = 0.5 * (l1 + l2), rr = 0.5 * (l2 - l1) + 2;
        c1 = lamcount(wr, wi, 0, l1, 0, 2, 8, 10, &Lb); c2 = lamcount(wr, wi, 0, cxr, 0, rr, 16, 10, &Lb);
        printf("lamtest w = %g %+g i: square about lambda_l: %d zero(s); square about lambda_l and lambda_l+1: %d zero(s)\n", wr, wi, c1, c2);
        return 0;
    }
    printf("unknown mode\n"); return 2;
}
