/* kds_spin2_scc_2d.c
 *
 * Standalone C99 interval certificate on a GENUINE 2D OPEN CARTESIAN RECTANGLE of rotating
 * Kerr-de Sitter black holes in (a/M, Lambda M^2):
 *
 *   For every real (a/M, Lambda M^2) in [a_left, a_right] x [Lam_lo, Lam_hi], proves the
 *   existence of a unique continuous 2D sheet of spin s = -2 gravitational Teukolsky quasinormal
 *   modes (omega(a, Lambda), lambda(a, Lambda)) with:
 *     (1) 0 < beta_grav(a, Lambda) = -Im(omega) / kappa_- < 1/2, and
 *     (2) |W_CH(a, Lambda)| > 0 (nonvanishing Cauchy-horizon connection Wronskian).
 *
 * Parameterization:
 *   x(t, s) = x0 + dx * t + gam * dh * s,   h(s) = h0 + dh * s   (Lambda M^2 = 3 h),
 *   for (t, s) in [-1, 1]^2, with linear shear gam chosen so a(x(+-1, s), h(s)) is nearly
 *   constant in s, maximizing the inscribed Cartesian rectangle [a_left, a_right] x [3 h_l, 3 h_r].
 *
 * Proof engine:
 *   Exact iterated 2D Chebyshev-Hermite remainder theorem on NC x NC (24 x 24) Chebyshev nodes:
 *     sup_{[-1,1]^2} |g(t, s)| <= LEB^2 * max_{j,k} |g(t_j, s_k)|
 *                               + LEB * E0 * sup_{t in dE_t, s in [-1,1]} |g(t, s)|
 *                               + E0 * sup_{t in [-1,1], s in dE_s} |g(t, s)|,
 *   combined with 1D maximum modulus in s (sup_{[-1,1]^2} |AF| <= sup_{[-1,1] x dE_s} |AF|),
 *   1D maximum modulus on a circumscribing 16-gon in u, QR-reframed first-order Taylor models
 *   in (u, v), and Newton-Kantorovich contraction.
 *
 * Arithmetic: binary64, MXCSR upward rounding for the whole run (zero libm, zero FMA, zero
 * hardware sqrt, zero x87), intervals stored as (-lo, hi).
 *
 * Usage: kds_spin2_scc_2d x0= h0= dx= dh= [gam=] [seed=wr,wi,lr,li] [nsub=] [msub=] [rf=] [bmax=] [m=] [s=] [-v]
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int bad = 0;                 /* sticky failure flag */
typedef struct { double n, h; } I;  /* [-n, h] */
typedef struct { I r, i; } C;       /* complex rectangle */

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

/* ---------- real intervals ---------- */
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
static double mag(I a) { return mx(ab(a.n), ab(a.h)); }
static double mid(I a) { return 0.5 * (a.h - a.n); }
static double nsqrt(double x) {
    double y; int k; if (!(x > 0)) return 0;
    y = x > 1 ? x : 1; for (k = 0; k < 200; k++) { double z = 0.5 * (y + x / y); if (ab(z - y) <= 1e-16 * z) break; y = z; }
    return y;
}
static double sqrtup(double x) {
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
static C cinv(C z) {
    double x = mid(z.r), y = mid(z.i), rx, ry, rho, m; C c = cc(pt(x), pt(y)); I d = cabs2(c), t; C o;
    if (!(lo(d) > 0)) { bad = 1; return z; }
    rx = mx(z.r.h - x, z.r.n + x); ry = mx(z.i.h - y, z.i.n + y); rho = sqrtup(rx * rx + ry * ry);
    m = lo(isqrt(d)); t = sub(pt(m), pt(rho));
    if (!(lo(t) > 0)) { bad = 1; return z; }
    o = cc(dv(c.r, d), dv(neg(c.i), d)); rho = dv(pt(rho), mul(pt(m), t)).h;
    o.r.n += rho; o.r.h += rho; o.i.n += rho; o.i.h += rho; return o;
}

#define NR 56
#define NA 64
#define NX 110
#define NC 24
#define DG2 8
#define TT 2.5
#define MS 200
#define PD 9
#define NE 32
#define LEB 3.1
#define NU 16

static double dmul(double a, double b) { return -((-a) * b); }
static double dsub(double a, double b) { return -(b - a); }
static double cmin(C a) { I s = cabs2(a); return lo(s) > 0 ? lo(isqrt(s)) : 0; }
static C cw(C a, double e) { I b = iv(-e, e); return cc(add(a.r, b), add(a.i, b)); }
static C cp(double x) { return cre(pt(x)); }
static C czero(void) { return cp(0); }
static C cneg(C a) { return cc(neg(a.r), neg(a.i)); }
static C csc(double s, C a) { return cs(pt(s), a); }
static C csq(C a) { return cc(sub(sq(a.r), sq(a.i)), mul(pt(2), mul(a.r, a.i))); }
static C cdv(C a, C b) { return cmul(a, cinv(b)); }
static C ctr(C a) { return cc(pt(mid(a.r)), pt(mid(a.i))); }
static C cmuli(C a) { return cc(neg(a.i), a.r); }
static int sub_i(I a, I b) { return lo(a) >= lo(b) && a.h <= b.h; }
static int sub_c(C a, C b) { return sub_i(a.r, b.r) && sub_i(a.i, b.i); }

static double ypow(double y, int j) { double v = 1; int k; for (k = 0; k < j; k++) v *= y; return v; }
static double tailfac(double y, int N) {
    double th = 1 / y, t = 1, e1; int k;
    if (!(y > 1)) { bad = 1; return 1e300; }
    for (k = 0; k <= N; k++) t *= th;
    e1 = dsub(1, th); if (!(e1 > 0)) { bad = 1; return 1e300; }
    return t / e1;
}

/* ---------- first-order Taylor models in (u, v) ---------- */
static double RW_ = 0, RL_ = 0;
typedef struct { C v, a, b; double r; } T;
static double mg(C z) { return mx(ab(z.r.n), ab(z.r.h)) + mx(ab(z.i.n), ab(z.i.h)); }
static double mgl(C z) {
    double x = lo(z.r) > 0 ? lo(z.r) : (z.r.h < 0 ? -z.r.h : 0), y = lo(z.i) > 0 ? lo(z.i) : (z.i.h < 0 ? -z.i.h : 0);
    return mx(mx(x, y), dmul(-((-x) - y), 0.7071067811865));
}
static double ex_t(T t) { return mg(t.a) * RW_ + mg(t.b) * RL_ + t.r; }
static C tbox(T t) { return cw(t.v, ex_t(t)); }
static double tmag(T t) { return mg(t.v) + ex_t(t); }
static T tc(C c) { T t; t.v = c; t.a = t.b = czero(); t.r = 0; return t; }
static T tadd(T x, T y) { T t; t.v = cadd(x.v, y.v); t.a = cadd(x.a, y.a); t.b = cadd(x.b, y.b); t.r = x.r + y.r; return t; }
static T tsub(T x, T y) { T t; t.v = csub(x.v, y.v); t.a = csub(x.a, y.a); t.b = csub(x.b, y.b); t.r = x.r + y.r; return t; }
static T tsm(C c, T x) { T t; t.v = cmul(c, x.v); t.a = cmul(c, x.a); t.b = cmul(c, x.b); t.r = mg(c) * x.r; return t; }
static T tmul(T x, T y) {
    T t; t.v = cmul(x.v, y.v); t.a = cadd(cmul(x.v, y.a), cmul(x.a, y.v)); t.b = cadd(cmul(x.v, y.b), cmul(x.b, y.v));
    t.r = mg(x.v) * y.r + mg(y.v) * x.r + (mg(x.a) * RW_ + mg(x.b) * RL_ + x.r) * (mg(y.a) * RW_ + mg(y.b) * RL_ + y.r);
    return t;
}
static T tinv(T x) {
    T t; double m = mgl(x.v), e = ex_t(x), m2 = dmul(m, m), q = dsub(m, e); C iv_ = cinv(x.v), i2 = cneg(csq(iv_));
    if (!(q > 0) || !(m2 > 0)) { bad = 1; return x; }
    t.v = iv_; t.a = cmul(i2, x.a); t.b = cmul(i2, x.b); t.r = x.r / m2 + e * e / dmul(m2, q); return t;
}
static T ti(T x) { return tsm(cc(pt(0), pt(1)), x); }
static T tsc(double s, T x) { return tsm(cp(s), x); }
static T tctr(T x) { T t; t.v = ctr(x.v); t.a = ctr(x.a); t.b = ctr(x.b); t.r = 0; return t; }
typedef struct { T u, w; } ST;
typedef struct { C u, w; } S2;

static ST frob_t(const C *d, const C *e, int s, const T *g, T rho, T del, double yfac, int N) {
    static T U[NX + 1], W[NX + 1]; int n, j; ST o; C d0 = d[0], d02 = csq(d0);
    double dl = cmin(d0), du = cmag(d0), Sd = 0, Se = 0, Sg = 0, G0 = tmag(g[0]), aro = tmag(rho), ade = tmag(del), as = ab(s), nu, B, eta, c1, c2, Cc = 0, tf;
    if (N > NX) N = NX;
    if (!(dl > 0) || !(yfac > 1)) { bad = 1; dl = 1; yfac = 1.25; }
    U[0] = tc(cp(1)); W[0] = tsm(d0, rho);
    for (n = 1; n <= N; n++) {
        T X = tc(czero()), Y = tc(czero()), al, be, q;
        for (j = 1; j <= n && j <= 6; j++) {
            if (j <= 3) {
                T t = tsm(d[j], tadd(rho, tc(cp(n - j))));
                X = tsub(X, tmul(t, U[n - j]));
                Y = tsub(Y, tmul(tadd(t, tc(csc(s, e[j]))), W[n - j]));
            }
            Y = tsub(Y, tmul(g[j], U[n - j]));
        }
        al = tsm(d0, tadd(rho, tc(cp(n))));
        be = tsm(d0, tadd(rho, tc(cp(n + s))));
        q = tinv(tsm(csc(n, d02), tsub(tc(cp(n)), del)));
        U[n] = tmul(tadd(tmul(be, X), Y), q);
        W[n] = tmul(tsub(tmul(al, Y), tmul(g[0], X)), q);
    }
    for (j = 1; j <= 3; j++) { double yp = ypow(yfac, j); Sd += cmag(d[j]) * yp; Se += cmag(e[j]) * yp; }
    for (j = 1; j <= 6; j++) Sg += tmag(g[j]) * ypow(yfac, j);
    nu = (N + 1) + aro;
    { double q = dsub(N + 1, ade); if (!(q > 0) || N < 9) { bad = 1; q = 1; } B = dmul(dmul(dl, dl), dmul(N + 1, q)); }
    eta = sqrtup((G0 * nu * Sd + du * nu * Sg) / (nu * Sd + as * Se + 1e-300)) + 1e-300;
    c1 = du * (nu + as) * nu * Sd + eta * (nu * Sd + as * Se) + Sg;
    c2 = G0 * nu * Sd / eta + du * nu * (nu * Sd + as * Se) + du * nu * Sg / eta;
    if (!(c1 <= B) || !(c2 <= B)) bad = 1;
    for (n = N - 5; n <= N; n++) { double yp = ypow(yfac, n); Cc = mx(Cc, tmag(U[n]) * yp); Cc = mx(Cc, tmag(W[n]) * yp / eta); }
    tf = Cc * tailfac(yfac, N);
    if (!(tf < 1e200) || !(eta < 1e200)) bad = 1;
    o.u = o.w = tc(czero()); for (n = N; n >= 0; n--) { o.u = tadd(o.u, U[n]); o.w = tadd(o.w, W[n]); }
    o.u.r += tf; o.w.r += tf * eta; return o;
}

static ST taylor_t(const C *D, const C *E, const T *H, C h, ST in, double yfac, int N) {
    static T U[NX + 1], V[NX + 1]; int n, j; ST o; C iD = cinv(D[0]);
    double dl = cmin(D[0]), SD = 0, SE = 0, SH = 0, eta, Cc = 0, tf;
    if (N > NX) N = NX;
    if (!(dl > 0) || !(yfac > 1) || N < 9) { bad = 1; dl = 1; yfac = 1.25; }
    U[0] = in.u; V[0] = tsm(h, in.w);
    for (n = 0; n < N; n++) {
        T X = V[n], Y = tc(czero()); C q = cs(inv(pt(n + 1)), iD);
        for (j = 1; j <= 4 && j <= n + 1; j++) { C t = csc(n + 1 - j, D[j]); X = tsub(X, tsm(t, U[n + 1 - j])); Y = tsub(Y, tsm(t, V[n + 1 - j])); }
        for (j = 0; j <= 3 && j <= n; j++) Y = tsub(Y, tsm(E[j], V[n - j]));
        for (j = 0; j <= 6 && j <= n; j++) Y = tsub(Y, tmul(H[j], U[n - j]));
        U[n + 1] = tsm(q, X); V[n + 1] = tsm(q, Y);
    }
    for (j = 1; j <= 4; j++) SD += cmag(D[j]) * ypow(yfac, j);
    for (j = 0; j <= 3; j++) SE += cmag(E[j]) * ypow(yfac, j);
    for (j = 0; j <= 6; j++) SH += tmag(H[j]) * ypow(yfac, j);
    eta = SH > 0 ? sqrtup(SH) : 1;
    if (!(eta * yfac / dmul(dl, N + 1) + SD / dl <= 1)) bad = 1;
    if (!((SE + SH / eta) * yfac / dmul(dl, N + 1) + SD / dl <= 1)) bad = 1;
    for (n = N - 6; n <= N; n++) { double yp = ypow(yfac, n); Cc = mx(Cc, tmag(U[n]) * yp); Cc = mx(Cc, tmag(V[n]) * yp / eta); }
    tf = Cc * tailfac(yfac, N);
    if (!(tf < 1e200) || !(eta < 1e200)) bad = 1;
    o.u = o.w = tc(czero()); for (n = N; n >= 0; n--) { o.u = tadd(o.u, U[n]); o.w = tadd(o.w, V[n]); }
    o.u.r += tf; o.w.r += tf * eta; o.w = tsm(cinv(h), o.w); return o;
}

static void pshift(const C *p, int n, C x0, C h, C *q) {
    C b[PD]; C hk = cp(1); int i, k;
    for (i = 0; i <= n; i++) b[i] = p[i];
    for (k = 0; k < n; k++) for (i = n - 1; i >= k; i--) b[i] = cadd(b[i], cmul(x0, b[i + 1]));
    for (k = 0; k <= n; k++) { q[k] = cmul(b[k], hk); hk = cmul(hk, h); }
}

static S2 frob_c(const C *d, const C *e, int s, const C *g, C rho, C del, double yfac, int N) {
    static C U[NX + 1], W[NX + 1]; int n, j; S2 o; C d0 = d[0], d02 = csq(d0);
    double dl = cmin(d0), du = cmag(d0), Sd = 0, Se = 0, Sg = 0, G0 = cmag(g[0]), aro = cmag(rho), ade = cmag(del), as = ab(s), nu, B, eta, c1, c2, Cc = 0, tf;
    if (N > NX) N = NX;
    if (!(dl > 0) || !(yfac > 1)) { bad = 1; dl = 1; yfac = 1.25; }
    U[0] = cp(1); W[0] = cmul(d0, rho);
    for (n = 1; n <= N; n++) {
        C X = czero(), Y = czero(), al, be, q;
        for (j = 1; j <= n && j <= 6; j++) {
            if (j <= 3) {
                C t = cmul(d[j], cadd(rho, cp(n - j)));
                X = csub(X, cmul(t, U[n - j]));
                Y = csub(Y, cmul(cadd(t, csc(s, e[j])), W[n - j]));
            }
            Y = csub(Y, cmul(g[j], U[n - j]));
        }
        al = cmul(d0, cadd(rho, cp(n)));
        be = cmul(d0, cadd(rho, cp(n + s)));
        q = cinv(cmul(csc(n, d02), csub(cp(n), del)));
        U[n] = cmul(cadd(cmul(be, X), Y), q);
        W[n] = cmul(csub(cmul(al, Y), cmul(g[0], X)), q);
    }
    for (j = 1; j <= 3; j++) { double yp = ypow(yfac, j); Sd += cmag(d[j]) * yp; Se += cmag(e[j]) * yp; }
    for (j = 1; j <= 6; j++) Sg += cmag(g[j]) * ypow(yfac, j);
    nu = (N + 1) + aro;
    { double q = dsub(N + 1, ade); if (!(q > 0) || N < 9) { bad = 1; q = 1; } B = dmul(dmul(dl, dl), dmul(N + 1, q)); }
    eta = sqrtup((G0 * nu * Sd + du * nu * Sg) / (nu * Sd + as * Se + 1e-300)) + 1e-300;
    c1 = du * (nu + as) * nu * Sd + eta * (nu * Sd + as * Se) + Sg;
    c2 = G0 * nu * Sd / eta + du * nu * (nu * Sd + as * Se) + du * nu * Sg / eta;
    if (!(c1 <= B) || !(c2 <= B)) bad = 1;
    for (n = N - 5; n <= N; n++) { double yp = ypow(yfac, n); Cc = mx(Cc, cmag(U[n]) * yp); Cc = mx(Cc, cmag(W[n]) * yp / eta); }
    tf = Cc * tailfac(yfac, N);
    if (!(tf < 1e200) || !(eta < 1e200)) bad = 1;
    o.u = o.w = czero(); for (n = N; n >= 0; n--) { o.u = cadd(o.u, U[n]); o.w = cadd(o.w, W[n]); }
    o.u = cw(o.u, tf); o.w = cw(o.w, tf * eta); return o;
}

static S2 taylor_c(const C *D, const C *E, const C *H, C h, S2 in, double yfac, int N) {
    static C U[NX + 1], V[NX + 1]; int n, j; S2 o; C iD = cinv(D[0]);
    double dl = cmin(D[0]), SD = 0, SE = 0, SH = 0, eta, Cc = 0, tf;
    if (N > NX) N = NX;
    if (!(dl > 0) || !(yfac > 1) || N < 9) { bad = 1; dl = 1; yfac = 1.25; }
    U[0] = in.u; V[0] = cmul(h, in.w);
    for (n = 0; n < N; n++) {
        C X = V[n], Y = czero(), q = cs(inv(pt(n + 1)), iD);
        for (j = 1; j <= 4 && j <= n + 1; j++) { C t = csc(n + 1 - j, D[j]); X = csub(X, cmul(t, U[n + 1 - j])); Y = csub(Y, cmul(t, V[n + 1 - j])); }
        for (j = 0; j <= 3 && j <= n; j++) Y = csub(Y, cmul(E[j], V[n - j]));
        for (j = 0; j <= 6 && j <= n; j++) Y = csub(Y, cmul(H[j], U[n - j]));
        U[n + 1] = cmul(q, X); V[n + 1] = cmul(q, Y);
    }
    for (j = 1; j <= 4; j++) SD += cmag(D[j]) * ypow(yfac, j);
    for (j = 0; j <= 3; j++) SE += cmag(E[j]) * ypow(yfac, j);
    for (j = 0; j <= 6; j++) SH += cmag(H[j]) * ypow(yfac, j);
    eta = SH > 0 ? sqrtup(SH) : 1;
    if (!(eta * yfac / dmul(dl, N + 1) + SD / dl <= 1)) bad = 1;
    if (!((SE + SH / eta) * yfac / dmul(dl, N + 1) + SD / dl <= 1)) bad = 1;
    for (n = N - 6; n <= N; n++) { double yp = ypow(yfac, n); Cc = mx(Cc, cmag(U[n]) * yp); Cc = mx(Cc, cmag(V[n]) * yp / eta); }
    tf = Cc * tailfac(yfac, N);
    if (!(tf < 1e200) || !(eta < 1e200)) bad = 1;
    o.u = o.w = czero(); for (n = N; n >= 0; n--) { o.u = cadd(o.u, U[n]); o.w = cadd(o.w, V[n]); }
    o.u = cw(o.u, tf); o.w = cdv(cw(o.w, tf * eta), h); return o;
}

static double hrho(const C *D, int j, double s0) {
    double a = 0, b = 64, A[5]; int it, k;
    for (k = 0; k <= 4; k++) A[k] = cmag(D[k]);
    A[j] = cmin(D[j]);
    for (it = 0; it < 40; it++) { double x = 0.5 * (a + b), s = 0, rp = 1;
        for (k = j + 1; k <= 4; k++) { rp *= x; s += A[k] * rp; } if (s > s0 * A[j]) b = x; else a = x; }
    return a;
}

typedef struct { C c[2], Q[2][2]; double r[2]; } Fr;
static void reframe(Fr *f, C z[2], C B[2][2], const double *r) {
    C Q[2][2], V[2][2], id, dz[2]; double n0, n1, q[2]; int i, j, k, b;
    for (j = 0; j < 2; j++) q[j] = (cmag(B[0][j]) + cmag(B[1][j])) * r[j];
    b = q[1] > q[0]; n0 = cmag(ctr(B[0][b])); n1 = cmag(ctr(B[1][b]));
    if (!(n0 + n1 > 0)) { Q[0][0] = cp(1); Q[1][0] = czero(); }
    else { I t = inv(pt(sqrtup(n0 * n0 + n1 * n1))); Q[0][0] = ctr(cs(t, ctr(B[0][b]))); Q[1][0] = ctr(cs(t, ctr(B[1][b]))); }
    Q[0][1] = cc(neg(Q[1][0].r), Q[1][0].i); Q[1][1] = cc(Q[0][0].r, neg(Q[0][0].i));
    id = cinv(csub(cmul(Q[0][0], Q[1][1]), cmul(Q[0][1], Q[1][0])));
    V[0][0] = cmul(Q[1][1], id); V[1][1] = cmul(Q[0][0], id);
    V[0][1] = cneg(cmul(Q[0][1], id)); V[1][0] = cneg(cmul(Q[1][0], id));
    for (i = 0; i < 2; i++) { f->c[i] = ctr(z[i]); dz[i] = csub(z[i], f->c[i]); }
    for (i = 0; i < 2; i++) { double t = cmag(cadd(cmul(V[i][0], dz[0]), cmul(V[i][1], dz[1])));
        for (j = 0; j < 2; j++) t += cmag(cadd(cmul(V[i][0], B[0][j]), cmul(V[i][1], B[1][j]))) * r[j];
        f->r[i] = t; for (k = 0; k < 2; k++) f->Q[i][k] = Q[i][k]; }
}

typedef struct { T c[2]; C Q[2][2]; double r[2]; } FrT;
static void reframe_t(FrT *f, T z[2], C B[2][2], const double *r) {
    C Q[2][2], V[2][2], id, dz[2]; double n0, n1, q[2]; int i, j, k, b;
    for (j = 0; j < 2; j++) q[j] = (cmag(B[0][j]) + cmag(B[1][j])) * r[j];
    b = q[1] > q[0]; n0 = cmag(ctr(B[0][b])); n1 = cmag(ctr(B[1][b]));
    if (!(n0 + n1 > 0)) { Q[0][0] = cp(1); Q[1][0] = czero(); }
    else { I t = inv(pt(sqrtup(n0 * n0 + n1 * n1))); Q[0][0] = ctr(cs(t, ctr(B[0][b]))); Q[1][0] = ctr(cs(t, ctr(B[1][b]))); }
    Q[0][1] = cc(neg(Q[1][0].r), Q[1][0].i); Q[1][1] = cc(Q[0][0].r, neg(Q[0][0].i));
    id = cinv(csub(cmul(Q[0][0], Q[1][1]), cmul(Q[0][1], Q[1][0])));
    V[0][0] = cmul(Q[1][1], id); V[1][1] = cmul(Q[0][0], id);
    V[0][1] = cneg(cmul(Q[0][1], id)); V[1][0] = cneg(cmul(Q[1][0], id));
    for (i = 0; i < 2; i++) { f->c[i] = tctr(z[i]); dz[i] = tbox(tsub(z[i], f->c[i])); }
    for (i = 0; i < 2; i++) {
        double t = cmag(cadd(cmul(V[i][0], dz[0]), cmul(V[i][1], dz[1])));
        for (j = 0; j < 2; j++) t += cmag(cadd(cmul(V[i][0], B[0][j]), cmul(V[i][1], B[1][j]))) * r[j];
        f->r[i] = t; for (k = 0; k < 2; k++) f->Q[i][k] = Q[i][k];
    }
}

/* ---------- 2D geometry as a holomorphic function of (x = r_+, h = Lambda/3) ---------- */
typedef struct { C x, h, a, a2, al, Xi, r[4], q[4], e[4][5]; int m, s; } Geo;
static int M_ = 2, S_ = -2;
static double BMAX = 0.5;
static int WANTW = 1;

static C cub(const C *e, C s) { return cadd(e[1], cmul(s, cadd(e[2], cmul(s, cadd(e[3], cmul(s, e[4])))))); }
static C dcub(const C *e, C s) { return cadd(e[2], cmul(s, cadd(csc(2, e[3]), csc(3, cmul(s, e[4]))))); }
static C a2of(C x, C h) { C x2 = csq(x); return csub(cdv(csc(2, x), csub(cp(1), cmul(h, x2))), x2); }
static C da2dx(C x, C h) { C hx2 = cmul(h, csq(x)); return csub(cdv(csc(2, cadd(cp(1), hx2)), csq(csub(cp(1), hx2))), csc(2, x)); }
static C da2dh(C x, C h) { C x2 = csq(x), hx2 = cmul(h, x2); return cdv(csc(2, cmul(x2, x)), csq(csub(cp(1), hx2))); }

static C root(const C *e, C g) {
    C c = ctr(g), v, B, N; double w; int k;
    for (k = 0; k < 40; k++) { C z = ctr(csub(c, cdv(ctr(cub(e, c)), ctr(dcub(e, c))))); double d = cmag(csub(z, c)); c = z; if (d <= 1e-16 * cmag(c)) break; }
    v = cub(e, c); w = 1.05 * cmag(cdv(v, dcub(e, c))) + 1e-300;
    for (k = 0; k < 14; k++) { B = cw(c, w); N = csub(c, cdv(v, dcub(e, B))); if (bad) return c; if (sub_c(N, B)) return N; w *= 1.5; }
    bad = 1; return c;
}

static void geo2d(Geo *g, C x, C h, int m, int s_spin) {
    C xc = ctr(x), hc = ctr(h), dx = csub(x, xc), dh = csub(h, hc), one = cp(1), dfx, dfh, sr;
    int j, k; double y;
    g->x = x; g->h = h; g->m = m; g->s = s_spin;
    dfx = da2dx(x, h); dfh = da2dh(x, h);
    g->a2 = cadd(a2of(xc, hc), cadd(cmul(dfx, dx), cmul(dfh, dh)));
    y = nsqrt(mid(g->a2.r)); if (!(y > 0 && lo(g->a2.r) > 0)) { bad = 1; return; }
    sr = csub(g->a2, cre(sq(pt(y)))); g->a = cadd(cp(y), cdv(sr, cw(cp(2 * y), cmag(sr) / y)));
    g->al = cmul(h, g->a2);
    g->Xi = cadd(one, g->al);
    /* e[2][1] = Delta'(x; h) = 2 (1 - h a^2) x - 4 h x^3 - 2, mean-value enclosed in (x, h) */
    { C a2c = a2of(xc, hc);
      C c0 = csub(csub(csc(2, cmul(csub(one, cmul(hc, a2c)), xc)), csc(4, cmul(hc, cmul(xc, csq(xc))))), cp(2));
      C dDx = csub(csub(csc(2, csub(one, g->al)), csc(12, cmul(h, csq(x)))), csc(2, cmul(h, cmul(x, dfx))));
      C dDh = csub(csc(-2, cmul(x, cadd(g->a2, cmul(h, dfh)))), csc(4, cmul(x, csq(x))));
      g->e[2][1] = cadd(c0, cadd(cmul(dDx, dx), cmul(dDh, dh))); }
    g->e[2][2] = csub(csub(one, g->al), csc(6, cmul(h, csq(x))));
    g->e[2][3] = csc(-4, cmul(h, x));
    g->e[2][4] = cneg(h);
    g->e[2][0] = czero();
    g->q[2] = czero(); if (bad) return;
    { double f = nsqrt(1 / mid(h.r));
      g->q[3] = root(g->e[2], cp(f)); if (bad) return;
      g->q[1] = root(g->e[2], cneg(cdv(ctr(g->e[2][1]), ctr(g->e[2][2])))); if (bad) return; }
    for (j = 1; j < 4; j++) g->r[j] = cadd(x, g->q[j]);
    g->r[0] = cneg(cadd(cadd(g->r[1], g->r[2]), g->r[3])); g->q[0] = csub(g->r[0], x);
    for (j = 1; j < 4; j += 2) { C *e = g->e[j], *b = g->e[2], t = g->q[j]; e[0] = czero();
        e[1] = cmul(t, dcub(b, t));
        e[2] = cadd(b[2], cadd(csc(3, cmul(b[3], t)), csc(6, cmul(b[4], csq(t)))));
        e[3] = cadd(b[3], csc(4, cmul(b[4], t))); e[4] = b[4]; }
    for (k = 1; k < 4; k++) if (!(cmin(g->e[k][1]) > 0)) bad = 1;
}

typedef struct { int n; double s[MS]; } Leg;
static const int LH[4] = {2, 3, 2, 1};
static Leg lg[4]; static double ex[2]; static double FRAC = 0.50;

static void shiftD(const C *e, double s, C *D) {
    C S = cp(s), S2_ = cre(sq(pt(s)));
    D[0] = cmul(S, cub(e, S));
    D[1] = cadd(e[1], cadd(csc(2, cmul(e[2], S)), cadd(csc(3, cmul(e[3], S2_)), csc(4, cmul(e[4], cmul(S2_, S))))));
    D[2] = cadd(e[2], cadd(csc(3, cmul(e[3], S)), csc(6, cmul(e[4], S2_))));
    D[3] = cadd(e[3], csc(4, cmul(e[4], S)));
    D[4] = e[4];
}

static void mklegs(const Geo *g) {
    int l, k; ex[0] = 0.5 * mid(g->q[3].r); ex[1] = 0.5 * mid(g->q[1].r);
    { float f = (float)ex[0]; ex[0] = f; f = (float)ex[1]; ex[1] = f; }
    for (l = 0; l < 4; l++) {
        const C *e = g->e[LH[l]];
        double end = ex[l / 2] - mid(g->q[LH[l]].r), dir = end > 0 ? 1 : -1, L = ab(end), s;
        C D[5];
        s = FRAC * hrho(e, 1, 0.55); k = 0; if (s > 0.55 * L) s = 0.55 * L;
        { float f = (float)(dir * s); s = ab(f); }
        lg[l].s[k++] = dir * s;
        for (;;) {
            double st; shiftD(e, dir * s, D); st = FRAC * hrho(D, 0, 0.55);
            if (st >= L - s) break;
            s += st; { float f = (float)s; s = f; }
            if (k >= MS || !(st > 0)) { bad = 1; break; }
            lg[l].s[k++] = dir * s;
        }
        lg[l].n = k;
    }
}

static void build_G_at(const Geo *g, int hz, double s_off, C w, C lam, const C *D_loc, C *G) {
    C K[3], V[3], Dp[4], Dpp[3], rloc = cadd(g->r[hz], cp(s_off)), Xi2 = csq(g->Xi);
    int i, j; double sd = g->s;
    K[0] = cmul(g->Xi, csub(cmul(cadd(csq(rloc), g->a2), w), csc(g->m, g->a)));
    K[2] = cmul(g->Xi, w);
    K[1] = csc(2, cmul(K[2], rloc));
    Dp[0] = D_loc[1]; Dp[1] = csc(2, D_loc[2]); Dp[2] = csc(3, D_loc[3]); Dp[3] = csc(4, D_loc[4]);
    Dpp[0] = csc(2, D_loc[2]); Dpp[1] = csc(6, D_loc[3]); Dpp[2] = csc(12, D_loc[4]);
    { C v2 = csc(-2 * (1 + 3 * sd + 2 * sd * sd), g->h);
      C v1 = cmuli(cmul(csc(4 * sd, g->Xi), w));
      C v0 = cadd(csub(csc(sd, csub(cp(1), g->al)), lam),
                  csub(cmul(csc(2 * g->m, Xi2), cmul(g->a, w)),
                       cmul(cmul(g->a2, Xi2), csq(w))));
      V[2] = v2;
      V[1] = cadd(v1, csc(2, cmul(v2, rloc)));
      V[0] = cadd(v0, cmul(rloc, cadd(v1, cmul(v2, rloc)))); }
    for (i = 0; i <= 6; i++) G[i] = czero();
    for (i = 0; i <= 2; i++) for (j = 0; j <= 2; j++) G[i + j] = cadd(G[i + j], cmul(K[i], K[j]));
    for (i = 0; i <= 2; i++) for (j = 0; j <= 3; j++) G[i + j] = csub(G[i + j], cmuli(csc(sd, cmul(Dp[j], K[i]))));
    for (i = 0; i <= 2; i++) for (j = 0; j <= 4; j++) G[i + j] = cadd(G[i + j], cmul(D_loc[j], V[i]));
    if (g->s == -2) {
        for (i = 0; i <= 4; i++) for (j = 0; j <= 2; j++) G[i + j] = cadd(G[i + j], cmul(D_loc[i], Dpp[j]));
        for (i = 0; i <= 3; i++) for (j = 0; j <= 3; j++) G[i + j] = csub(G[i + j], cmul(Dp[i], Dp[j]));
    }
}

static void build_G_at_t(const Geo *g, int hz, double s_off, T w, T lam, const C *D_loc, T *G) {
    T K[3], V[3]; C Dp[4], Dpp[3], rloc = cadd(g->r[hz], cp(s_off)), Xi2 = csq(g->Xi);
    int i, j; double sd = g->s;
    K[0] = tsm(g->Xi, tsub(tsm(cadd(csq(rloc), g->a2), w), tc(csc(g->m, g->a))));
    K[2] = tsm(g->Xi, w);
    K[1] = tsm(csc(2, rloc), K[2]);
    Dp[0] = D_loc[1]; Dp[1] = csc(2, D_loc[2]); Dp[2] = csc(3, D_loc[3]); Dp[3] = csc(4, D_loc[4]);
    Dpp[0] = csc(2, D_loc[2]); Dpp[1] = csc(6, D_loc[3]); Dpp[2] = csc(12, D_loc[4]);
    { C v2 = csc(-2 * (1 + 3 * sd + 2 * sd * sd), g->h);
      T v1 = ti(tsm(csc(4 * sd, g->Xi), w));
      T v0 = tadd(tsub(tc(csc(sd, csub(cp(1), g->al))), lam),
                  tsub(tsm(cmul(csc(2 * g->m, Xi2), g->a), w),
                       tsm(cmul(g->a2, Xi2), tmul(w, w))));
      V[2] = tc(v2);
      V[1] = tadd(v1, tc(csc(2, cmul(v2, rloc))));
      V[0] = tadd(v0, tsm(rloc, tadd(v1, tc(cmul(v2, rloc))))); }
    for (i = 0; i <= 6; i++) G[i] = tc(czero());
    for (i = 0; i <= 2; i++) for (j = 0; j <= 2; j++) G[i + j] = tadd(G[i + j], tmul(K[i], K[j]));
    for (i = 0; i <= 2; i++) for (j = 0; j <= 3; j++) G[i + j] = tsub(G[i + j], ti(tsc(sd, tsm(Dp[j], K[i]))));
    for (i = 0; i <= 2; i++) for (j = 0; j <= 4; j++) G[i + j] = tadd(G[i + j], tsm(D_loc[j], V[i]));
    if (g->s == -2) {
        for (i = 0; i <= 4; i++) for (j = 0; j <= 2; j++) G[i + j] = tadd(G[i + j], tc(cmul(D_loc[i], Dpp[j])));
        for (i = 0; i <= 3; i++) for (j = 0; j <= 3; j++) G[i + j] = tsub(G[i + j], tc(cmul(Dp[i], Dp[j])));
    }
}

static Fr shoot_fr(const Geo *g, C w, C lam, int l) {
    int hz = LH[l], i, j, n, sym = (g->s == -2); const C *e = g->e[hz];
    int seff = sym ? 0 : g->s;
    C D_loc[5], G_loc[7], D[5], d[4], ef[4], gf[7], E[4], H[7];
    C K0, rho, del, Tstep, z[2], B[2][2]; S2 y; Fr f; double r0[2] = {0, 0};
    const S2 e0 = {cp(1), czero()}, e1 = {czero(), cp(1)};
    memset(&f, 0, sizeof(f));
    K0 = cmul(g->Xi, csub(cmul(cadd(csq(g->r[hz]), g->a2), w), csc(g->m, g->a)));
    if (hz == 2) rho = csub(cp(sym ? 1 : -g->s), cmuli(cdv(K0, e[1])));
    else rho = cadd(cp(sym ? -1 : 0), cmuli(cdv(K0, e[1])));
    del = csub(cp(-seff), csc(2, rho));
    for (n = 0; n <= lg[l].n; n++) {
        C end = n < lg[l].n ? cp(lg[l].s[n]) : csub(cp(ex[l / 2]), g->q[hz]);
        double s = n ? lg[l].s[n - 1] : 0, rh;
        Tstep = csub(end, cp(s));
        if (!n) {
            C Tk = cp(1);
            build_G_at(g, hz, 0.0, w, lam, e, G_loc);
            rh = hrho(e, 1, 0.55) / cmag(Tstep);
            for (i = 0; i <= 3; i++) { d[i] = cmul(e[i + 1], Tk); ef[i] = sym ? czero() : cmul(csc(i + 1, e[i + 1]), Tk); Tk = cmul(Tk, Tstep); }
            Tk = cp(1); for (i = 0; i <= 6; i++) { gf[i] = cmul(G_loc[i], Tk); Tk = cmul(Tk, Tstep); }
            y = frob_c(d, ef, seff, gf, rho, del, rh, NR);
            z[0] = y.u; z[1] = y.w;
            B[0][0] = B[1][1] = cp(1); B[0][1] = B[1][0] = czero(); reframe(&f, z, B, r0);
        } else {
            C T2 = csq(Tstep), Tk = cp(1); S2 a, b; C M[2][2];
            shiftD(e, s, D_loc);
            build_G_at(g, hz, s, w, lam, D_loc, G_loc);
            rh = hrho(D_loc, 0, 0.55) / cmag(Tstep);
            for (i = 0; i <= 4; i++) { D[i] = cmul(D_loc[i], Tk); Tk = cmul(Tk, Tstep); }
            Tk = csc(seff, Tstep); for (i = 0; i <= 3; i++) { E[i] = sym ? czero() : cmul(csc(i + 1, D_loc[i + 1]), Tk); Tk = cmul(Tk, Tstep); }
            Tk = T2; for (i = 0; i <= 6; i++) { H[i] = cmul(G_loc[i], Tk); Tk = cmul(Tk, Tstep); }
            a = taylor_c(D, E, H, Tstep, e0, rh, NR);
            b = taylor_c(D, E, H, Tstep, e1, rh, NR);
            M[0][0] = a.u; M[1][0] = a.w; M[0][1] = b.u; M[1][1] = b.w;
            for (i = 0; i < 2; i++) {
                z[i] = cadd(cmul(M[i][0], f.c[0]), cmul(M[i][1], f.c[1]));
                for (j = 0; j < 2; j++) B[i][j] = cadd(cmul(M[i][0], f.Q[0][j]), cmul(M[i][1], f.Q[1][j]));
            }
            r0[0] = f.r[0]; r0[1] = f.r[1]; reframe(&f, z, B, r0);
        }
        if (bad) break;
    }
    if (!(cmag(f.c[0]) + f.r[0] + f.r[1] < 1e100 && cmag(f.c[1]) + f.r[0] + f.r[1] < 1e100)) bad = 1;
    return f;
}

static FrT shoot_frt(const Geo *g, T w, T lam, int l) {
    int hz = LH[l], i, j, n, sym = (g->s == -2); const C *e = g->e[hz];
    int seff = sym ? 0 : g->s;
    C D_loc[5], D[5], d[4], ef[4], E[4], Gc[7], Hc[7], wb = tbox(w), lb = tbox(lam);
    T G_loc[7], gf[7], H[7], K0, rho, del, z[2]; C Tstep, B[2][2]; ST y; FrT f; double r0[2] = {0, 0};
    const S2 e0 = {cp(1), czero()}, e1 = {czero(), cp(1)};
    memset(&f, 0, sizeof(f));
    K0 = tsm(g->Xi, tsub(tsm(cadd(csq(g->r[hz]), g->a2), w), tc(csc(g->m, g->a))));
    if (hz == 2) rho = tsub(tc(cp(sym ? 1 : -g->s)), ti(tsm(cinv(e[1]), K0)));
    else rho = tadd(tc(cp(sym ? -1 : 0)), ti(tsm(cinv(e[1]), K0)));
    del = tsub(tc(cp(-seff)), tsc(2, rho));
    for (n = 0; n <= lg[l].n; n++) {
        C end = n < lg[l].n ? cp(lg[l].s[n]) : csub(cp(ex[l / 2]), g->q[hz]);
        double s = n ? lg[l].s[n - 1] : 0, rh;
        Tstep = csub(end, cp(s));
        if (!n) {
            C Tk = cp(1);
            build_G_at_t(g, hz, 0.0, w, lam, e, G_loc);
            rh = hrho(e, 1, 0.55) / cmag(Tstep);
            for (i = 0; i <= 3; i++) { d[i] = cmul(e[i + 1], Tk); ef[i] = sym ? czero() : cmul(csc(i + 1, e[i + 1]), Tk); Tk = cmul(Tk, Tstep); }
            Tk = cp(1); for (i = 0; i <= 6; i++) { gf[i] = tsm(Tk, G_loc[i]); Tk = cmul(Tk, Tstep); }
            y = frob_t(d, ef, seff, gf, rho, del, rh, NR);
            z[0] = y.u; z[1] = y.w;
            B[0][0] = B[1][1] = cp(1); B[0][1] = B[1][0] = czero(); reframe_t(&f, z, B, r0);
        } else {
            C T2 = csq(Tstep), Tk = cp(1); S2 a, b; C M[2][2]; ST in, out;
            shiftD(e, s, D_loc);
            build_G_at_t(g, hz, s, w, lam, D_loc, G_loc);
            build_G_at(g, hz, s, wb, lb, D_loc, Gc);
            rh = hrho(D_loc, 0, 0.55) / cmag(Tstep);
            for (i = 0; i <= 4; i++) { D[i] = cmul(D_loc[i], Tk); Tk = cmul(Tk, Tstep); }
            Tk = csc(seff, Tstep); for (i = 0; i <= 3; i++) { E[i] = sym ? czero() : cmul(csc(i + 1, D_loc[i + 1]), Tk); Tk = cmul(Tk, Tstep); }
            Tk = T2; for (i = 0; i <= 6; i++) { H[i] = tsm(Tk, G_loc[i]); Hc[i] = cmul(Tk, Gc[i]); Tk = cmul(Tk, Tstep); }
            in.u = f.c[0]; in.w = f.c[1];
            out = taylor_t(D, E, H, Tstep, in, rh, NR);
            z[0] = out.u; z[1] = out.w;
            a = taylor_c(D, E, Hc, Tstep, e0, rh, NR);
            b = taylor_c(D, E, Hc, Tstep, e1, rh, NR);
            M[0][0] = a.u; M[1][0] = a.w; M[0][1] = b.u; M[1][1] = b.w;
            for (i = 0; i < 2; i++) for (j = 0; j < 2; j++) B[i][j] = cadd(cmul(M[i][0], f.Q[0][j]), cmul(M[i][1], f.Q[1][j]));
            r0[0] = f.r[0]; r0[1] = f.r[1]; reframe_t(&f, z, B, r0);
        }
        if (bad) break;
    }
    return f;
}

static C det2(C u0, C u1, C v0, C v1) { return csub(cmul(u0, v1), cmul(u1, v0)); }
static C wron_fr(Fr a, Fr b) {
    C val = det2(a.c[0], a.c[1], b.c[0], b.c[1]);
    double err = 0; int j, k;
    for (j = 0; j < 2; j++) {
        err += cmag(det2(a.Q[0][j], a.Q[1][j], b.c[0], b.c[1])) * a.r[j];
        err += cmag(det2(a.c[0], a.c[1], b.Q[0][j], b.Q[1][j])) * b.r[j];
        for (k = 0; k < 2; k++)
            err += cmag(det2(a.Q[0][j], a.Q[1][j], b.Q[0][k], b.Q[1][k])) * (a.r[j] * b.r[k]);
    }
    return cw(val, err);
}
static C wron_frt(FrT a, FrT b) {
    C val = tbox(tsub(tmul(a.c[0], b.c[1]), tmul(a.c[1], b.c[0])));
    C a0 = tbox(a.c[0]), a1 = tbox(a.c[1]), b0 = tbox(b.c[0]), b1 = tbox(b.c[1]);
    double err = 0; int j, k;
    for (j = 0; j < 2; j++) {
        err += cmag(det2(a.Q[0][j], a.Q[1][j], b0, b1)) * a.r[j];
        err += cmag(det2(a0, a1, b.Q[0][j], b.Q[1][j])) * b.r[j];
        for (k = 0; k < 2; k++)
            err += cmag(det2(a.Q[0][j], a.Q[1][j], b.Q[0][k], b.Q[1][k])) * (a.r[j] * b.r[k]);
    }
    return cw(val, err);
}
static C wron(S2 a, S2 b) { return csub(cmul(a.u, b.w), cmul(b.u, a.w)); }
static C F1(const Geo *g, C w, C lam) { return wron_fr(shoot_fr(g, w, lam, 0), shoot_fr(g, w, lam, 1)); }
static C FW(const Geo *g, C w, C lam) { return wron_fr(shoot_fr(g, w, lam, 2), shoot_fr(g, w, lam, 3)); }
static C F1_frt(const Geo *g, C wc, double rw, C lc, double rl) {
    T wt = tc(wc), lt = tc(lc); RW_ = rw; RL_ = rl; wt.a = cp(1); lt.b = cp(1);
    return wron_frt(shoot_frt(g, wt, lt, 0), shoot_frt(g, wt, lt, 1));
}
static C FW_frt(const Geo *g, C wc, double rw, C lc, double rl) {
    T wt = tc(wc), lt = tc(lc); RW_ = rw; RL_ = rl; wt.a = cp(1); lt.b = cp(1);
    return wron_frt(shoot_frt(g, wt, lt, 2), shoot_frt(g, wt, lt, 3));
}

static C F2(const Geo *g, C w, C lam) {
    C PG[5], Q[7], L[3], J[4], om2[3], e0[4], tmp[5], d1[4], d2[4], g1[7], g2[7];
    C nu = cmul(g->a, w), Xi2 = csq(g->Xi), Xi3 = cmul(Xi2, g->Xi);
    S2 a, b; int i, j; double sd = g->s, md = g->m, r1 = 0.5 * ab(md + sd), r2 = 0.5 * ab(md - sd);
    PG[0] = cp(1); PG[1] = czero(); PG[2] = csub(g->al, cp(1)); PG[3] = czero(); PG[4] = cneg(g->al);
    J[0] = csc(md, g->Xi); J[1] = csc(sd, csub(cp(1), g->al)); J[2] = czero(); J[3] = csc(2 * sd, g->al);
    om2[0] = cp(1); om2[1] = czero(); om2[2] = cp(-1);
    for (i = 0; i <= 6; i++) Q[i] = czero();
    L[0] = lam; L[1] = czero(); L[2] = csc(-2 * (1 + 2 * sd * sd), g->al);
    for (i = 0; i <= 2; i++) for (j = 0; j <= 4; j++) Q[i + j] = cadd(Q[i + j], cmul(PG[j], L[i]));
    { C c = cadd(cmul(csc(-2 * md, cmul(g->al, Xi2)), nu), cmul(Xi3, csq(nu)));
      for (j = 0; j <= 2; j++) Q[2 + j] = cadd(Q[2 + j], cmul(om2[j], c)); }
    { C c = cmul(csc(-2 * sd, Xi2), nu);
      for (j = 0; j <= 2; j++) Q[1 + j] = cadd(Q[1 + j], cmul(om2[j], c)); }
    for (i = 0; i <= 3; i++) for (j = 0; j <= 3; j++) Q[i + j] = csub(Q[i + j], cmul(J[i], J[j]));
    for (i = 0; i <= 3; i++) e0[i] = czero();
    { C Dp[5], Dm[5], Hp[7], Hm[7], hp = cp(-0.5), hm = cp(0.5), h2p = cp(-0.25), h2m = cp(0.25);
      pshift(PG, 4, cp(1), hp, tmp); for (i = 0; i <= 3; i++) d1[i] = cdv(tmp[i + 1], hp);
      pshift(PG, 4, cp(-1), hm, tmp); for (i = 0; i <= 3; i++) d2[i] = cdv(tmp[i + 1], hm);
      pshift(Q, 6, cp(1), hp, g1);
      pshift(Q, 6, cp(-1), hm, g2);
      a = frob_c(d1, e0, 0, g1, cp(r1), cp(-2 * r1), 1.75, NA);
      b = frob_c(d2, e0, 0, g2, cp(r2), cp(-2 * r2), 1.75, NA);
      pshift(PG, 4, cp(0.5), h2p, Dp); pshift(Q, 6, cp(0.5), h2p, g1);
      for (i = 0; i <= 6; i++) Hp[i] = csc(0.0625, g1[i]);
      a = taylor_c(Dp, e0, Hp, h2p, a, 1.55, NA);
      pshift(PG, 4, cp(-0.5), h2m, Dm); pshift(Q, 6, cp(-0.5), h2m, g2);
      for (i = 0; i <= 6; i++) Hm[i] = csc(0.0625, g2[i]);
      b = taylor_c(Dm, e0, Hm, h2m, b, 1.55, NA);
      pshift(PG, 4, cp(0.25), h2p, Dp); pshift(Q, 6, cp(0.25), h2p, g1);
      for (i = 0; i <= 6; i++) Hp[i] = csc(0.0625, g1[i]);
      a = taylor_c(Dp, e0, Hp, h2p, a, 1.75, NA);
      pshift(PG, 4, cp(-0.25), h2m, Dm); pshift(Q, 6, cp(-0.25), h2m, g2);
      for (i = 0; i <= 6; i++) Hm[i] = csc(0.0625, g2[i]);
      b = taylor_c(Dm, e0, Hm, h2m, b, 1.75, NA);
    }
    return wron(a, b);
}

/* ---------- Chebyshev tables, 32-gon for t/s, 16-gon for u ---------- */
static I tn[NC];
static double vx[NE], vy[NE], ux[NU], uy[NU];
static double E0;
static I cosq(int k);
static I sinq(int k) { return k == 8 ? pt(0.5) : k == 24 ? pt(1) : k > 12 ? cosq(24 - k) : dv(sinq(2 * k), mul(pt(2), cosq(k))); }
static I cosq(int k) { return k == 16 ? pt(0.5) : k == 24 ? pt(0) : k > 12 ? sinq(24 - k) : isqrt(dv(add(pt(1), cosq(2 * k)), pt(2))); }
static void tables(void) {
    I c, s, co, t; int j;
    for (j = 0; j < NC / 2; j++) tn[j] = cosq(2 * j + 1);
    for (j = 0; j < NC / 2; j++) tn[NC - 1 - j] = neg(tn[j]);
    c = isqrt(pt(0.5)); for (j = 0; j < 3; j++) c = isqrt(dv(add(pt(1), c), pt(2)));
    s = isqrt(sub(pt(1), sq(c)));
    { double C1 = mid(c), S1 = mid(s), C2 = C1 * C1 - S1 * S1, S2_ = 2 * C1 * S1, x = 2.52 * C1, y = 2.52 * S1, u;
      for (j = 0; j < NE; j++) { vx[j] = x; vy[j] = y; u = x * C2 - y * S2_; y = x * S2_ + y * C2; x = u; } }
    for (j = 0; j < NE; j++) { int k = (j + 1) % NE; I cr, dx = sub(pt(vx[k]), pt(vx[j])), dy = sub(pt(vy[k]), pt(vy[j]));
        cr = sub(mul(pt(vx[j]), pt(vy[k])), mul(pt(vy[j]), pt(vx[k])));
        if (!(lo(sub(cr, mul(pt(TT), isqrt(add(sq(dx), sq(dy)))))) > 0)) bad = 1; }
    t = add(pt(TT), isqrt(sub(sq(pt(TT)), pt(1)))); co = pt(1); for (j = 0; j < NC; j++) co = mul(co, t);
    co = dv(mul(pt(2), dv(pt(TT), sub(pt(TT), pt(1)))), sub(co, inv(co))); E0 = co.h;
    c = isqrt(pt(0.5)); for (j = 0; j < 2; j++) c = isqrt(dv(add(pt(1), c), pt(2)));
    s = isqrt(sub(pt(1), sq(c)));
    { double C1 = mid(c), S1 = mid(s), C2 = C1 * C1 - S1 * S1, S2_ = 2 * C1 * S1, rad = 1.025, x = rad * C1, y = rad * S1, u;
      for (j = 0; j < NU; j++) { ux[j] = x; uy[j] = y; u = x * C2 - y * S2_; y = x * S2_ + y * C2; x = u; } }
    for (j = 0; j < NU; j++) { int k = (j + 1) % NU; I cr, dx = sub(pt(ux[k]), pt(ux[j])), dy = sub(pt(uy[k]), pt(uy[j]));
        cr = sub(mul(pt(ux[j]), pt(uy[k])), mul(pt(uy[j]), pt(ux[k])));
        if (!(lo(sub(cr, isqrt(add(sq(dx), sq(dy))))) > 0)) bad = 1; }
}

/* ---------- bivariate Chebyshev polynomial of degree <= DG2 in (t, s) ---------- */
typedef struct { C c[DG2 + 1][DG2 + 1]; } Pol2;
static C cheb1_eval(const C *c, int n, C x) {
    C b1 = czero(), b2 = czero(), b, x2 = csc(2, x); int k;
    for (k = n; k >= 1; k--) { b = cadd(csub(cmul(x2, b1), b2), c[k]); b2 = b1; b1 = b; }
    return cadd(csub(cmul(x, b1), b2), c[0]);
}
static C pev2(const Pol2 *p, C t, C s) {
    C row[DG2 + 1]; int p_i;
    for (p_i = 0; p_i <= DG2; p_i++) row[p_i] = cheb1_eval(p->c[p_i], DG2, s);
    return cheb1_eval(row, DG2, t);
}
static void fit2(Pol2 *p, C f[NC][NC]) {
    double Tval[DG2 + 1][NC]; int j, k, a_i, b_i;
    for (j = 0; j < NC; j++) {
        double x = mid(tn[j]);
        Tval[0][j] = 1.0; Tval[1][j] = x;
        for (a_i = 2; a_i <= DG2; a_i++) Tval[a_i][j] = 2 * x * Tval[a_i - 1][j] - Tval[a_i - 2][j];
    }
    for (a_i = 0; a_i <= DG2; a_i++) {
        double fa = (a_i ? 2.0 : 1.0) / NC;
        for (b_i = 0; b_i <= DG2; b_i++) {
            double fb = (b_i ? 2.0 : 1.0) / NC;
            C sum = czero();
            for (j = 0; j < NC; j++) {
                C srow = czero();
                for (k = 0; k < NC; k++) srow = cadd(srow, csc(Tval[b_i][k], ctr(f[j][k])));
                sum = cadd(sum, csc(Tval[a_i][j], srow));
            }
            p->c[a_i][b_i] = ctr(csc(fa * fb, sum));
        }
    }
}

typedef struct {
    double x0, h0, dx, dh, gam;
    Pol2 w, l;
    double r, tau, c, R, blo, bhi, W, a_left, a_right, kap;
} Patch2D;

static C xof2(const Patch2D *P, C t, C s) { return cadd(cp(P->x0), cadd(csc(P->dx, t), csc(P->gam * P->dh, s))); }
static C hof2(const Patch2D *P, C s) { return cadd(cp(P->h0), csc(P->dh, s)); }
static void Fpt(const Geo *g, C w, C l, C *o) { o[0] = F1(g, w, l); o[1] = F2(g, w, l); }
static void jacp(const Geo *g, C w, C l, double d, C J[2][2]) {
    C p[2], q[2]; int i; I id = inv(pt(2 * d));
    Fpt(g, cadd(w, cp(d)), l, p); Fpt(g, csub(w, cp(d)), l, q); for (i = 0; i < 2; i++) J[i][0] = cs(id, csub(p[i], q[i]));
    Fpt(g, w, cadd(l, cp(d)), p); Fpt(g, w, csub(l, cp(d)), q); for (i = 0; i < 2; i++) J[i][1] = cs(id, csub(p[i], q[i]));
}
static void inv2(C J[2][2], C A[2][2]) {
    C e, K[2][2]; int i, j;
    for (i = 0; i < 2; i++) for (j = 0; j < 2; j++) K[i][j] = ctr(J[i][j]);
    e = cinv(ctr(csub(cmul(K[0][0], K[1][1]), cmul(K[0][1], K[1][0]))));
    A[0][0] = ctr(cmul(K[1][1], e)); A[1][1] = ctr(cmul(K[0][0], e));
    A[0][1] = ctr(cneg(cmul(K[0][1], e))); A[1][0] = ctr(cneg(cmul(K[1][0], e)));
}
static int newton(const Geo *g, C *w, C *l, double d) {
    int it, k; double last = 1e300; C J[2][2], A[2][2], F[2];
    *w = ctr(*w); *l = ctr(*l); jacp(g, *w, *l, d, J); inv2(J, A); if (bad) return 0;
    for (it = 0; it < 16; it++) {
        C dw, dl; double s; Fpt(g, *w, *l, F); for (k = 0; k < 2; k++) F[k] = ctr(F[k]);
        dw = cadd(cmul(A[0][0], F[0]), cmul(A[0][1], F[1])); dl = cadd(cmul(A[1][0], F[0]), cmul(A[1][1], F[1]));
        s = cmag(dw) + cmag(dl); if (bad || !(s < 1)) return 0;
        *w = ctr(csub(*w, dw)); *l = ctr(csub(*l, dl));
        if (s < 3e-15 || (s < 1e-9 && s > 0.3 * last)) return 1;
        last = s;
        if (s > 1e-9) { jacp(g, *w, *l, d, J); inv2(J, A); }
    }
    return 0;
}

static int check_analytic_box(const Patch2D *P, C tbox_in, C sbox_in) {
    Geo g; C w; int l, j; double e;
    geo2d(&g, xof2(P, tbox_in, sbox_in), hof2(P, sbox_in), M_, S_); if (bad) return 0;
    w = cw(pev2(&P->w, tbox_in, sbox_in), 1.05 * P->R);
    for (l = 0; l < 4; l++) {
        int hz = LH[l];
        C K0 = cmul(g.Xi, csub(cmul(cadd(csq(g.r[hz]), g.a2), w), csc(g.m, g.a)));
        C rho = hz == 2 ? csub(cp(-g.s), cmuli(cdv(K0, g.e[hz][1]))) : cmuli(cdv(K0, g.e[hz][1]));
        C del = csub(cp(-g.s), csc(2, rho));
        C end = csub(cp(ex[l / 2]), g.q[hz]);
        double ql, qh;
        int ok_del = (del.r.h < 1.0) || (lo(del.i) > 0.0) || (del.i.h < 0.0);
        if (!ok_del) { int k; for (k = 1; k <= 10; k++) if (lo(del.r) > k && del.r.h < k + 1) ok_del = 1; }
        if (!ok_del) return 0;
        ql = -mx(0, mx(-lg[l].s[lg[l].n - 1], -lo(end.r)));
        qh = mx(0, mx(lg[l].s[lg[l].n - 1], end.r.h));
        e = cmag(cc(pt(0), end.i));
        for (j = 0; j < 4; j++) if (j != hz) {
            C d = csub(j == 2 ? czero() : g.q[j], hz == 2 ? czero() : g.q[hz]);
            if (!(lo(d.r) > qh || d.r.h < ql || lo(d.i) > e || d.i.h < -e)) return 0;
        }
    }
    if (!(cmag(g.al) < 0.5) || !(cmin(g.Xi) > 0) || !(lo(g.h.r) > 0)) return 0;
    return !bad;
}

static C edge(int j, int n) {
    int k = j / n, i = j % n, q = (k + 1) % NE; I f = iv(i / (double)n, (i + 1) / (double)n);
    return cc(add(pt(vx[k]), mul(sub(pt(vx[q]), pt(vx[k])), f)), add(pt(vy[k]), mul(sub(pt(vy[q]), pt(vy[k])), f)));
}

static int NSUB_T = 2, NSUB_S = 2, MS_SUB = 4, MT_SUB = 4, MR_T = 8, MR_S = 16;
static double RF = 3.0;
static int VERB = 0;

static const char *dn(double v) { static char s[8][40]; static int i; double w = dsub(dsub(v, ab(v) * 3.7252902984619141e-09), 1e-300); i = (i + 1) & 7; snprintf(s[i], 40, "%.10g", w); return s[i]; }
static const char *up(double v) { static char s[8][40]; static int i; double w = v + ab(v) * 3.7252902984619141e-09 + 1e-300; i = (i + 1) & 7; snprintf(s[i], 40, "%.10g", w); return s[i]; }

#define FAIL(s) do { *why = s; return 0; } while (0)

/* Evaluate quadratic 2D preconditioner A(t, s) = sum_{p=0}^2 sum_{q=0}^2 A9[p][q] t^p s^q */
static void prec2d(C A9[3][3][2][2], C t, C s, C A[2][2]) {
    int i, b, p;
    for (i = 0; i < 2; i++) for (b = 0; b < 2; b++) {
        C r[3];
        for (p = 0; p < 3; p++) r[p] = cadd(A9[p][0][i][b], cmul(s, cadd(A9[p][1][i][b], cmul(s, A9[p][2][i][b]))));
        A[i][b] = cadd(r[0], cmul(t, cadd(r[1], cmul(t, r[2]))));
    }
}

static int cert_patch2d(Patch2D *P, C sw, C sl, const char **why) {
    static C fw[NC][NC], fl[NC][NC], Wj[NC][NC];
    Geo g; int j, k, i, b, p, q, ku;
    C J[2][2], A[2][2], Agrid[3][3][2][2], A9[3][3][2][2], F[2];
    double d, er, Rr, tau, SA_t[2] = {0, 0}, SA_s[2] = {0, 0}, SA_r[2] = {0, 0}, MW_t = 0, MW_s = 0, MW_r = 0;
    double y_nod[2] = {0, 0}, cm_nod[2] = {0, 0}, DW[2] = {0, 0}, y[2], cm[2], M_real;
    Pol2 Q;
    bad = 0;
    geo2d(&g, cp(P->x0), cp(P->h0), M_, S_); if (bad) FAIL("geo0");
    mklegs(&g); if (bad) FAIL("legs");
    P->kap = ab(mid(cdv(g.e[1][1], csc(2, cmul(g.Xi, cadd(csq(g.r[1]), g.a2)))).r));
    P->R = P->kap * 0.12; if (P->R > 1.5e-2) P->R = 1.5e-2;
    d = P->R / 8192;

    /* Heuristic center fit on NC x NC = 24 x 24 Chebyshev grid */
    { C w_mid = sw, l_mid = sl;
      if (!newton(&g, &w_mid, &l_mid, d)) FAIL("newton0");
      for (k = 0; k < NC; k++) {
          C sv = cre(tn[k]), hv = hof2(P, sv);
          C w_cur = k ? fw[NC / 2][k - 1] : w_mid, l_cur = k ? fl[NC / 2][k - 1] : l_mid;
          geo2d(&g, ctr(xof2(P, cp(0), sv)), ctr(hv), M_, S_);
          if (bad || !newton(&g, &w_cur, &l_cur, d)) FAIL("newton-s");
          for (j = NC / 2; j < NC; j++) {
              C tv = cre(tn[j]);
              if (j >= NC / 2 + 2) {
                  double dt1 = mid(tn[j]) - mid(tn[j - 1]), dt0 = mid(tn[j - 1]) - mid(tn[j - 2]);
                  w_cur = ctr(cadd(fw[j - 1][k], csc(dt1 / dt0, csub(fw[j - 1][k], fw[j - 2][k]))));
                  l_cur = ctr(cadd(fl[j - 1][k], csc(dt1 / dt0, csub(fl[j - 1][k], fl[j - 2][k]))));
              }
              geo2d(&g, ctr(xof2(P, tv, sv)), ctr(hv), M_, S_);
              if (bad || !newton(&g, &w_cur, &l_cur, d)) FAIL("newton-t+");
              fw[j][k] = w_cur; fl[j][k] = l_cur;
          }
          w_cur = fw[NC / 2][k]; l_cur = fl[NC / 2][k];
          for (j = NC / 2 - 1; j >= 0; j--) {
              C tv = cre(tn[j]);
              if (j <= NC / 2 - 2) {
                  double dt1 = mid(tn[j]) - mid(tn[j + 1]), dt0 = mid(tn[j + 1]) - mid(tn[j + 2]);
                  w_cur = ctr(cadd(fw[j + 1][k], csc(dt1 / dt0, csub(fw[j + 1][k], fw[j + 2][k]))));
                  l_cur = ctr(cadd(fl[j + 1][k], csc(dt1 / dt0, csub(fl[j + 1][k], fl[j + 2][k]))));
              }
              geo2d(&g, ctr(xof2(P, tv, sv)), ctr(hv), M_, S_);
              if (bad || !newton(&g, &w_cur, &l_cur, d)) FAIL("newton-t-");
              fw[j][k] = w_cur; fl[j][k] = l_cur;
          }
      }
    }
    fit2(&P->w, fw); fit2(&P->l, fl);

    /* Analyticity on BOTH E_t x [-1, 1] and [-1, 1] x E_s (subdivided into 4x4 sub-boxes to avoid box wrapping) */
    { int a_i, b_i; I breal = iv(-1.0, 1.0);
      for (a_i = -2; a_i < 2; a_i++) for (b_i = -2; b_i < 2; b_i++) {
          C subbox = cc(iv(a_i * 1.27, (a_i + 1) * 1.27), iv(b_i * 1.27, (b_i + 1) * 1.27));
          if (!check_analytic_box(P, subbox, cre(breal))) FAIL("analytic-t");
          if (!check_analytic_box(P, cre(breal), subbox)) FAIL("analytic-s");
      }
    }

    /* Fit quadratic 2D preconditioner A(t, s) on {-1, 0, 1}^2 */
    for (p = 0; p < 3; p++) for (q = 0; q < 3; q++) {
        C tv = cp(p - 1), sv = cp(q - 1);
        geo2d(&g, ctr(xof2(P, tv, sv)), ctr(hof2(P, sv)), M_, S_);
        jacp(&g, ctr(pev2(&P->w, tv, sv)), ctr(pev2(&P->l, tv, sv)), d, J);
        inv2(J, Agrid[p][q]); if (bad) FAIL("A");
    }
    /* Convert Lagrange values at {-1, 0, 1}^2 to monomial coefficients A9[p][q] */
    { C Atmp[3][3][2][2];
      for (p = 0; p < 3; p++) for (i = 0; i < 2; i++) for (b = 0; b < 2; b++) {
          C m = Agrid[p][0][i][b], z = Agrid[p][1][i][b], qp = Agrid[p][2][i][b];
          Atmp[p][0][i][b] = z;
          Atmp[p][1][i][b] = ctr(csc(0.5, csub(qp, m)));
          Atmp[p][2][i][b] = ctr(csub(csc(0.5, cadd(qp, m)), z));
      }
      for (q = 0; q < 3; q++) for (i = 0; i < 2; i++) for (b = 0; b < 2; b++) {
          C m = Atmp[0][q][i][b], z = Atmp[1][q][i][b], qp = Atmp[2][q][i][b];
          A9[0][q][i][b] = z;
          A9[1][q][i][b] = ctr(csc(0.5, csub(qp, m)));
          A9[2][q][i][b] = ctr(csub(csc(0.5, cadd(qp, m)), z));
      }
    }

    /* Boundary 1: t in dE_t, s in [-1, 1] (sliced into MS_SUB real intervals) */
    for (q = 0; q < MS_SUB; q++) {
        C sv = cre(iv(-1.0 + 2.0 * q / MS_SUB, -1.0 + 2.0 * (q + 1) / MS_SUB));
        C hv = hof2(P, sv);
        for (j = 0; j < NE * NSUB_T; j++) {
            C tv = edge(j, NSUB_T), w, l, F1v;
            geo2d(&g, xof2(P, tv, sv), hv, M_, S_); if (bad) FAIL("sup-t-geo");
            w = pev2(&P->w, tv, sv); l = pev2(&P->l, tv, sv);
            prec2d(A9, tv, sv, A);
            F1v = F2(&g, cw(w, 1.04 * P->R), cw(l, P->R)); if (bad) FAIL("sup-t-F2");
            if (WANTW) { MW_t = mx(MW_t, cmag(FW_frt(&g, w, P->R, l, P->R))); if (bad) FAIL("sup-t-W"); }
            for (ku = 0; ku < NU; ku++) {
                int kv = (ku + 1) % NU;
                double ax = ux[ku] * P->R, ay = uy[ku] * P->R, bx = ux[kv] * P->R, by = uy[kv] * P->R;
                double cx = 0.5 * (ax + bx), cy = 0.5 * (ay + by);
                double ru = mx(mx(ax - cx, cx - ax), mx(bx - cx, cx - bx)) + mx(mx(ay - cy, cy - ay), mx(by - cy, cy - by));
                F[0] = F1_frt(&g, cadd(w, cc(pt(cx), pt(cy))), ru, l, P->R);
                F[1] = F1v;
                if (bad) FAIL("sup-t-F1");
                for (i = 0; i < 2; i++) SA_t[i] = mx(SA_t[i], cmag(cadd(cmul(A[i][0], F[0]), cmul(A[i][1], F[1]))));
            }
        }
    }
    if (VERB) { printf("  Boundary 1 (E_t x [-1,1]): SA_t=%.3g %.3g MW_t=%.3g\n", SA_t[0], SA_t[1], MW_t); fflush(stdout); }

    /* Boundary 2: t in [-1, 1] (sliced into MT_SUB real intervals), s in dE_s */
    for (p = 0; p < MT_SUB; p++) {
        C tv = cre(iv(-1.0 + 2.0 * p / MT_SUB, -1.0 + 2.0 * (p + 1) / MT_SUB));
        for (k = 0; k < NE * NSUB_S; k++) {
            C sv = edge(k, NSUB_S), hv = hof2(P, sv), w, l, F1v;
            geo2d(&g, xof2(P, tv, sv), hv, M_, S_); if (bad) FAIL("sup-s-geo");
            w = pev2(&P->w, tv, sv); l = pev2(&P->l, tv, sv);
            prec2d(A9, tv, sv, A);
            F1v = F2(&g, cw(w, 1.04 * P->R), cw(l, P->R)); if (bad) FAIL("sup-s-F2");
            if (WANTW) { MW_s = mx(MW_s, cmag(FW_frt(&g, w, P->R, l, P->R))); if (bad) FAIL("sup-s-W"); }
            for (ku = 0; ku < NU; ku++) {
                int kv = (ku + 1) % NU;
                double ax = ux[ku] * P->R, ay = uy[ku] * P->R, bx = ux[kv] * P->R, by = uy[kv] * P->R;
                double cx = 0.5 * (ax + bx), cy = 0.5 * (ay + by);
                double ru = mx(mx(ax - cx, cx - ax), mx(bx - cx, cx - bx)) + mx(mx(ay - cy, cy - ay), mx(by - cy, cy - by));
                F[0] = F1_frt(&g, cadd(w, cc(pt(cx), pt(cy))), ru, l, P->R);
                F[1] = F1v;
                if (bad) FAIL("sup-s-F1");
                for (i = 0; i < 2; i++) SA_s[i] = mx(SA_s[i], cmag(cadd(cmul(A[i][0], F[0]), cmul(A[i][1], F[1]))));
            }
        }
    }
    if (VERB) { printf("  Boundary 2 ([-1,1] x E_s): SA_s=%.3g %.3g MW_s=%.3g\n", SA_s[0], SA_s[1], MW_s); fflush(stdout); }

    /* Direct sharp supremum M_real = sup_{[-1,1]^2 x {|u|,|v|<=R}} |A F| on the REAL square [-1,1]^2
     * (avoids complex-polygon inflation in the quadratic Cauchy remainder and finite-difference error). */
    for (p = 0; p < MR_T; p++) {
        C tv = cre(iv(-1.0 + 2.0 * p / MR_T, -1.0 + 2.0 * (p + 1) / MR_T));
        for (q = 0; q < MR_S; q++) {
            C sv = cre(iv(-1.0 + 2.0 * q / MR_S, -1.0 + 2.0 * (q + 1) / MR_S));
            C hv = hof2(P, sv), w, l, F1v;
            geo2d(&g, xof2(P, tv, sv), hv, M_, S_); if (bad) FAIL("real-sup-geo");
            w = pev2(&P->w, tv, sv); l = pev2(&P->l, tv, sv);
            prec2d(A9, tv, sv, A);
            F1v = F2(&g, cw(w, 1.04 * P->R), cw(l, P->R)); if (bad) FAIL("real-sup-F2");
            if (WANTW) { MW_r = mx(MW_r, cmag(FW_frt(&g, w, P->R, l, P->R))); if (bad) FAIL("real-sup-W"); }
            for (ku = 0; ku < NU; ku++) {
                int kv = (ku + 1) % NU;
                double ax = ux[ku] * P->R, ay = uy[ku] * P->R, bx = ux[kv] * P->R, by = uy[kv] * P->R;
                double cx = 0.5 * (ax + bx), cy = 0.5 * (ay + by);
                double ru = mx(mx(ax - cx, cx - ax), mx(bx - cx, cx - bx)) + mx(mx(ay - cy, cy - ay), mx(by - cy, cy - by));
                F[0] = F1_frt(&g, cadd(w, cc(pt(cx), pt(cy))), ru, l, P->R);
                F[1] = F1v;
                if (bad) FAIL("real-sup-F1");
                for (i = 0; i < 2; i++) SA_r[i] = mx(SA_r[i], cmag(cadd(cmul(A[i][0], F[0]), cmul(A[i][1], F[1]))));
            }
        }
    }
    if (VERB) { printf("  Real box [-1,1]^2: SA_r=%.3g %.3g MW_r=%.3g\n", SA_r[0], SA_r[1], MW_r); fflush(stdout); }

    /* Real 24 x 24 Chebyshev nodes */
    er = 1.01 * (d / P->R) * (d / P->R) / P->R;
    M_real = mx(SA_r[0], SA_r[1]);
    for (j = 0; j < NC; j++) {
        C tv = cre(tn[j]);
        for (k = 0; k < NC; k++) {
            C sv = cre(tn[k]), w, l; double sm;
            geo2d(&g, xof2(P, tv, sv), hof2(P, sv), M_, S_);
            w = pev2(&P->w, tv, sv); l = pev2(&P->l, tv, sv);
            Fpt(&g, w, l, F); jacp(&g, w, l, d, J); prec2d(A9, tv, sv, A); if (bad) FAIL("node");
            for (i = 0; i < 2; i++) {
                y_nod[i] = mx(y_nod[i], cmag(cadd(cmul(A[i][0], F[0]), cmul(A[i][1], F[1]))));
                sm = 0;
                for (b = 0; b < 2; b++) {
                    C e = cadd(cmul(A[i][0], J[0][b]), cmul(A[i][1], J[1][b]));
                    if (b == i) e = csub(e, cp(1));
                    sm += cmag(e) + SA_r[i] * er;
                }
                cm_nod[i] = mx(cm_nod[i], sm);
            }
            if (WANTW) {
                C pv, qv; I id = inv(pt(2 * d));
                Wj[j][k] = FW(&g, w, l);
                pv = FW(&g, cadd(w, cp(d)), l); qv = FW(&g, csub(w, cp(d)), l);
                DW[0] = mx(DW[0], cmag(cs(id, csub(pv, qv))) + MW_r * er);
                pv = FW(&g, w, cadd(l, cp(d))); qv = FW(&g, w, csub(l, cp(d)));
                DW[1] = mx(DW[1], cmag(cs(id, csub(pv, qv))) + MW_r * er);
                if (bad) FAIL("nodeW");
            }
        }
    }

    /* Iterated 2D Chebyshev-Hermite combination */
    { double L2 = LEB * LEB;
      for (i = 0; i < 2; i++) {
          y[i] = L2 * y_nod[i] + LEB * E0 * SA_t[i] + E0 * SA_s[i];
          cm[i] = L2 * cm_nod[i] + LEB * E0 * (2 * SA_t[i] / P->R + 1) + E0 * (2 * SA_s[i] / P->R + 1);
      }
    }
    y[0] = mx(y[0], y[1]); cm[0] = mx(cm[0], cm[1]);
    Rr = RF * y[0] + 1e-13; if (!(Rr < 0.1 * P->R)) FAIL("residual");
    { double qd = dsub(P->R, Rr), v = 8 * Rr / dmul(qd, qd); P->c = cm[0] + v * M_real; }
    if (VERB) { printf("  2D NK: y=%.3g cm=%.3g R=%.3g Rr=%.3g M_real=%.3g c=%.3g\n", y[0], cm[0], P->R, Rr, M_real, P->c); fflush(stdout); }
    if (!(P->c < 0.9)) FAIL("contraction");
    if (!(y[0] + P->c * Rr < Rr)) FAIL("ball");
    tau = y[0] / dsub(1, P->c); P->r = Rr; P->tau = tau;

    /* Certify |W_CH(t, s)| > 0 uniformly on [-1, 1]^2 */
    P->W = 0;
    if (WANTW) {
        double qres = 0, qsup_t = 0, qsup_s = 0, W0, m = 1e300, qd, Dlip, L2 = LEB * LEB;
        fit2(&Q, Wj);
        for (j = 0; j < NC; j++) for (k = 0; k < NC; k++)
            qres = mx(qres, cmag(csub(Wj[j][k], pev2(&Q, cre(tn[j]), cre(tn[k])))));
        for (q = 0; q < 8; q++) {
            C sv = cre(iv(-1.0 + 0.25 * q, -1.0 + 0.25 * (q + 1)));
            for (j = 0; j < NE; j++) {
                int jn = (j + 1) % NE;
                C tv = cc(iv(-mx(-vx[j], -vx[jn]), mx(vx[j], vx[jn])), iv(-mx(-vy[j], -vy[jn]), mx(vy[j], vy[jn])));
                qsup_t = mx(qsup_t, cmag(pev2(&Q, tv, sv)));
            }
        }
        for (p = 0; p < 8; p++) {
            C tv = cre(iv(-1.0 + 0.25 * p, -1.0 + 0.25 * (p + 1)));
            for (k = 0; k < NE; k++) {
                int kn = (k + 1) % NE;
                C sv = cc(iv(-mx(-vx[k], -vx[kn]), mx(vx[k], vx[kn])), iv(-mx(-vy[k], -vy[kn]), mx(vy[k], vy[kn])));
                qsup_s = mx(qsup_s, cmag(pev2(&Q, tv, sv)));
            }
        }
        W0 = L2 * qres + LEB * E0 * (MW_t + qsup_t) + E0 * (MW_s + qsup_s);
        qd = dsub(P->R, tau); Dlip = 8 * tau / dmul(qd, qd) * MW_r;
        W0 += tau * (L2 * (DW[0] + DW[1]) + LEB * E0 * (2 * MW_t / P->R) + E0 * (2 * MW_s / P->R) + Dlip);
        for (p = -16; p < 16; p++) for (q = -16; q < 16; q++) {
            C tv = cre(iv(p / 16.0, (p + 1) / 16.0)), sv = cre(iv(q / 16.0, (q + 1) / 16.0));
            m = -mx(-m, -cmin(pev2(&Q, tv, sv)));
        }
        P->W = dsub(m, W0); if (!(P->W > 0) || bad) FAIL("W");
    }

    /* Certify 0 < blo < beta_grav < bhi < BMAX and inscribed Cartesian rectangle [a_left, a_right] x [3 h_l, 3 h_r] */
    P->blo = 1e300; P->bhi = -1e300;
    for (p = -16; p < 16; p++) for (q = -16; q < 16; q++) {
        C tv = cre(iv(p / 16.0, (p + 1) / 16.0)), sv = cre(iv(q / 16.0, (q + 1) / 16.0));
        I kp, be;
        geo2d(&g, xof2(P, tv, sv), hof2(P, sv), M_, S_); if (bad) FAIL("real-geo");
        if (!(g.q[1].r.h < 0 && lo(g.q[3].r) > 0 && lo(g.r[1].r) > 0 && g.r[0].r.h < 0 && lo(g.a.r) > 0)) FAIL("order");
        kp = dv(g.e[1][1].r, mul(pt(2), mul(g.Xi.r, add(sq(g.r[1].r), g.a2.r)))); if (!(kp.h < 0)) FAIL("kappa");
        be = dv(add(pev2(&P->w, tv, sv).i, iv(-tau, tau)), kp);
        P->blo = -mx(-P->blo, -lo(be)); P->bhi = mx(P->bhi, be.h);
    }
    if (bad) FAIL("bad");
    if (!(P->blo > 0 && P->bhi < BMAX)) FAIL("beta");

    /* Inscribed Cartesian spin range: a_left = sup_{s in [-1,1]} a(x(+1, s), h(s)), a_right = inf_{s in [-1,1]} a(x(-1, s), h(s)) */
    P->a_left = 0; P->a_right = 1e300;
    for (q = -16; q < 16; q++) {
        C sv = cre(iv(q / 16.0, (q + 1) / 16.0));
        geo2d(&g, xof2(P, cp(1), sv), hof2(P, sv), M_, S_); if (bad) FAIL("edge-a+");
        P->a_left = mx(P->a_left, g.a.r.h);
        geo2d(&g, xof2(P, cp(-1), sv), hof2(P, sv), M_, S_); if (bad) FAIL("edge-a-");
        P->a_right = -mx(-P->a_right, -lo(g.a.r));
    }
    if (!(P->a_left < P->a_right) || bad) FAIL("cartesian-empty");
    return 1;
}

int main(int ac, char **av) {
    Patch2D P; double wr = 0.369469541271, wi = -0.061986685752, lr = 1.550866463976, li = 0.091354669922;
    const char *why = ""; int i, ok;
    memset(&P, 0, sizeof(P));
    P.x0 = 2.0654296875; P.h0 = 0.02; P.dx = 0.002; P.dh = 0.00025; P.gam = 13.7;
    for (i = 1; i < ac; i++) {
        if (!strcmp(av[i], "-v")) VERB = 1;
        else if (!strncmp(av[i], "x0=", 3)) P.x0 = strtod(av[i] + 3, 0);
        else if (!strncmp(av[i], "h0=", 3)) P.h0 = strtod(av[i] + 3, 0);
        else if (!strncmp(av[i], "dx=", 3)) P.dx = strtod(av[i] + 3, 0);
        else if (!strncmp(av[i], "dh=", 3)) P.dh = strtod(av[i] + 3, 0);
        else if (!strncmp(av[i], "gam=", 4)) P.gam = strtod(av[i] + 4, 0);
        else if (!strncmp(av[i], "bmax=", 5)) BMAX = strtod(av[i] + 5, 0);
        else if (!strncmp(av[i], "rf=", 3)) RF = strtod(av[i] + 3, 0);
        else if (!strncmp(av[i], "nsub=", 5)) NSUB_T = NSUB_S = atoi(av[i] + 5);
        else if (!strncmp(av[i], "msub=", 5)) MS_SUB = MT_SUB = atoi(av[i] + 5);
        else if (!strncmp(av[i], "mrt=", 4)) MR_T = atoi(av[i] + 4);
        else if (!strncmp(av[i], "mrs=", 4)) MR_S = atoi(av[i] + 4);
        else if (!strncmp(av[i], "m=", 2)) M_ = atoi(av[i] + 2);
        else if (!strncmp(av[i], "s=", 2)) S_ = atoi(av[i] + 2);
        else if (!strncmp(av[i], "seed=", 5)) sscanf(av[i] + 5, "%lf,%lf,%lf,%lf", &wr, &wi, &lr, &li);
        else if (!strcmp(av[i], "noW")) WANTW = 0;
    }
    set_upward();
    if ((get_csr() & 0x6000u) != 0x4000u) { printf("rounding mode not set\n"); return 2; }
    tables(); if (bad) { printf("table failure\n"); return 2; }
    printf("KdS 2D gravitational Teukolsky s=%d, m=%d: x0=%.10g dx=%.6g h0=%.10g dh=%.6g gam=%.6g\n",
           S_, M_, P.x0, P.dx, P.h0, P.dh, P.gam);
    ok = cert_patch2d(&P, cc(pt(wr), pt(wi)), cc(pt(lr), pt(li)), &why);
    if (!ok) { printf("FAIL 2D patch (%s)\n", why); return 1; }
    { I lam_lo = mul(pt(3), sub(pt(P.h0), pt(P.dh))), lam_hi = mul(pt(3), add(pt(P.h0), pt(P.dh)));
      printf("CERTIFIED 2D OPEN RECTANGLE (a/M, Lambda M^2) in [%s, %s] x [%s, %s]:\n",
             up(P.a_left), dn(P.a_right), up(lo(lam_lo)), dn(lam_hi.h));
      printf("  %s < beta_grav(a, Lambda) < %s (< %.4g), |W_CH(a, Lambda)| > %s, c=%.3g, tau=%.3g\n",
             dn(P.blo), up(P.bhi), BMAX, dn(P.W), P.c, P.tau); }
    return 0;
}
