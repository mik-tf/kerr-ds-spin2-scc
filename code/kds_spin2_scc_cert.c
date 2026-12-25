/* kds_spin2_scc_cert.c
 *
 * Standalone C99 interval certificate on a CONTINUOUS REAL INTERVAL of Kerr-de Sitter spins:
 * for every real a in the tiled range (M = 1, Lambda = 3/50, h = Lambda/3 = 1/50), proves the
 * existence of a continuous branch of spin s = -2 gravitational Teukolsky quasinormal modes
 * (omega(a), lambda(a)) with:
 *   (1) 0 < beta_grav(a) = -Im(omega(a)) / kappa_-(a) < 1/2, and
 *   (2) |W_CH(a)| > 0, where W_CH is the Cauchy-horizon connection Wronskian between the
 *       future-event-horizon ingoing mode R_in(r_+) and the right-Cauchy-horizon smooth mode
 *       R_smooth(r_-).
 *
 * Equations (Casals & Teixeira da Costa, arXiv:2105.13329, Sec. 3, mu = 1, s = -2):
 *   radial : Delta u' = w,  Delta w' = -s Delta' w - G(r) u,
 *            G = K^2 - i s K Delta' + Delta V0,  K = Xi (w (r^2+a^2) - a m),
 *            V0 = 4 i s w Xi r - 2 h (1+3s+2s^2) r^2 + s(1 - h a^2) - lam
 *                 + 2 Xi^2 a m w - a^2 Xi^2 w^2.
 *   angular: P u' = w,      P w' = -Q(z) u,  P = (1-z^2)(1 + h a^2 z^2),
 *            Q = (lam - 2 h a^2 (1+2s^2) z^2) P + (1-z^2) z^2 (-2 h a^2 Xi^2 m nu + Xi^3 nu^2)
 *                - 2 s nu Xi^2 z (1-z^2) - J^2,
 *            nu = a w,  J = Xi m + s z (Xi - 2 h a^2 (1-z^2)).
 *
 * Parameter: x = r_+, with a^2 = 2x/(1 - h x^2) - x^2 (rational; regular up to extremality).
 * Chebyshev interpolation on NC = 24 nodes + complex 32-gon Hermite remainder + Newton-Kantorovich
 * contraction certifies a unique continuous mode branch on each patch and links adjacent patches.
 *
 * Arithmetic: binary64, MXCSR upward rounding for the whole run (zero libm, zero FMA, zero hwsqrt,
 * zero x87), intervals stored as (-lo, hi).
 *
 * Options: x0= x1= start/stop r_+, or a0= a1= in spin; seed=Re w,Im w,Re lam,Im lam;
 *          del= initial half-step in r_+; bmax= upper bound on beta (default 0.5);
 *          m= (default 2); s= (default -2); nsub= (default 16); rf= (default 8); noW; diag; -v.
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
static I rat(double p, double q) { return dv(pt(p), pt(q)); }
static double mag(I a) { return mx(ab(a.n), ab(a.h)); }
static double mid(I a) { return 0.5 * (a.h - a.n); }
static double nsqrt(double x) { /* HEURISTIC Newton */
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

#define NR 56            /* radial series length */
#define NA 64            /* angular series length (3-step shooting z=+-1 -> +-0.5 -> +-0.25 -> 0) */
#define NX 110
#define NC 24            /* Chebyshev nodes */
#define DG 12            /* degree of centre curves */
#define TT 2.5           /* radius of t-disc */
#define MS 200
#define PD 9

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

static double ypow(double y, int j);
static double tailfac(double y, int N);

/* ---------- first-order Taylor models in (u, v) for sharp polygon-boundary sup ---------- */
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
typedef struct { T u, w; } ST;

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

typedef struct { C u, w; } S2;

static double ypow(double y, int j) { double v = 1; int k; for (k = 0; k < j; k++) v *= y; return v; }
static double tailfac(double y, int N) {
    double th = 1 / y, t = 1, e1; int k;
    if (!(y > 1)) { bad = 1; return 1e300; }
    for (k = 0; k <= N; k++) t *= th;
    e1 = dsub(1, th); if (!(e1 > 0)) { bad = 1; return 1e300; }
    return t / e1;
}

/* Frobenius step: x d(x) u' = w, x d(x) w' = -s e(x) w - g(x) u, summed at x = 1.
 * d: degree 3, e: degree 3, g: degree 6, del = -s - 2 rho. */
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

/* Regular Taylor step: D(t) u' = v, D(t) v' = -E(t) v - H(t) u, v = h w, from t = 0 to t = 1. */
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

/* Error frame: y = c + Q e, |e_j| <= r[j] */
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

/* ---------- geometry as a function of x = r_+ ---------- */
typedef struct { C x, a, a2, al, Xi, r[4], q[4], e[4][5]; int m, s; } Geo;
static I HH;
static int M_ = 2, S_ = -2;
static double BMAX = 0.5;
static int WANTW = 1;

static C cub(const C *e, C s) { return cadd(e[1], cmul(s, cadd(e[2], cmul(s, cadd(e[3], cmul(s, e[4])))))); }
static C dcub(const C *e, C s) { return cadd(e[2], cmul(s, cadd(csc(2, e[3]), csc(3, cmul(s, e[4]))))); }
static C a2of(C x) { C x2 = csq(x); return csub(cdv(csc(2, x), csub(cp(1), cs(HH, x2))), x2); }
static C da2of(C x) { C hx2 = cs(HH, csq(x)); return csub(cdv(csc(2, cadd(cp(1), hx2)), csq(csub(cp(1), hx2))), csc(2, x)); }

static C root(const C *e, C g) {
    C c = ctr(g), v, B, N; double w; int k;
    for (k = 0; k < 40; k++) { C z = ctr(csub(c, cdv(ctr(cub(e, c)), ctr(dcub(e, c))))); double d = cmag(csub(z, c)); c = z; if (d <= 1e-16 * cmag(c)) break; }
    v = cub(e, c); w = 1.05 * cmag(cdv(v, dcub(e, c))) + 1e-300;
    for (k = 0; k < 12; k++) { B = cw(c, w); N = csub(c, cdv(v, dcub(e, B))); if (bad) return c; if (sub_c(N, B)) return N; w *= 1.5; }
    bad = 1; return c;
}

static void geo(Geo *g, C x, int m, int s_spin) {
    C c = ctr(x), dx = csub(x, c), one = cp(1), d, sr; int j, k; double y;
    g->x = x; g->m = m; g->s = s_spin;
    d = da2of(x); g->a2 = cadd(a2of(c), cmul(d, dx));
    y = nsqrt(mid(g->a2.r)); if (!(y > 0 && lo(g->a2.r) > 0)) { bad = 1; return; }
    sr = csub(g->a2, cre(sq(pt(y)))); g->a = cadd(cp(y), cdv(sr, cw(cp(2 * y), cmag(sr) / y)));
    g->al = cs(HH, g->a2);
    g->Xi = cadd(one, g->al);
    { C dD = csub(csub(csc(2, csub(one, g->al)), cs(HH, csc(12, csq(x)))), cs(HH, csc(2, cmul(x, d))));
      C c0 = csub(csub(csc(2, cmul(csub(one, cs(HH, a2of(c))), c)), cs(HH, csc(4, cmul(c, csq(c))))), cp(2));
      g->e[2][1] = cadd(c0, cmul(dD, dx)); }
    g->e[2][2] = csub(csub(one, g->al), cs(HH, csc(6, csq(x)))); g->e[2][3] = cs(HH, csc(-4, x)); g->e[2][4] = cre(neg(HH)); g->e[2][0] = czero();
    g->q[2] = czero(); if (bad) return;
    { double f = nsqrt(1 / mid(HH));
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

/* Station schedules: Leg 0: r_+ -> x+ex[0]; 1: r_c -> x+ex[0]; 2: r_+ -> x+ex[1]; 3: r_- -> x+ex[1]. */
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

/* Build symmetric-form potential Gt(r_hz + s + u) (degree 6 in u) directly at r_loc = r_hz + s,
 * with zero polynomial-shift cancellation! */
static void build_G_at(const Geo *g, int hz, double s_off, C w, C lam, const C *D_loc, C *G) {
    C K[3], V[3], Dp[4], Dpp[3], rloc = cadd(g->r[hz], cp(s_off)), Xi2 = csq(g->Xi);
    int i, j; double sd = g->s;
    K[0] = cmul(g->Xi, csub(cmul(cadd(csq(rloc), g->a2), w), csc(g->m, g->a)));
    K[2] = cmul(g->Xi, w);
    K[1] = csc(2, cmul(K[2], rloc));
    Dp[0] = D_loc[1]; Dp[1] = csc(2, D_loc[2]); Dp[2] = csc(3, D_loc[3]); Dp[3] = csc(4, D_loc[4]);
    Dpp[0] = csc(2, D_loc[2]); Dpp[1] = csc(6, D_loc[3]); Dpp[2] = csc(12, D_loc[4]);
    { C v2 = cre(mul(pt(-2 * (1 + 3 * sd + 2 * sd * sd)), HH));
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

static Fr shoot_fr(const Geo *g, C w, C lam, int l) {
    int hz = LH[l], i, j, n, sym = (g->s == -2); const C *e = g->e[hz];
    int seff = sym ? 0 : g->s;
    C D_loc[5], G_loc[7], D[5], d[4], ef[4], gf[7], E[4], H[7];
    C K0, rho, del, T, z[2], B[2][2]; S2 y; Fr f; double r0[2] = {0, 0};
    const S2 e0 = {cp(1), czero()}, e1 = {czero(), cp(1)};
    memset(&f, 0, sizeof(f));
    K0 = cmul(g->Xi, csub(cmul(cadd(csq(g->r[hz]), g->a2), w), csc(g->m, g->a)));
    if (hz == 2) rho = csub(cp(sym ? 1 : -g->s), cmuli(cdv(K0, e[1])));      /* r_+: ingoing  1 - i K_+/Delta'_+ */
    else rho = cadd(cp(sym ? -1 : 0), cmuli(cdv(K0, e[1])));                 /* r_c, r_-:    -1 + i K_j/Delta'_j */
    del = csub(cp(-seff), csc(2, rho));
    for (n = 0; n <= lg[l].n; n++) {
        C end = n < lg[l].n ? cp(lg[l].s[n]) : csub(cp(ex[l / 2]), g->q[hz]);
        double s = n ? lg[l].s[n - 1] : 0, rh;
        T = csub(end, cp(s));
        if (!n) {
            C Tk = cp(1);
            build_G_at(g, hz, 0.0, w, lam, e, G_loc);
            rh = hrho(e, 1, 0.55) / cmag(T);
            for (i = 0; i <= 3; i++) { d[i] = cmul(e[i + 1], Tk); ef[i] = sym ? czero() : cmul(csc(i + 1, e[i + 1]), Tk); Tk = cmul(Tk, T); }
            Tk = cp(1); for (i = 0; i <= 6; i++) { gf[i] = cmul(G_loc[i], Tk); Tk = cmul(Tk, T); }
            y = frob_c(d, ef, seff, gf, rho, del, rh, NR);
            z[0] = y.u; z[1] = y.w;
            B[0][0] = B[1][1] = cp(1); B[0][1] = B[1][0] = czero(); reframe(&f, z, B, r0);
        } else {
            C T2 = csq(T), Tk = cp(1); S2 a, b; C M[2][2];
            shiftD(e, s, D_loc);
            build_G_at(g, hz, s, w, lam, D_loc, G_loc);
            rh = hrho(D_loc, 0, 0.55) / cmag(T);
            for (i = 0; i <= 4; i++) { D[i] = cmul(D_loc[i], Tk); Tk = cmul(Tk, T); }
            Tk = csc(seff, T); for (i = 0; i <= 3; i++) { E[i] = sym ? czero() : cmul(csc(i + 1, D_loc[i + 1]), Tk); Tk = cmul(Tk, T); }
            Tk = T2; for (i = 0; i <= 6; i++) { H[i] = cmul(G_loc[i], Tk); Tk = cmul(Tk, T); }
            a = taylor_c(D, E, H, T, e0, rh, NR);
            b = taylor_c(D, E, H, T, e1, rh, NR);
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
static C wron(S2 a, S2 b) { return csub(cmul(a.u, b.w), cmul(b.u, a.w)); }
static C F1(const Geo *g, C w, C lam) { return wron_fr(shoot_fr(g, w, lam, 0), shoot_fr(g, w, lam, 1)); }
static C FW(const Geo *g, C w, C lam) { return wron_fr(shoot_fr(g, w, lam, 2), shoot_fr(g, w, lam, 3)); }

static void build_G_at_t(const Geo *g, int hz, double s_off, T w, T lam, const C *D_loc, T *G) {
    T K[3], V[3]; C Dp[4], Dpp[3], rloc = cadd(g->r[hz], cp(s_off)), Xi2 = csq(g->Xi);
    int i, j; double sd = g->s;
    K[0] = tsm(g->Xi, tsub(tsm(cadd(csq(rloc), g->a2), w), tc(csc(g->m, g->a))));
    K[2] = tsm(g->Xi, w);
    K[1] = tsm(csc(2, rloc), K[2]);
    Dp[0] = D_loc[1]; Dp[1] = csc(2, D_loc[2]); Dp[2] = csc(3, D_loc[3]); Dp[3] = csc(4, D_loc[4]);
    Dpp[0] = csc(2, D_loc[2]); Dpp[1] = csc(6, D_loc[3]); Dpp[2] = csc(12, D_loc[4]);
    { C v2 = cre(mul(pt(-2 * (1 + 3 * sd + 2 * sd * sd)), HH));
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

static ST shoot_t(const Geo *g, T w, T lam, int l) {
    int hz = LH[l], i, n, sym = (g->s == -2); const C *e = g->e[hz];
    int seff = sym ? 0 : g->s;
    C D_loc[5], D[5], d[4], ef[4], E[4]; T G_loc[7], gf[7], H[7], K0, rho, del; C Tstep; ST y;
    K0 = tsm(g->Xi, tsub(tsm(cadd(csq(g->r[hz]), g->a2), w), tc(csc(g->m, g->a))));
    if (hz == 2) rho = tsub(tc(cp(sym ? 1 : -g->s)), ti(tsm(cinv(e[1]), K0)));
    else rho = tadd(tc(cp(sym ? -1 : 0)), ti(tsm(cinv(e[1]), K0)));
    del = tsub(tc(cp(-seff)), tsc(2, rho));
    y.u = y.w = tc(czero());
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
        } else {
            C T2 = csq(Tstep), Tk = cp(1);
            shiftD(e, s, D_loc);
            build_G_at_t(g, hz, s, w, lam, D_loc, G_loc);
            rh = hrho(D_loc, 0, 0.55) / cmag(Tstep);
            for (i = 0; i <= 4; i++) { D[i] = cmul(D_loc[i], Tk); Tk = cmul(Tk, Tstep); }
            Tk = csc(seff, Tstep); for (i = 0; i <= 3; i++) { E[i] = sym ? czero() : cmul(csc(i + 1, D_loc[i + 1]), Tk); Tk = cmul(Tk, Tstep); }
            Tk = T2; for (i = 0; i <= 6; i++) { H[i] = tsm(Tk, G_loc[i]); Tk = cmul(Tk, Tstep); }
            y = taylor_t(D, E, H, Tstep, y, rh, NR);
        }
        if (bad) break;
    }
    return y;
}
/* QR-reframed first-order Taylor model in (u, v): keeps center polynomial exact (point coeffs)
 * and absorbs dx-interval wrapping and quadratic remainder into a rotated 2x2 QR error frame. */
typedef struct { T c[2]; C Q[2][2]; double r[2]; } FrT;
static T tctr(T x) { T t; t.v = ctr(x.v); t.a = ctr(x.a); t.b = ctr(x.b); t.r = 0; return t; }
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
/* Circumscribing 16-gon or 32-gon for |u| <= R (selected via nu=16 or nu=32):
 * by 1D maximum modulus in u, sup_{|u|<=R, |v|<=R} <= sup_{u on NU-gon, |v|<=R}. */
#define NUMAX 32
static int NU = 16;
static double ux[NUMAX], uy[NUMAX];
static void init_ugon(void) {
    I c = isqrt(pt(0.5)), s; int j, nh = (NU == 32) ? 3 : 2;
    double rad = (NU == 32) ? 1.01 : 1.025;
    if (NU != 16 && NU != 32) { bad = 1; return; }
    for (j = 0; j < nh; j++) c = isqrt(dv(add(pt(1), c), pt(2))); /* cos(pi/NU) */
    s = isqrt(sub(pt(1), sq(c)));
    { double C1 = mid(c), S1 = mid(s), C2 = C1 * C1 - S1 * S1, S2_ = 2 * C1 * S1, x = rad * C1, y = rad * S1, u;
      for (j = 0; j < NU; j++) { ux[j] = x; uy[j] = y; u = x * C2 - y * S2_; y = x * S2_ + y * C2; x = u; } }
    for (j = 0; j < NU; j++) { int k = (j + 1) % NU; I cr, dx = sub(pt(ux[k]), pt(ux[j])), dy = sub(pt(uy[k]), pt(uy[j]));
        cr = sub(mul(pt(ux[j]), pt(uy[k])), mul(pt(uy[j]), pt(ux[k])));
        if (!(lo(sub(cr, isqrt(add(sq(dx), sq(dy))))) > 0)) bad = 1; } /* every edge at distance > 1 from 0 */
}

static C F1_frt(const Geo *g, C wc, double rw, C lc, double rl) {
    T wt = tc(wc), lt = tc(lc); RW_ = rw; RL_ = rl; wt.a = cp(1); lt.b = cp(1);
    return wron_frt(shoot_frt(g, wt, lt, 0), shoot_frt(g, wt, lt, 1));
}
static C FW_frt(const Geo *g, C wc, double rw, C lc, double rl) {
    T wt = tc(wc), lt = tc(lc); RW_ = rw; RL_ = rl; wt.a = cp(1); lt.b = cp(1);
    return wron_frt(shoot_frt(g, wt, lt, 2), shoot_frt(g, wt, lt, 3));
}

/* Angular Wronskian A(w, lam) at z = 0 of regular solutions at z = +1 and z = -1 */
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

/* ---------- patch machinery (identical to P48 PASS02) ---------- */
#define NE 32
#define LEB 3.1
static I tn[NC];
static double vx[NE], vy[NE];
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
}
typedef struct { int n; C c[DG + 1]; } Pol;
static C pev(const Pol *p, C t) { C b1 = czero(), b2 = czero(), b; int k; C t2 = csc(2, t);
    for (k = p->n; k >= 1; k--) { b = cadd(csub(cmul(t2, b1), b2), p->c[k]); b2 = b1; b1 = b; }
    return cadd(csub(cmul(t, b1), b2), p->c[0]); }
static void fit(Pol *p, const C *f, double drop) { int j, k;
    for (k = 0; k <= DG; k++) { C s = czero();
        for (j = 0; j < NC; j++) { double a = 1, b = mid(tn[j]), T = k ? b : 1; int i; for (i = 2; i <= k; i++) { T = 2 * mid(tn[j]) * b - a; a = b; b = T; } s = cadd(s, csc(T, ctr(f[j]))); }
        p->c[k] = ctr(csc((k ? 2.0 : 1.0) / NC, s)); }
    p->n = DG; while (p->n > 1 && cmag(p->c[p->n]) < drop) p->n--; }

typedef struct { double xl, xr, x0, del; Pol w, l; double r, tau, c, R, blo, bhi, W, alo, ahi, kap; } Patch;
static C xof(const Patch *P, C t) { return cadd(cp(P->x0), csc(P->del, t)); }
static void Fpt(const Geo *g, C w, C l, C *o) { o[0] = F1(g, w, l); o[1] = F2(g, w, l); }
static void jacp(const Geo *g, C w, C l, double d, C J[2][2]) {
    C p[2], q[2]; int i; I id = inv(pt(2 * d));
    Fpt(g, cadd(w, cp(d)), l, p); Fpt(g, csub(w, cp(d)), l, q); for (i = 0; i < 2; i++) J[i][0] = cs(id, csub(p[i], q[i]));
    Fpt(g, w, cadd(l, cp(d)), p); Fpt(g, w, csub(l, cp(d)), q); for (i = 0; i < 2; i++) J[i][1] = cs(id, csub(p[i], q[i]));
}
static void inv2(C J[2][2], C A[2][2]) { C e; int i, j; C K[2][2];
    for (i = 0; i < 2; i++) for (j = 0; j < 2; j++) K[i][j] = ctr(J[i][j]);
    e = cinv(ctr(csub(cmul(K[0][0], K[1][1]), cmul(K[0][1], K[1][0]))));
    A[0][0] = ctr(cmul(K[1][1], e)); A[1][1] = ctr(cmul(K[0][0], e)); A[0][1] = ctr(cneg(cmul(K[0][1], e))); A[1][0] = ctr(cneg(cmul(K[1][0], e))); }
static int newton(const Geo *g, C *w, C *l, double d) { int it, k; double last = 1e300;
    C J[2][2], A[2][2], F[2]; *w = ctr(*w); *l = ctr(*l);
    jacp(g, *w, *l, d, J); inv2(J, A); if (bad) return 0;
    for (it = 0; it < 14; it++) { C dw, dl; double s; Fpt(g, *w, *l, F); for (k = 0; k < 2; k++) F[k] = ctr(F[k]);
        dw = cadd(cmul(A[0][0], F[0]), cmul(A[0][1], F[1])); dl = cadd(cmul(A[1][0], F[0]), cmul(A[1][1], F[1]));
        s = cmag(dw) + cmag(dl); if (bad || !(s < 1)) return 0;
        *w = ctr(csub(*w, dw)); *l = ctr(csub(*l, dl)); if (s < 3e-15 || (s < 1e-9 && s > 0.3 * last)) return 1; last = s;
        if (s > 1e-9) { jacp(g, *w, *l, d, J); inv2(J, A); } }
    return 0; }

/* Analyticity on the complex polygon hull x {|u|,|v|<=R}: checks no horizon collision and no Frobenius pole n - del = 0 (n >= 1). */
static int analytic(const Patch *P) {
    Geo g; I b = iv(-2.53, 2.53); C t = cc(b, b), w; int l, j; double e;
    geo(&g, xof(P, t), M_, S_); if (bad) return 0;
    w = cw(pev(&P->w, t), 1.05 * P->R);
    for (l = 0; l < 4; l++) {
        int hz = LH[l];
        C K0 = cmul(g.Xi, csub(cmul(cadd(csq(g.r[hz]), g.a2), w), csc(g.m, g.a)));
        C rho = hz == 2 ? csub(cp(-g.s), cmuli(cdv(K0, g.e[hz][1]))) : cmuli(cdv(K0, g.e[hz][1]));
        C del = csub(cp(-g.s), csc(2, rho));
        C end = csub(cp(ex[l / 2]), g.q[hz]);
        double ql, qh;
        /* del must avoid all positive integers n >= 1 */
        int ok_del = (del.r.h < 1.0) || (lo(del.i) > 0.0) || (del.i.h < 0.0);
        if (!ok_del) {
            int k;
            for (k = 1; k <= 10; k++) if (lo(del.r) > k && del.r.h < k + 1) ok_del = 1;
        }
        if (!ok_del) return 0;
        ql = -mx(0, mx(-lg[l].s[lg[l].n - 1], -lo(end.r)));
        qh = mx(0, mx(lg[l].s[lg[l].n - 1], end.r.h));
        e = cmag(cc(pt(0), end.i));
        for (j = 0; j < 4; j++) if (j != hz) {
            C d = csub(j == 2 ? czero() : g.q[j], hz == 2 ? czero() : g.q[hz]);
            if (!(lo(d.r) > qh || d.r.h < ql || lo(d.i) > e || d.i.h < -e)) return 0;
        }
    }
    if (!(cmag(g.al) < 0.5) || !(cmin(g.Xi) > 0)) return 0;
    return !bad;
}

#define FAIL(s) do { *why = s; return 0; } while (0)
static int NSUB = 8;
static double RF = 3;
static int DIAG = 0;

static C edge(int j, int n) { int k = j / n, i = j % n, q = (k + 1) % NE; I f = iv(i / (double)n, (i + 1) / (double)n);
    return cc(add(pt(vx[k]), mul(sub(pt(vx[q]), pt(vx[k])), f)), add(pt(vy[k]), mul(sub(pt(vy[q]), pt(vy[k])), f))); }

static int patch(Patch *P, C sw, C sl, C *dw, C *dl, double sx, const char **why) {
    static C fw[NC], fl[NC], Wj[NC]; Geo g; int j, i, k, b; C J[2][2], A[2][2], A3[3][2][2], F[2], pw = sw, plm = sl;
    double px = sx, d, MW = 0, y[2] = {0, 0}, cm[2] = {0, 0}, DW[2] = {0, 0}, SA[2], er, Rr, tau, qres = 0, qsup = 0, W0; Pol Q;
    bad = 0; P->x0 = 0.5 * (P->xl + P->xr); P->del = 0.5 * (P->xr - P->xl);
    { I u = add(pt(P->x0), pt(P->del)), v = sub(pt(P->x0), pt(P->del)); if (!(lo(u) == P->xr && u.h == P->xr && lo(v) == P->xl && v.h == P->xl)) FAIL("grid"); }
    geo(&g, cp(P->x0), M_, S_); if (bad) FAIL("geo0"); mklegs(&g); if (bad) FAIL("legs");
    P->kap = ab(mid(cdv(g.e[1][1], csc(2, cmul(g.Xi, cadd(csq(g.r[1]), g.a2)))).r));
    P->R = P->kap * 0.12; if (P->R > 1.5e-2) P->R = 1.5e-2;
    d = P->R / 8192;
    for (j = 0; j < NC; j++) { double x = P->x0 + P->del * mid(tn[j]); C w = cadd(pw, csc(x - px, *dw)), l = cadd(plm, csc(x - px, *dl));
        geo(&g, cp(x), M_, S_); if (bad || !newton(&g, &w, &l, d)) FAIL("newton");
        if (px != x) { *dw = ctr(csc(1 / (x - px), csub(w, pw))); *dl = ctr(csc(1 / (x - px), csub(l, plm))); }
        pw = w; plm = l; px = x; fw[j] = w; fl[j] = l; }
    fit(&P->w, fw, 2e-15); fit(&P->l, fl, 2e-15);
    if (!analytic(P)) FAIL("analytic");
    for (k = 0; k < 3; k++) { C t = cp(k - 1); geo(&g, ctr(xof(P, t)), M_, S_); jacp(&g, ctr(pev(&P->w, t)), ctr(pev(&P->l, t)), d, J); inv2(J, A3[k]); if (bad) FAIL("A"); }
    for (i = 0; i < 2; i++) for (b = 0; b < 2; b++) { C m = A3[0][i][b], z = A3[1][i][b], q = A3[2][i][b];
        A3[0][i][b] = z; A3[1][i][b] = ctr(csc(0.5, csub(q, m))); A3[2][i][b] = ctr(csub(csc(0.5, cadd(q, m)), z)); }
#define PREC(t) for (i = 0; i < 2; i++) for (b = 0; b < 2; b++) A[i][b] = cadd(A3[0][i][b], cmul(t, cadd(A3[1][i][b], cmul(t, A3[2][i][b]))))
    SA[0] = SA[1] = 0;
    for (j = 0; j < NE * NSUB; j++) { C t, w, l, F1v; int ku; t = edge(j, NSUB);
        geo(&g, xof(P, t), M_, S_); w = pev(&P->w, t); l = pev(&P->l, t); if (bad) FAIL("sup-geo");
        PREC(t);
        F1v = F2(&g, cw(w, 1.04 * P->R), cw(l, P->R)); if (bad) FAIL("sup");
        if (WANTW) { MW = mx(MW, cmag(FW_frt(&g, w, P->R, l, P->R))); if (bad) FAIL("supW"); }
        for (ku = 0; ku < NU; ku++) {
            int kv = (ku + 1) % NU;
            double ax = ux[ku] * P->R, ay = uy[ku] * P->R, bx = ux[kv] * P->R, by = uy[kv] * P->R;
            double cx = 0.5 * (ax + bx), cy = 0.5 * (ay + by);
            double ru = mx(mx(ax - cx, cx - ax), mx(bx - cx, cx - bx)) + mx(mx(ay - cy, cy - ay), mx(by - cy, cy - by));
            C wu = cadd(w, cc(pt(cx), pt(cy)));
            F[0] = F1_frt(&g, wu, ru, l, P->R);
            F[1] = F1v;
            if (bad) FAIL("sup");
            for (i = 0; i < 2; i++) SA[i] = mx(SA[i], cmag(cadd(cmul(A[i][0], F[0]), cmul(A[i][1], F[1]))));
        }
    }
    er = 1.01 * (d / P->R) * (d / P->R) / P->R;
    for (j = 0; j < NC; j++) { C t = cre(tn[j]), w, l; double s;
        geo(&g, xof(P, t), M_, S_); w = pev(&P->w, t); l = pev(&P->l, t); Fpt(&g, w, l, F); jacp(&g, w, l, d, J); PREC(t); if (bad) FAIL("node");
        for (i = 0; i < 2; i++) { y[i] = mx(y[i], cmag(cadd(cmul(A[i][0], F[0]), cmul(A[i][1], F[1])))); s = 0;
            for (b = 0; b < 2; b++) { C e = cadd(cmul(A[i][0], J[0][b]), cmul(A[i][1], J[1][b])); if (b == i) e = csub(e, cp(1)); s += cmag(e) + SA[i] * er; }
            cm[i] = mx(cm[i], s); }
        if (WANTW) { C p, q; I id = inv(pt(2 * d)); Wj[j] = FW(&g, w, l);
            p = FW(&g, cadd(w, cp(d)), l); q = FW(&g, csub(w, cp(d)), l); DW[0] = mx(DW[0], cmag(cs(id, csub(p, q))) + MW * er);
            p = FW(&g, w, cadd(l, cp(d))); q = FW(&g, w, csub(l, cp(d))); DW[1] = mx(DW[1], cmag(cs(id, csub(p, q))) + MW * er); if (bad) FAIL("nodeW"); } }
    for (i = 0; i < 2; i++) { y[i] = LEB * y[i] + E0 * SA[i]; cm[i] = LEB * cm[i] + 2 * E0 * (SA[i] / P->R + 1); }
    y[0] = mx(y[0], y[1]); cm[0] = mx(cm[0], cm[1]);
    Rr = RF * y[0] + 1e-13; if (!(Rr < 0.1 * P->R)) FAIL("residual");
    { double q = dsub(P->R, Rr), v = 2 * 4 * Rr / dmul(q, q); P->c = cm[0] + v * mx(SA[0], SA[1]); }
    if (DIAG) printf("  diag del=%.3g SA=%.3g %.3g y=%.3g cm=%.3g R=%.3g c=%.3g E0SA=%.3g ser=%.3g\n", P->del, SA[0], SA[1], y[0], cm[0], P->R, P->c, E0 * mx(SA[0], SA[1]), SA[0] * er);
    if (!(P->c < 0.9)) FAIL("contraction");
    if (!(y[0] + P->c * Rr < Rr)) FAIL("ball");
    tau = y[0] / dsub(1, P->c); P->r = Rr; P->tau = tau;
    P->W = 0;
    if (WANTW) { double q, D, m = 1e300;
        fit(&Q, Wj, 0); for (j = 0; j < NC; j++) qres = mx(qres, cmag(csub(Wj[j], pev(&Q, cre(tn[j])))));
        for (j = 0; j < NE; j++) { k = (j + 1) % NE; qsup = mx(qsup, cmag(pev(&Q, cc(iv(-mx(-vx[j], -vx[k]), mx(vx[j], vx[k])), iv(-mx(-vy[j], -vy[k]), mx(vy[j], vy[k])))))); }
        W0 = LEB * qres + E0 * (MW + qsup); q = dsub(P->R, tau); D = 8 * tau / dmul(q, q) * MW;
        W0 += tau * (LEB * (DW[0] + DW[1]) + 2 * E0 * MW / P->R + D);
        for (j = -64; j < 64; j++) m = -mx(-m, -cmin(pev(&Q, cre(iv(j / 64.0, (j + 1) / 64.0)))));
        P->W = dsub(m, W0); if (!(P->W > 0) || bad) FAIL("W"); }
    P->blo = 1e300; P->bhi = -1e300; P->alo = 1e300; P->ahi = 0;
    for (j = -32; j < 32; j++) { C t = cre(iv(j / 32.0, (j + 1) / 32.0)); I kp, be;
        geo(&g, xof(P, t), M_, S_); if (bad) FAIL("real-geo");
        if (!(g.q[1].r.h < 0 && lo(g.q[3].r) > 0 && lo(g.r[1].r) > 0 && g.r[0].r.h < 0 && lo(g.a.r) > 0)) FAIL("order");
        kp = dv(g.e[1][1].r, mul(pt(2), mul(g.Xi.r, add(sq(g.r[1].r), g.a2.r)))); if (!(kp.h < 0)) FAIL("kappa");
        be = dv(add(pev(&P->w, t).i, iv(-tau, tau)), kp);
        P->blo = -mx(-P->blo, -lo(be)); P->bhi = mx(P->bhi, be.h); P->alo = -mx(-P->alo, -lo(g.a.r)); P->ahi = mx(P->ahi, g.a.r.h); }
    if (bad) FAIL("bad"); if (!(P->blo > 0 && P->bhi < BMAX)) FAIL("beta");
    return 1;
}

static double grid(double d) { double q = 1; while (q > d) q *= 0.5; q *= 0.0009765625; { long n = (long)(d / q); return n * q; } }
static const char *dn(double v) { static char s[8][40]; static int i; double w = dsub(dsub(v, ab(v) * 3.7252902984619141e-09), 1e-300); i = (i + 1) & 7; snprintf(s[i], 40, "%.10g", w); return s[i]; }
static const char *up(double v) { static char s[8][40]; static int i; double w = v + ab(v) * 3.7252902984619141e-09 + 1e-300; i = (i + 1) & 7; snprintf(s[i], 40, "%.10g", w); return s[i]; }
static I aat(double x) { Geo g; geo(&g, cp(x), M_, S_); return g.a.r; }
static double ends(const Patch *P, double t, C *w, C *l) { C a = pev(&P->w, cp(t)), b = pev(&P->l, cp(t)); *w = ctr(a); *l = ctr(b); return mx(cmag(csub(a, *w)), cmag(csub(b, *l))); }

int main(int ac, char **av) {
    double xs = 0, xt = 0, wr = 0.369469541271, wi = -0.061986685752, lr = 1.550866463976, li = 0.091354669922;
    double a0 = 0.5, a1 = 0.90, dlt = 0.004, x, tot[4] = {1e300, 0, 1e300, 0}, amin, amax, hwmin = 1e300, hwmax = 0;
    int dir = -1, n = 0, i, vb = 0; Patch P, L = {0}; C sw, sl, dw, dl, ws, ls; I ha; Patch sta = {0}; double dst = 0;
    for (i = 1; i < ac; i++) {
        if (!strcmp(av[i], "-v")) vb = 1;
        else if (!strncmp(av[i], "a1=", 3)) a1 = strtod(av[i] + 3, 0);
        else if (!strncmp(av[i], "x0=", 3)) xs = strtod(av[i] + 3, 0);
        else if (!strncmp(av[i], "x1=", 3)) xt = strtod(av[i] + 3, 0);
        else if (!strncmp(av[i], "a0=", 3)) a0 = strtod(av[i] + 3, 0);
        else if (!strncmp(av[i], "del=", 4)) dlt = strtod(av[i] + 4, 0);
        else if (!strncmp(av[i], "bmax=", 5)) BMAX = strtod(av[i] + 5, 0);
        else if (!strcmp(av[i], "noW")) WANTW = 0;
        else if (!strncmp(av[i], "seed=", 5)) sscanf(av[i] + 5, "%lf,%lf,%lf,%lf", &wr, &wi, &lr, &li);
        else if (!strncmp(av[i], "nsub=", 5)) NSUB = atoi(av[i] + 5);
        else if (!strncmp(av[i], "nu=", 3)) NU = atoi(av[i] + 3);
        else if (!strncmp(av[i], "rf=", 3)) RF = strtod(av[i] + 3, 0);
        else if (!strcmp(av[i], "diag")) DIAG = 1;
        else if (!strncmp(av[i], "m=", 2)) M_ = atoi(av[i] + 2);
        else if (!strncmp(av[i], "s=", 2)) S_ = atoi(av[i] + 2);
    }
    set_upward();
    if ((get_csr() & 0x6000u) != 0x4000u) { printf("rounding mode not set\n"); return 2; }
    HH = rat(1, 50); tables(); init_ugon(); if (bad) { printf("table failure\n"); return 2; }
    dir = xs > 0 && xt > 0 ? (xt < xs ? -1 : 1) : a1 > a0 ? -1 : 1;
    x = 2; for (i = 0; i < 60; i++) x -= (mid(a2of(cp(x)).r) - a0 * a0) / mid(da2of(cp(x)).r);
    { double q = 9.5367431640625e-07; long k = (long)(x / q); x = (dir < 0 ? k + 1 : k) * q; if (xs > 0) x = xs; }
    sw = cc(pt(wr), pt(wi)); sl = cc(pt(lr), pt(li)); dw = dl = czero();
    ha = aat(x); amin = amax = dir < 0 ? ha.h : lo(ha);
    printf("KdS gravitational Teukolsky s=%d, Lambda M^2 = 3/50, m = %d, start x = r_+ = %.10g, a in [%s, %s]\n", S_, M_, x, dn(lo(ha)), up(ha.h));
    while (xt > 0 ? x != xt : dir < 0 ? amax < a1 : amin > a1) {
        const char *why = ""; C w0 = dw, l0 = dl; int ok = 0; double xe;
        dlt = grid(dlt); if (xt > 0 && dlt >= 0.5 * (dir < 0 ? x - xt : xt - x)) dlt = 0.5 * (dir < 0 ? x - xt : xt - x);
        P.xr = dir < 0 ? x : x + 2 * dlt; P.xl = dir < 0 ? x - 2 * dlt : x; xe = dir < 0 ? P.xl : P.xr;
        if (P.xl > 0) { C s1 = sw, s2 = sl; double sx = x;
            if (dir > 0) { s1 = ctr(cadd(sw, csc(P.xr - x, dw))); s2 = ctr(cadd(sl, csc(P.xr - x, dl))); sx = P.xr; }
            ok = patch(&P, s1, s2, &w0, &l0, sx, &why); }
        if (ok && n) {
            C tp = cp(dir < 0 ? -1 : 1), tq = cp(dir < 0 ? 1 : -1);
            double e = mx(cmag(csub(pev(&L.w, tp), pev(&P.w, tq))), cmag(csub(pev(&L.l, tp), pev(&P.l, tq)))) + L.tau;
            if (bad || !(e < P.r)) { ok = 0; why = "link"; }
        }
        if (!ok) { if (vb) { printf("  try del=%.3g at x=%.10g: %s\n", dlt, x, why); fflush(stdout); } dlt *= 0.7; if (dlt < 1e-9) { printf("STOP at x=%.12g (%s)\n", x, why); break; } continue; }
        n++; dw = w0; dl = l0; bad = 0; ha = aat(xe); if (dir < 0) amax = lo(ha); else amin = ha.h;
        sw = ctr(pev(&P.w, cp(dir < 0 ? -1 : 1))); sl = ctr(pev(&P.l, cp(dir < 0 ? -1 : 1)));
        { double q = 0.5 * (P.ahi - P.alo); hwmin = -mx(-hwmin, -q); hwmax = mx(hwmax, q); }
        printf("%4d x=[%.12g,%.12g] a=[%s,%s] beta in [%s,%s] |W_CH|>%s c=%.2g tau=%.2g\n",
               n, P.xl, P.xr, dn(P.alo), up(P.ahi), dn(P.blo), up(P.bhi), dn(P.W), P.c, P.tau);
        fflush(stdout);
        tot[0] = -mx(-tot[0], -P.blo); tot[1] = mx(tot[1], P.bhi); tot[2] = -mx(-tot[2], -P.W);
        if (n == 1) { sta = P; dst = ends(&P, dir < 0 ? 1 : -1, &ws, &ls); }
        L = P; x = xe; dlt *= P.c < 0.35 ? 1.25 : P.c < 0.48 ? 1.05 : P.c < 0.55 ? 0.98 : 0.88;
    }
    if (n) {
        printf("CERTIFIED for every real a in [%s, %s]: %s < beta_grav(a) < %s", up(amin), dn(amax), dn(tot[0]), up(tot[1]));
        if (WANTW) printf(", |W_CH(a)| > %s", dn(tot[2]));
        printf("; %d linked patches, a half-width from %.3g to %.3g\n", n, hwmin, hwmax);
        printf("START x=%a w=%a,%a lam=%a,%a tau=%a r=%a\n", dir < 0 ? sta.xr : sta.xl, ws.r.h, ws.i.h, ls.r.h, ls.i.h, sta.tau + dst, dsub(sta.r, dst));
        dst = ends(&L, dir < 0 ? -1 : 1, &ws, &ls);
        printf("END   x=%a w=%a,%a lam=%a,%a tau=%a r=%a\n", x, ws.r.h, ws.i.h, ls.r.h, ls.i.h, L.tau + dst, dsub(L.r, dst));
    }
    return n ? 0 : 1;
}
