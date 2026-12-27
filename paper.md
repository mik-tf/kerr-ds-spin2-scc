---
title: 'Spin-2 gravitational Teukolsky mode stability for fourteen branches and linearized strong cosmic censorship on Kerr-de Sitter black holes'
description: "A computer-assisted proof of spin s = -2 Teukolsky mode stability on narrow 2D boxes around (a/M, Lambda M^2) = (1/2, 3/50) for fourteen branches, with certified 1D and 2D families of m = 2 quasinormal modes having beta_grav < 1/2 and W_CH != 0, and generic smooth-data H^1_loc blow-up across the Cauchy horizon for linearized vacuum Einstein perturbations."
author: "Michaël Perreault"
date: "2026-12-25"
format: "article"
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "DejaVu Sans Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
toc: false
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "Spin-2 mode stability and linearized SCC on Kerr-de Sitter"
pdftitle: "Spin-2 gravitational Teukolsky mode stability for fourteen branches and linearized strong cosmic censorship on Kerr-de Sitter black holes"
header-includes:
  - \numberwithin{theorem}{section}
  - \newtheorem{proposition}[theorem]{Proposition}
  - \usepackage{float}
  - \floatplacement{figure}{H}
  - \makeatletter
  - \def\@maketitle{\newpage\null\vskip 0.4em\begin{center}\let\footnote\thanks{\LARGE\@title\par}\vskip 0.8em{\large\lineskip .5em\begin{tabular}[t]{c}\@author\end{tabular}\par}\vskip 0.5em{\large\@date}\end{center}\par\vskip 0.4em}
  - \makeatother
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** We prove three results for spin $s = -2$ gravitational perturbations (the Teukolsky master equation) and the linearized vacuum Einstein equations on subextremal rotating Kerr-de Sitter black holes. First, combining the partial mode stability theorem of Casals and Teixeira da Costa with directed-rounding interval winding-number integration and exact conjugation symmetry, we exclude mode solutions with $\mathrm{Im}\,\omega \ge 0$ (outside the separate $\omega = 0$ stationary/gauge classification sector) for fourteen harmonic branches $(m, \ell)$ with $|m| \in \{1, \dots, 5\}$ on explicit narrow two-dimensional open parameter boxes centered at $(a/M, \Lambda M^2) = (1/2, 3/50)$, together with a proved quadratic large-$\ell$ angular separation lower bound; full all-$(\ell, m)$ mode stability remains open. Second, at $\Lambda M^2 = 3/50$ we certify a continuous branch of $s = -2$, $m = 2$ gravitational quasinormal modes across the spin interval $a/M \in [0.05148640814,\, 0.6264235692]$ via $80$ linked Chebyshev patches in $20$ contiguous segments with all $19$ hexadecimal forward joins verified ($\mathrm{ratio}_{\mathrm{fwd}} \le 0.7473 < 1$), satisfying $0.000167195 < \beta_{\mathrm{grav}}(a) < 0.03472613 \ll 1/2$ and $|W_{\mathrm{CH}}(a)| > 0.0191665$, and we extend the certificate to two thin two-dimensional open Cartesian parameter rectangles in $(a/M, \Lambda M^2)$ around $a/M \approx 0.26$ and $a/M \approx 0.50$. The spin interval stops well short of extremality. Third, for every Kerr-de Sitter black hole in these certified one-dimensional and two-dimensional parameter sets, we construct via covariant Hertz-potential reconstruction a smooth, real, compactly supported, constraint-satisfying linearized vacuum Einstein Cauchy datum whose gauge-invariant extreme Weyl scalar $\Psi_0$ fails to belong to $H^{-1}_{\mathrm{loc}}$ at every point of the controlled right Cauchy horizon segment $\mathcal{CH}_0$, prove that no linearized diffeomorphism or stationary perturbation in $\mathrm{span}\{\partial_M g, \partial_a g, \partial_\Lambda g\}$ cancels this divergence, and deduce by Baire category and Haar nullness that failure of $H^1_{\mathrm{loc}}$ extendibility in every gauge is generic among smooth real linearized vacuum Einstein Cauchy data. Nonlinear strong cosmic censorship remains open.

**Keywords.** Kerr-de Sitter black hole, gravitational perturbations, Teukolsky equation, mode stability, strong cosmic censorship, quasinormal modes, Cauchy horizon, interval arithmetic.

*Version 1.1, 2026-12-27 (revising v1.0.1, 2026-12-25). DOI: [10.5281/zenodo.25620868](https://doi.org/10.5281/zenodo.25620868). CC BY 4.0; the accompanying code is MIT-licensed.*

# Introduction {#sec.intro}

Inside a rotating black hole lies a Cauchy horizon beyond which the Einstein equations cease to determine the future uniquely from initial data on a spacelike Cauchy slice. Penrose's strong cosmic censorship conjecture asserts that for generic smooth initial data, gravitational perturbations destabilize this inner horizon so that no physically admissible extension exists across it. In Christodoulou's modern formulation [Chr], the Cauchy horizon should be inextendible even as a weak solution with locally square-integrable Christoffel symbols, i.e., in the Sobolev space $H^1_{\mathrm{loc}}$.

When the cosmological constant $\Lambda$ is positive, perturbations outside the black hole leak across the cosmological horizon and decay exponentially at rates governed by quasinormal modes (QNMs). Inside the black hole, infalling waves undergo exponential blueshift amplification governed by the surface gravity $\kappa_-$ of the Cauchy horizon. For a mode of frequency $\omega$ with $\mathrm{Im}\,\omega < 0$, the ratio
$$\beta_{\mathrm{grav}} := \frac{-\mathrm{Im}\,\omega}{\kappa_-}$$
controls the radial regularity at the Cauchy horizon: if the Cauchy-horizon connection coefficient $W_{\mathrm{CH}}$ is nonzero, the Teukolsky perturbation develops a singular branch $(r - r_-)^{2 + \beta_{\mathrm{grav}} + i\sigma}$ (for $s = -2$), which after reconstruction into a linearized metric perturbation scales as $(r - r_-)^{\beta_{\mathrm{grav}}}$ and loses $H^1_{\mathrm{loc}}$ regularity precisely when $\beta_{\mathrm{grav}} < 1/2$. Cardoso, Costa, Destounis, Hintz and Jansen [CCDHJ] discovered numerically that nearly extremal charged Reissner-Nordström-de Sitter black holes can exhibit $\beta > 1/2$ for all scalar modes, threatening Christodoulou's formulation in the static charged case. Soon afterward, Dias, Eperon, Reall and Santos [DERS] presented strong numerical and geometric-optics evidence that rotating Kerr-de Sitter black holes behave differently: even for spin-2 gravitational perturbations, modes with $\beta_{\mathrm{grav}} < 1/2$ persist across the subextremal parameter space.

The present paper turns parts of that gravitational picture into rigorous theorems, while keeping sharp fences around what is proved and what remains open. In units $M = 1$, write $h = \Lambda/3 = 1/L^2$, $\alpha = h a^2$, and $\Xi = 1 + \alpha$. Our results divide into three parts:

1. **Certified spin-2 mode stability on narrow 2D boxes for fourteen branches.** Casals and Teixeira da Costa [CT, Theorem 2] proved analytically that spin-$s$ Teukolsky mode solutions on subextremal Kerr-de Sitter black holes cannot exist in $\mathrm{Im}\,\omega \ge 0$ outside an open upper half-disk $\{|\omega| < |m|\,\omega_*,\, \mathrm{Im}\,\omega > 0\}$ and an open real superradiant interval $\omega/m \in (\omega_{\min}, \omega_*)$. For $s = -2$, we enclose both unexcluded sets inside a closed rectangle $\mathcal{R}_m = [-R_m, R_m] \times [0, R_m]$ and certify by directed-rounding interval arithmetic that the coupled radial-angular Wronskian (with Frobenius poles analytically removed) has winding number $W = 0$ on $\partial\mathcal{R}_m$ uniformly over explicit narrow two-dimensional boxes centered at $(a/M, \Lambda M^2) = (1/2, 3/50)$, covering $7$ positive-$m$ branches and, by an exact conjugation symmetry, $7$ negative-$m$ branches ($14$ branches total). We also prove an analytic quadratic lower bound on the angular eigenvalue separation for large $\ell$. Unconditional mode stability across all $(\ell, m)$ and across the full subextremal range remains open.
2. **Certified 1D spin interval and 2D open rectangles for $\beta_{\mathrm{grav}} < 1/2$ and $W_{\mathrm{CH}} \neq 0$.** Using QR-reframed first-order Taylor models on the exact $s = -2$ symmetric radial equation, we certify a continuous branch $(\omega(a), \lambda(a))$ of $m = 2$ gravitational quasinormal modes (unique within the union of the moving Newton-Kantorovich certification tubes starting at $a/M = 0.05148640814$, without certifying a connected branch bridge down to $a = 0$) across $a/M \in [0.05148640814,\, 0.6264235692]$ at $\Lambda M^2 = 3/50$, with $\beta_{\mathrm{grav}}(a) < 0.03472613 \ll 1/2$ and $|W_{\mathrm{CH}}(a)| > 0.0191665$ everywhere. A two-dimensional Chebyshev-Hermite extension certifies the same inequalities across two thin open Cartesian rectangles in $(a/M, \Lambda M^2)$ around $a/M \approx 0.26$ and $a/M \approx 0.50$. The certified region does not approach extremality.
3. **Complete analytic proof of generic smooth-data $H^1_{\mathrm{loc}}$ blow-up for linearized vacuum Einstein perturbations.** Starting from any black hole certified in Theorem \ref{thm:scc1d} or Theorem \ref{thm:scc2d}, we construct an explicit compact spacelike Cauchy surface $\Sigma_0$, cut off the certified mode outside a controlled causal region, reconstruct an exact smooth real compactly supported solution $h_0$ of the linearized vacuum Einstein equations via covariant Hertz-potential operators, and prove that its gauge-invariant extreme Weyl scalar $\Psi_0[h_0]$ blows up in $H^{-1}_{\mathrm{loc}}$ near every point of the controlled Cauchy horizon segment $\mathcal{CH}_0$. This rules out any $H^1_{\mathrm{loc}}$ extension in any gauge, survives addition of arbitrary linearized diffeomorphisms and stationary Kerr-de Sitter variations $\mathrm{span}\{\partial_M g, \partial_a g, \partial_\Lambda g\}$, and upgrades via Baire category and Haar nullness to a dense $G_\delta$ and Haar-conull set of smooth real constraint-satisfying Cauchy data. Full nonlinear gravitational strong cosmic censorship remains open.

We now state the four main theorems precisely.

## Statements of the main theorems {#sec.statements}

To state Theorem \ref{thm:modes} without IEEE-754 rounding ambiguity at decimal endpoints, Table 1 lists the three nested two-dimensional parameter boxes centered at $(a/M, \Lambda M^2) = (1/2, 3/50)$ by their exact IEEE-754 binary64 hexadecimal intervals (together with rounded decimal widths).

| Box | Binary64 $a/M$ interval (approx. width) | Binary64 $\Lambda M^2$ interval (approx. width) |
|-----|-----------------------------------------|-------------------------------------------------|
| $\mathcal{B}_1$ | `0x1.ffffff543388fp-2` to `0x1.00000055e63b9p-1` ($[0.49999999, 0.50000001]$, $2 \times 10^{-8}$) | `0x1.eb851da5712d0p-5` to `0x1.eb851fcb32aa0p-5` ($[0.059999998, 0.060000002]$, $4 \times 10^{-9}$) |
| $\mathcal{B}_2$ | `0x1.fffffff768fa1p-2` to `0x1.000000044b830p-1` ($[0.4999999995, 0.5000000005]$, $10^{-9}$) | `0x1.eb851eaa937bap-5` to `0x1.eb851ec6105b7p-5` ($[0.0599999999, 0.0600000001]$, $2 \times 10^{-10}$) |
| $\mathcal{B}_3$ | `0x1.fffffffe48320p-2` to `0x1.00000000dbe70p-1` ($[0.4999999999, 0.5000000001]$, $2 \times 10^{-10}$) | `0x1.eb851eb5923b9p-5` to `0x1.eb851ebb119b8p-5` ($[0.05999999998, 0.06000000002]$, $4 \times 10^{-11}$) |

: Exact IEEE-754 binary64 closed boxes $\mathcal{B}_1, \mathcal{B}_2, \mathcal{B}_3$ around $(1/2, 3/50)$ for Theorem \ref{thm:modes}.

All interval enclosures in Theorem \ref{thm:modes} are certified uniformly over the closed binary64 boxes $\mathcal{B}_k$, and hence over their two-dimensional open interiors $\mathrm{int}(\mathcal{B}_k)$.

```{=latex}
\begin{theorem}[spin-2 mode stability on 2D boxes for fourteen branches]\label{thm:modes}
```
Fix $M = 1$ and spin $s = -2$ (the gravitational Teukolsky master equation, $\mu = 1$ in [CT, eq. (3.8)]). For $(a/M, \Lambda M^2) \in \mathcal{B}_1$ and $(m, \ell) \in \{(1, 2), (2, 2), (1, 3), (2, 3)\}$, for $(a/M, \Lambda M^2) \in \mathcal{B}_2$ and $(m, \ell) \in \{(3, 3), (4, 4)\}$, and for $(a/M, \Lambda M^2) \in \mathcal{B}_3$ and $(m, \ell) = (5, 5)$:

1. For every $\omega$ in the closed rectangle $\mathcal{R}_m = [-R_m, R_m] \times [0, R_m]$ (where $R_m > \sup_{\mathcal{B}_k} |m|\,\omega_*$, so $\mathcal{R}_m$ contains both the open half-disk $\{|\omega| < |m|\,\omega_*,\, \mathrm{Im}\,\omega > 0\}$ and the real superradiant interval $\omega/m \in (\omega_{\min}, \omega_*)$ of [CT, Theorem 2]), the angular Wronskian $A(\omega, \lambda)$ has a unique simple zero $\lambda_{m,\ell}(\omega)$ inside the certified square of half-width $2$ centered at the dyadic ($1/1024$) Newton seed near $\ell(\ell + 1) - 4$ (with $\ell(\ell + 1) - 4$ lying inside each certified square, as recorded in the archived certified outputs). (At $a = 0$ the spherical eigenvalues $\ell(\ell+1) - 4$ have adjacent gap at least $6$ for $\ell \ge 2$, while $|a\omega| \le \sqrt{2}\,a R_m \le 0.221 \ll 6$ on all three parameter boxes.)
2. The coupled radial-angular Wronskian $\omega \mapsto F(\omega, \lambda_{m,\ell}(\omega))$ (after analytic removal of the cosmological Frobenius poles at $\delta_c \in \{1, 2\}$) never vanishes on $\partial\mathcal{R}_m$ and has exact winding number $W = 0$ around $\partial\mathcal{R}_m$ uniformly across $\mathcal{B}_k$.
3. By the exact conjugation symmetry $(\omega, m, \lambda, z) \mapsto (-\bar{\omega}, -m, \bar{\lambda}, -z)$ (Proposition \ref{prop:conj}), the same exclusion holds for all $7$ reflected branches $(-m, \ell)$ on the corresponding boxes, giving $14$ certified branches on the common two-dimensional open neighborhood $\mathrm{int}(\mathcal{B}_3)$. Combining this with [CT, Theorem 2], none of these $14$ branches admits a spin $s = -2$ Teukolsky mode solution in $\mathrm{Im}\,\omega \ge 0$ (outside the separate $\omega = 0$ stationary/gauge Einstein classification sector).
```{=latex}
\end{theorem}
```

<!-- statement
id: thm-modes
label: PROVED
-->

In addition, Proposition \ref{prop:large-ell} establishes an analytic quadratic separation lower bound $\mathrm{Re}\,\lambda_{m,\ell}(\omega) \ge \ell(\ell+1) - 4 - M_R - M_I$ for all sufficiently large $\ell \ge \ell_*(m, a, \Lambda, R_m)$; unconditional all-$(\ell, m)$ mode stability remains open.

```{=latex}
\begin{theorem}[continuous 1D spin interval for gravitational SCC]\label{thm:scc1d}
```
Fix $M = 1$ and $\Lambda M^2 = 3/50$ ($h = 1/50$, $L^2 = 50$). Across the gap-free dyadic event-horizon interval $x = r_+ \in [1.96875,\, 2.216796875]$, tiled by $20$ contiguous segments and $80$ linked Chebyshev patches with all $19$ exact hexadecimal forward endpoint joins satisfying $\mathrm{ratio}_{\mathrm{fwd}} \le 0.7473 < 1$:

1. The horizon-radius-to-spin map $x \mapsto a(x) = \sqrt{2x/(1 - h x^2) - x^2}$ is real-analytic and strictly decreasing, mapping $[1.96875, 2.216796875]$ bijectively onto a continuous spin interval containing
   $$a/M \in [0.05148640814,\, 0.6264235692] .$$
2. There exists a continuous branch $(\omega(a), \lambda(a))$ of spin $s = -2$, $m = 2$ gravitational Teukolsky quasinormal modes across this entire spin interval, unique within the union of the certified moving Newton-Kantorovich patch tubes starting at $a/M = 0.05148640814$ (with no claim of global exclusion outside those tubes and no certified branch bridge down to $a = 0$), satisfying at every real $a/M \in [0.05148640814, 0.6264235692]$:
   $$0 < 0.0001671952177 < \beta_{\mathrm{grav}}(a) := \frac{-\mathrm{Im}\,\omega(a)}{\kappa_-(a)} < 0.03472612782 \ll \frac{1}{2},$$
   $$|W_{\mathrm{CH}}(a)| > 0.01916657295 > 0 ,$$
   where $W_{\mathrm{CH}}(a) := \Delta v_+'(r_{\mathrm{m}}) v_-(r_{\mathrm{m}}) - v_+(r_{\mathrm{m}}) \Delta v_-'(r_{\mathrm{m}})$ is the symmetric-variable radial Wronskian at the interior midpoint $r_{\mathrm{m}} = (r_- + r_+)/2$ between the step-normalized Frobenius branches $v_+$ (ingoing at $r_+$) and $v_-$ (smooth at $r_-$).
```{=latex}
\end{theorem}
```

<!-- statement
id: thm-scc1d
label: PROVED
-->

Figure 1 displays the certified bounds on $\beta_{\mathrm{grav}}(a)$ and $|W_{\mathrm{CH}}(a)|$ across all $80$ patches of Theorem \ref{thm:scc1d}. Note that the interval ends at $a/M = 0.6264235692$, well below the extremal spin for $\Lambda M^2 = 3/50$ (which is near $1.02238$).

![Certified spin $s = -2$, $m = 2$ gravitational quasinormal mode branch across $a/M \in [0.05148640814,\, 0.6264235692]$ at $\Lambda M^2 = 3/50$. (a) Union of certified $\beta_{\mathrm{grav}}(a)$ enclosures across all $80$ linked patches (blue rectangles), staying below $0.03473$ and far below the $H^1_{\mathrm{loc}}$ threshold $\beta_{\mathrm{grav}} = 1/2$ (dashed red line), with inset zoom. (b) Certified lower bounds on the Cauchy-horizon connection Wronskian $|W_{\mathrm{CH}}(a)|$ across the $20$ segments (alternating blue circles and orange squares), bounded below by $0.0191665$ everywhere.](figures/beta_w_scc.png){width=98%}

<!-- audio-description
Two side-by-side plots of the certified m=2 gravitational branch across spin a/M from 0.0515 to 0.6264. Left panel shows the decay-to-surface-gravity ratio beta_grav rising smoothly from 0.000167 to 0.03473, far below the red dashed line at 0.5, with a zoomed inset. Right panel shows the logarithmic plot of the Cauchy-horizon Wronskian lower bound decreasing from above 17 down to the global floor 0.019166.
-->

To demonstrate robustness off the exact slice $\Lambda M^2 = 3/50$, we also certify two thin open Cartesian rectangles in the $(a/M, \Lambda M^2)$ plane.

```{=latex}
\begin{theorem}[two certified 2D open Cartesian rectangles for gravitational SCC]\label{thm:scc2d}
```
Fix $M = 1$, $s = -2$, and $m = 2$. On each of the following two open Cartesian rectangles in $(a/M, \Lambda M^2)$ (each inscribed strictly inside a certified two-dimensional sheared parameter patch), there exists a continuous two-dimensional sheet $(\omega(a, \Lambda), \lambda(a, \Lambda))$ of gravitational Teukolsky quasinormal modes, unique within the certified Newton-Kantorovich patch neighborhood (with no claim of global exclusion outside that tube), satisfying $0 < \beta_{\mathrm{grav}}(a, \Lambda) < 1/2$ and $|W_{\mathrm{CH}}(a, \Lambda)| > 0$ (in the step-normalized symmetric Frobenius basis at $r_{\mathrm{m}}$):

1. On $\mathcal{R}_{0.26} := (0.2444457008,\, 0.2693745076) \times (0.05982971214,\, 0.06019592263)$:
   $$0.003887468839 < \beta_{\mathrm{grav}}(a, \Lambda) < 0.004853076065 < \frac{1}{2}, \qquad |W_{\mathrm{CH}}(a, \Lambda)| > 1.139068669 .$$
2. On $\mathcal{R}_{0.50} := (0.4999051398,\, 0.5006345191) \times (0.05998992942,\, 0.06003570534)$:
   $$0.01923637513 < \beta_{\mathrm{grav}}(a, \Lambda) < 0.01932144533 < \frac{1}{2}, \qquad |W_{\mathrm{CH}}(a, \Lambda)| > 0.09161190654 .$$
```{=latex}
\end{theorem}
```

<!-- statement
id: thm-scc2d
label: PROVED
-->

Figure 2 illustrates the geometric inscription of the two open Cartesian rectangles $\mathcal{R}_{0.26}$ and $\mathcal{R}_{0.50}$ inside their respective sheared parameter patches.

![Certified two-dimensional open Cartesian rectangles $\mathcal{R}_{0.26}$ and $\mathcal{R}_{0.50}$ in $(a/M, \Lambda M^2)$. In each panel, the orange polygon is the image of the certified sheared parameter square $(t, s) \in [-1, 1]^2$, and the blue box is the inscribed Cartesian rectangle obtained by taking the minimax of the boundary spin curves.](figures/rects_2d.png){width=98%}

<!-- audio-description
Two side-by-side panels showing the two certified 2D parameter patches in spin a/M versus cosmological parameter Lambda M^2. Left panel shows the tilted orange parallelogram around a=0.26 containing the blue Cartesian rectangle [0.24445, 0.26937] x [0.059830, 0.060196]. Right panel shows the narrower orange patch around a=0.50 containing the blue Cartesian rectangle [0.499905, 0.500635] x [0.059990, 0.060036]. Both straddle the dashed horizontal line Lambda M^2 = 3/50.
-->

Our final theorem upgrades the single certified $m = 2$ gravitational mode of Theorems \ref{thm:scc1d} and \ref{thm:scc2d} into generic smooth-data $H^1_{\mathrm{loc}}$ blow-up for the linearized vacuum Einstein equations. The compact acausal Cauchy surface $\Sigma_0$ and the controlled Cauchy-horizon segment $\mathcal{CH}_0 \subset \mathcal{CH}_R^+ \cap \partial D^+(\Sigma_0)$ are constructed in Section \ref{sec.blowup}.

```{=latex}
\begin{theorem}[generic smooth-data linearized gravitational blow-up]\label{thm:generic}
```
Let $(a/M, \Lambda M^2)$ be any Kerr-de Sitter black hole certified by Theorem \ref{thm:scc1d} or Theorem \ref{thm:scc2d}, and let $\mathcal{X}_{\mathrm{Ein}}(\Sigma_0)$ be the real Fréchet space of smooth, real, constraint-satisfying linearized vacuum Einstein Cauchy data on $\Sigma_0$, evolved in harmonic/DeTurck gauge on $\mathcal{D} := \mathrm{int}\,D^+(\Sigma_0)$. Then:

1. (**Explicit smooth compactly supported blow-up datum.**) There exists a smooth, real, compactly supported, constraint-satisfying datum $f_0 \in \mathcal{X}_{\mathrm{Ein}}(\Sigma_0)$ whose harmonic-gauge evolution $h_{f_0}$ has gauge-invariant extreme Weyl scalar $\Psi_0[h_{f_0}]$ satisfying $\|\Psi_0[h_{f_0}]\|_{H^{-1}(U_{\mathrm{int}})} = +\infty$ on $U_{\mathrm{int}} = U \cap \{r > r_-\}$ for every neighborhood $U$ of every point $p \in \mathcal{CH}_0$. In particular, $h_{f_0}$ admits no $H^1_{\mathrm{loc}}(U)$ extension across $p$ in any gauge.
2. (**Non-cancellation by pure-gauge and Kerr-de Sitter modes.**) For every linearized diffeomorphism $\mathcal{L}_\xi g$ and every stationary linearized Kerr-de Sitter parameter variation $h_{\mathrm{KdS}} \in \mathrm{span}\{\partial_M g, \partial_a g, \partial_\Lambda g\}$, one has $\|\Psi_0[h_{f_0} + \mathcal{L}_\xi g + h_{\mathrm{KdS}}]\|_{H^{-1}(U_{\mathrm{int}})} = +\infty$.
3. (**Genericity.**) The set $\mathcal{G} \subset \mathcal{X}_{\mathrm{Ein}}(\Sigma_0)$ of Cauchy data whose linearized vacuum Einstein evolution $h_f$ satisfies $\|\Psi_0[h_f]\|_{H^{-1}(U_{\mathrm{int}})} = +\infty$ (and therefore fails to extend in $H^1_{\mathrm{loc}}$ across $p$ in any gauge) for every $p \in \mathcal{CH}_0$ is a dense $G_\delta$ and Haar-conull subset of $\mathcal{X}_{\mathrm{Ein}}(\Sigma_0)$. The same holds on any larger smooth spacelike Cauchy surface $\Sigma \supset \Sigma_0$ whenever restriction $\mathcal{X}_{\mathrm{Ein}}(\Sigma) \to \mathcal{X}_{\mathrm{Ein}}(\Sigma_0)$ admits a continuous linear right inverse (in particular, in the unconstrained Hertz-potential Fréchet space on any $\Sigma \supset \Sigma_0$ by Seeley's extension theorem [S]).
```{=latex}
\end{theorem}
```

<!-- statement
id: thm-generic
label: PROVED
-->

**Related work.** Dafermos and Shlapentokh-Rothman [DSR] proved generic Cauchy-horizon energy blow-up on cosmological black holes for *rough* initial data of finite energy, whereas Theorem \ref{thm:generic} treats *smooth* initial data. Dias, Eperon, Reall and Santos [DERS] formulated the $\beta_{\mathrm{grav}} < 1/2$ criterion for Kerr-de Sitter gravitational perturbations and provided numerical and geometric-optics evidence assuming the singular Cauchy-horizon coefficient does not vanish; Theorems \ref{thm:scc1d} and \ref{thm:scc2d} certify both $\beta_{\mathrm{grav}} < 1/2$ and $|W_{\mathrm{CH}}| > 0$ rigorously on explicit 1D and 2D sets, while Dias, Reall and Santos [DRS] compared smooth and rough initial data in the charged setting. On the mode-stability side, Dyatlov [D1, D2] and Vasy [V] developed microlocal resonance theory for slowly rotating Kerr-de Sitter black holes, Casals and Teixeira da Costa [CT] established Theorem 2 partial mode stability for general spin $s$, Hintz [H] proved gravitational mode stability away from extremality in a microlocal framework, Hintz [H2] proved scalar Klein-Gordon mode stability on the full subextremal range, and Hintz and Vasy [HV] proved nonlinear exterior stability for slowly rotating Kerr-de Sitter black holes. Covariant Hertz-potential metric reconstruction on vacuum Petrov type D spacetimes with cosmological constant builds on Wald [Wa], Aksteiner, Andersson and Bäckdahl [AAB, AABKW], Araneda [Ar], and Green, Hollands and Zimmerman [GHZ]. On 24 December 2026 we searched arXiv, OpenAlex, Crossref, Zenodo, GitHub, and public Lean Zulip channels and found no prior proof of Theorem \ref{thm:modes}, Theorem \ref{thm:scc1d}, Theorem \ref{thm:scc2d}, or Theorem \ref{thm:generic} (coverage of the search is recorded in the accompanying archive; Google Scholar, MathSciNet, and zbMATH were not searched).

# Exact Teukolsky equations, symmetries, and angular separation {#sec.teukolsky}

Throughout, we fix units $M = 1$ and set $h = \Lambda/3 = 1/L^2$, $\alpha = a^2 h$, and $\Xi = 1 + \alpha$.

## Horizon geometry and monotonicity of $a(x)$ {#sec.horizons}

The Kerr-de Sitter horizon polynomial is
$$\Delta(r) = (r^2 + a^2)(1 - h r^2) - 2r = -h(r - r_3)(r - r_-)(r - r_+)(r - r_c),$$
with subextremal root ordering $r_3 < 0 < r_- < r_+ < r_c$. By [CT, eq. (3.10)], the surface gravity $\kappa_j$ and horizon angular velocity $\Omega_j$ at each horizon $r_j \in \{r_-, r_+, r_c\}$ are
$$\kappa_j = \frac{|\Delta'(r_j)|}{2\Xi(r_j^2 + a^2)}, \qquad \Omega_j = \frac{a}{r_j^2 + a^2}.$$
At fixed $h = 1/50$ ($\Lambda M^2 = 3/50$), parameterizing subextremal black holes by the event-horizon radius $x = r_+$ gives the exact rational formula
$$a^2(x) = \frac{2x}{1 - h x^2} - x^2, \qquad \frac{d(a^2)}{dx} = \frac{2(1 + h x^2)}{(1 - h x^2)^2} - 2x.$$
On the entire interval $x \in [1.96875, 2.216796875]$ of Theorem \ref{thm:scc1d} with $h = 1/50$, we have $h x^2 \le (1/50)(2.216796875)^2 < 0.0983 < 0.1$, so $1 + h x^2 < 1.1$ and $1 - h x^2 > 0.9$, giving
$$\frac{2(1 + h x^2)}{(1 - h x^2)^2} < \frac{2.2}{0.81} < 2.72 < 3.9375 \le 2x \implies \frac{d(a^2)}{dx} < -1.21 < 0.$$
Hence $x \mapsto a(x)$ is real-analytic and strictly decreasing on $[1.96875, 2.216796875]$, mapping the gap-free dyadic $x$-tiling bijectively onto a continuous spin interval containing $[0.05148640814, 0.6264235692]$. (Printed per-segment $a$-endpoints exhibit $\sim 10^{-9}$ gaps solely from conservative inward rounding, whereas the shared $x$-endpoints match bit-for-bit in hexadecimal.)

## Angular and radial Teukolsky equations {#sec.ode}

Following Teukolsky [Te] and Casals and Teixeira da Costa [CT, Section 3, with $\mu = 1$ for $s = \pm 2$ as stated under eq. (3.4)], write $z = \cos\theta$, $\nu = a\omega$, $P(z) = (1 - z^2)(1 + \alpha z^2)$, and $J(z) = \Xi m + s z(\Xi - 2\alpha(1 - z^2))$. The spin-weighted spheroidal angular ODE is $(P S')' + \frac{Q(z)}{P(z)} S = 0$, where
$$Q(z) = \bigl(\lambda - 2\alpha(1 + 2s^2)z^2\bigr)P(z) + (1 - z^2)z^2\bigl(-2\alpha\Xi^2 m \nu + \Xi^3 \nu^2\bigr) - 2 s \nu \Xi^2 z (1 - z^2) - J(z)^2.$$
At the poles $z = \pm 1$, regularity requires Frobenius exponents $\rho_{\pm 1}(m, s) = |m \pm s|/2$.

The radial Teukolsky ODE ([CT, eq. (3.8)], $\mu = 1$) is
$$\Delta \alpha'' + (s + 1)\Delta' \alpha' + \left[\frac{K^2 - i s K \Delta'}{\Delta} + V_0\right]\alpha = 0,$$
with $K(r) = \Xi\bigl(\omega(r^2 + a^2) - a m\bigr)$ and
$$V_0(r) = 4 i s \omega \Xi r - 2h(1 + 3s + 2s^2) r^2 + s(1 - \alpha) - \lambda + 2\Xi^2 a m \omega - a^2 \Xi^2 \omega^2.$$
For $s = -2$, the substitution $v(r) := \Delta(r)^{-1}\alpha^{[-2]}(r)$ (verified symbolically in the companion verification script) cancels the first-derivative term $(s+1)\Delta'\alpha' = -\Delta'\alpha'$ identically and puts the radial ODE into self-adjoint Sturm-Liouville form with zero friction:
$$\Delta(\Delta v')' + \tilde{G}(r) v = 0, \qquad \tilde{G}(r) := K^2 - i s K \Delta' + \Delta V_0 + \Delta \Delta'' - (\Delta')^2.$$

## Negative-$m$ conjugation symmetry {#sec.conj}

```{=latex}
\begin{proposition}[conjugation symmetry]\label{prop:conj}
```
For any subextremal Kerr-de Sitter parameters $(a, \Lambda)$ and any $s \in \mathbb{Z}$, the involution $(\omega, m, \lambda, z) \mapsto (-\bar{\omega}, -m, \bar{\lambda}, -z)$ preserves $s$ and $\mathrm{Im}\,\omega \ge 0$, and maps the coupled angular and radial Teukolsky boundary-value problems onto their complex conjugates. In particular, $(\omega, m, \lambda)$ is a mode solution in $\mathrm{Im}\,\omega \ge 0$ if and only if $(-\bar{\omega}, -m, \bar{\lambda})$ is.
```{=latex}
\end{proposition}
```

<!-- statement
id: prop-conj
label: PROVED
-->

```{=latex}
\begin{proof}
```
By direct substitution into the polynomials $Q$ and $G := K^2 - i s K \Delta' + \Delta V_0$ (verified symbolically in the companion verification script), replacing $(\omega, m, \lambda, z)$ by $(-\bar{\omega}, -m, \bar{\lambda}, -z)$ maps $J(-z; -m) = \Xi(-m) - s z(\Xi - 2\alpha(1-z^2)) = -J(z; m)$ and $K(r; -\bar{\omega}, -m) = -\overline{K(r; \omega, m)}$, hence $Q(-z; -\bar{\omega}, -m, \bar{\lambda}) = \overline{Q(z; \omega, m, \lambda)}$ and $G(r; -\bar{\omega}, -m, \bar{\lambda}) = \overline{G(r; \omega, m, \lambda)}$. At the angular poles, $\rho_{+1}(-m, s) = |-m + s|/2 = |m - s|/2 = \rho_{-1}(m, s)$ and $\rho_{-1}(-m, s) = \rho_{+1}(m, s)$, so the pole-regular solutions satisfy $S_{\pm}(z; -\bar{\omega}, -m, \bar{\lambda}) = \overline{S_{\mp}(-z; \omega, m, \lambda)}$ and the angular Wronskian satisfies $A(-\bar{\omega}, -m, \bar{\lambda}) = \overline{A(\omega, m, \lambda)}$. At the horizons $r_+$ and $r_c$, $-i K_j(-\bar{\omega}, -m)/\Delta'_j = \overline{-i K_j(\omega, m)/\Delta'_j}$ and $+i K_j(-\bar{\omega}, -m)/\Delta'_j = \overline{+i K_j(\omega, m)/\Delta'_j}$, preserving the ingoing and outgoing Frobenius branches and the renormalization factor $(1 - \delta_c)(2 - \delta_c)$. Therefore $F(-\bar{\omega}, -m, \bar{\lambda}) = \overline{F(\omega, m, \lambda)}$, proving the equivalence.
```{=latex}
\end{proof}
```

## Casals-Teixeira da Costa unexcluded window and Frobenius resonances {#sec.window}

By [CT, Theorem 2], at fixed subextremal $(a, \Lambda)$ and $m \neq 0$, spin-$s$ Teukolsky mode solutions in $\mathrm{Im}\,\omega \ge 0$ are excluded outside the union of the open upper half-disk $\{|\omega| < |m|\,\omega_*,\, \mathrm{Im}\,\omega > 0\}$ and the open real superradiant interval $\omega/m \in (\omega_{\min}, \omega_*)$, where
$$\omega_{\min} = \frac{2a}{L^2 \Xi - (r_- + r_+)^2}, \qquad \omega_* = \frac{2a}{L^2 \Xi - (r_- + r_c)^2}.$$
At $(a, \Lambda) = (1/2, 3/50)$, $\omega_{\min} \approx 0.02202044$ and $\omega_* \approx 0.06220310$. In Theorem \ref{thm:modes}, the 2D-box winding certifier computes an interval enclosure of $|m|\,\omega_*$ over the parameter box $\mathcal{B}_k$ and sets $R_m$ to the next dyadic multiple of $1/1024$ strictly above its upper bound, so $\mathcal{R}_m = [-R_m, R_m] \times [0, R_m]$ is a certified superset of both unexcluded sets.

At the cosmological horizon $r_c$ for $s = -2$, the Frobenius exponent difference is $\delta_c = 2 - \frac{\mathrm{Im}\,\omega}{\kappa_c} + i\frac{\mathrm{Re}\,\omega - m\Omega_c}{\kappa_c}$. Its nonpositive-step integer resonances $\delta_c \in \{2, 1, 0\}$ in $\mathrm{Im}\,\omega \ge 0$ occur at $\omega = m\Omega_c + i(2 - \delta_c)\kappa_c$. At $(1/2, 3/50)$ ($\Omega_c \approx 0.015209$, $\kappa_c \approx 0.083864$), Table 2 classifies their positions relative to $\mathcal{R}_m$.

| $m$ | $\sup |m|\omega_*$ | $R_m$ | $\delta_c = 2$ | $\delta_c = 1$ | $\delta_c = 0$ |
|---:|---------:|-------------:|--------------|-------------------|-------------------|
| $1$ | $0.062203$ | $0.0634765625$ | Boundary, renormalized | Outside ($|\omega| > R_1$) | Outside ($2\kappa_c > R_1$) |
| $2$ | $0.124406$ | $0.1259765625$ | Boundary, renormalized | Inside, renormalized, $W=0$ | Outside ($2\kappa_c > R_2$) |
| $3$ | $0.186609$ | $0.1884765625$ | Boundary, renormalized | Inside, renormalized, $W=0$ | Inside, $|\omega| \approx 0.1738$, $W=0$ |
| $4$ | $0.248812$ | $0.2500000000$ | Boundary, renormalized | Inside, renormalized, $W=0$ | Inside, $|\omega| \approx 0.1784$, $W=0$ |
| $5$ | $0.311015$ | $0.3125000000$ | Boundary, renormalized | Inside, renormalized, $W=0$ | Inside, $|\omega| \approx 0.1841$, $W=0$ |

: Classification of integer cosmological-horizon exponent differences $\delta_c \in \{0, 1, 2\}$ ($\omega = m\Omega_c + i(2-\delta_c)\kappa_c$) relative to the certified frequency rectangles $\mathcal{R}_m$ around $(a/M, \Lambda M^2) = (1/2, 3/50)$.

At $\delta_c \in \{1, 2\}$, multiplying the cosmological Frobenius series by the quadratic renormalization factor $(1 - \delta_c)(2 - \delta_c)$ removes both simple poles analytically and returns a nonzero scalar multiple of the holomorphic higher-exponent solution; at $\delta_c = 0$, the Frobenius denominator $n(n - \delta_c) = n^2 \ge 1$ has no pole and this factor equals $2 \neq 0$. Figure 3 illustrates the $m = 2$ contour geometry and all five certified boxes $\mathcal{R}_1, \dots, \mathcal{R}_5$.

![Mode-stability frequency geometry at $(a/M, \Lambda M^2) = (1/2, 3/50)$. (a) For $m = 2$, the certified winding rectangle $\mathcal{R}_2$ (blue, $W = 0$) strictly encloses the Casals-Teixeira da Costa open upper half-disk (dashed orange) and real superradiant interval (thick red), with $\delta_c = 2$ on the real boundary and $\delta_c = 1$ in the interior handled analytically by quadratic Frobenius renormalization. (b) Nested certified rectangles $\mathcal{R}_1, \dots, \mathcal{R}_5$ in the upper half-plane ($W = 0$), contrasted with the 50-digit fundamental damped QNM frequencies ($\ell = \max(m, 2)$, stars in $\mathrm{Im}\,\omega < 0$ from the multiprecision cross-check).](figures/mode_stability_contour.png){width=91%}

<!-- audio-description
Two side-by-side frequency-plane plots. Left panel shows the m=2 blue rectangle enclosing the orange dashed Casals-TdC half-disk and red superradiant real interval, marking delta_c=2 on the real axis, delta_c=1 inside, and delta_c=0 outside above. Right panel shows all five nested UHP boxes m=1 to 5 with W=0 alongside five stars in the lower half-plane for the damped fundamental QNMs.
-->

In particular, every non-positive integer resonance inside the box is handled analytically before winding integration, leaving higher-$\ell$ branches to be separated by the angular estimate below.

## Analytic large-$\ell$ angular separation lower bound {#sec.large-ell}

```{=latex}
\begin{proposition}[quadratic large-$\ell$ angular separation lower bound]\label{prop:large-ell}
```
Fix subextremal $(a, \Lambda)$ with $\alpha = a^2\Lambda/3 > 0$, spin $s = -2$, azimuthal index $m \in \mathbb{Z}$, and frequency rectangle $\mathcal{R}_m$. Decompose the angular operator as $\mathcal{A}(\omega) = \mathcal{L}_{m,s}^{(0)} + \mathcal{R}_\alpha^+ + W_{\mathrm{rem}}(\cdot; \omega)$ on $L^2([-1, 1])$, where:

- $\mathcal{L}_{m,s}^{(0)} S := -((1 - z^2) S')' + \frac{(m + s z)^2}{1 - z^2} S$ is the self-adjoint spin-weighted spherical harmonic operator with exact eigenvalues $\ell(\ell + 1) - s^2$ ($\ell \ge \max(|m|, |s|)$);
- $\mathcal{R}_\alpha^+ S := -(\alpha z^2(1 - z^2) S')' + \left[\frac{\alpha(1 + \alpha)(m + s z)^2}{(1 - z^2)(1 + \alpha z^2)} + 2\alpha(1 + 2s^2) z^2\right] S \ge 0$ is symmetric and positive semidefinite;
- $W_{\mathrm{rem}}(z; \omega)$ is the uniformly bounded remainder on $z \in [-1, 1]$ given by
$$\begin{aligned}
W_{\mathrm{rem}}(z; \omega) &:= \frac{\alpha\bigl[(m + s z)^2 - 4(1 + \alpha) s z (m + s z) + 4\alpha s^2 z^2 (1 - z^2)\bigr]}{1 + \alpha z^2} \\
&\qquad + \frac{-z^2(-2\alpha\Xi^2 m \nu + \Xi^3 \nu^2) + 2 s \nu \Xi^2 z}{1 + \alpha z^2}.
\end{aligned}$$

Put $M_R := \sup_{z \in [-1, 1],\, \omega \in \mathcal{R}_m} |\mathrm{Re}\,W_{\mathrm{rem}}(z; \omega)|$ and $M_I := \sup_{z \in [-1, 1],\, \omega \in \mathcal{R}_m} |\mathrm{Im}\,W_{\mathrm{rem}}(z; \omega)|$. Then every eigenvalue $\lambda$ of $\mathcal{A}(\omega)$ lies in $\bigcup_{j \ge \ell_0} \overline{D}(\lambda_j^R(\omega), M_I)$, where $\lambda_{\ell_0}^R(\omega) \le \lambda_{\ell_0 + 1}^R(\omega) \le \cdots$ are the ordered eigenvalues of the self-adjoint real part $\mathcal{A}_R(\omega) := \mathcal{L}_{m,s}^{(0)} + \mathcal{R}_\alpha^+ + \mathrm{Re}\,W_{\mathrm{rem}}(\cdot; \omega)$ ($\ell_0 := \max(|m|, 2)$). Moreover, there exists an explicit threshold $\ell_*(m, a, \Lambda, R_m)$ such that for every $\ell \ge \ell_*$ and $\omega \in \mathcal{R}_m$, the real gaps satisfy $\lambda_\ell^R(\omega) - \lambda_{\ell - 1}^R(\omega) > 2 M_I$ and $\lambda_{\ell + 1}^R(\omega) - \lambda_\ell^R(\omega) > 2 M_I$, so $\mathcal{A}(\omega)$ has a unique simple eigenvalue $\lambda_{m,\ell}(\omega)$ in the isolated disc $\overline{D}(\lambda_\ell^R(\omega), M_I)$, satisfying $|\mathrm{Im}\,\lambda_{m,\ell}(\omega)| \le M_I$ and
$$\mathrm{Re}\,\lambda_{m,\ell}(\omega) \ge \ell(\ell + 1) - 4 - M_R - M_I.$$
```{=latex}
\end{proposition}
```

<!-- statement
id: prop-large-ell
label: PROVED
-->

```{=latex}
\begin{proof}
```
The exact rational identity
$$\begin{aligned}
\frac{J(z)^2}{(1 - z^2)(1 + \alpha z^2)} - \frac{(m + s z)^2}{1 - z^2}
&= \frac{\alpha(1 + \alpha)(m + s z)^2}{(1 - z^2)(1 + \alpha z^2)} \\
&\qquad + \frac{\alpha}{1 + \alpha z^2}\bigl[(m+sz)^2 - 4(1+\alpha)sz(m+sz) \\
&\qquad\qquad + 4\alpha s^2 z^2(1-z^2)\bigr]
\end{aligned}$$
is verified symbolically in the companion verification script. Integrating by parts on $(-1, 1)$ gives $\langle \mathcal{R}_\alpha^+ S, S \rangle \ge 0$, so $\mathcal{A}_R(\omega) \ge \mathcal{L}_{m,s}^{(0)} - M_R$ in the quadratic-form sense. By Courant-Fischer min-max, $\lambda_\ell^R(\omega) \ge \ell(\ell + 1) - 4 - M_R$ for all $\ell \ge \ell_0$. Since $\|i\,\mathrm{Im}\,W_{\mathrm{rem}}\| \le M_I$ on $L^2([-1,1])$ and $\mathcal{A}_R(\omega)$ is self-adjoint, $(\mathcal{A}_R(\omega) + i\varepsilon\,\mathrm{Im}\,W_{\mathrm{rem}} - \lambda)$ is invertible whenever $\mathrm{dist}(\lambda, \sigma(\mathcal{A}_R(\omega))) > M_I$ and $\varepsilon \in [0, 1]$, placing every eigenvalue of $\mathcal{A}(\omega)$ in $\bigcup_{j \ge \ell_0} \overline{D}(\lambda_j^R(\omega), M_I)$.

To prove the real spectral gap $\lambda_{j + 1}^R(\omega) - \lambda_j^R(\omega) > 2 M_I$ for large $j$, apply the unitary Liouville transformation $s(z) = \int_{-1}^z (P(\zeta))^{-1/2}\,d\zeta \in (0, L_\alpha)$ ($P(z) = (1 - z^2)(1 + \alpha z^2)$, $L_\alpha \in (\pi/\sqrt{1+\alpha}, \pi)$) and $\psi(s) = P(z)^{1/4} S(z)$. Since $1 + z = \frac{1+\alpha}{2} s_-^2 (1 + O(s_-^2))$ at $z = -1$ ($s_- = s$) and $1 - z = \frac{1+\alpha}{2} s_+^2 (1 + O(s_+^2))$ at $z = +1$ ($s_+ = L_\alpha - s$), the singular residues of $\frac{(1+\alpha)(m - 2z)^2}{1 - z^2}$ (giving $(m + 2)^2$ at $z = -1$ and $(m - 2)^2$ at $z = +1$ for $s = -2$) and $-\frac{1}{16} P_z^2 / P$ combine into exact Bessel-type endpoints, putting $\mathcal{A}_R(\omega)$ in unitarily equivalent Sturm-Liouville form $H_R(\omega) = -\partial_s^2 + U_R(s; \omega)$ on $L^2(0, L_\alpha)$ with
$$U_R(s; \omega) = \frac{\nu_-^2 - 1/4}{s^2} + \frac{\nu_+^2 - 1/4}{(L_\alpha - s)^2} + \tilde{U}_R(s; \omega), \qquad \nu_- := |m + 2|,\quad \nu_+ := |m - 2| \in \mathbb{Z}_{\ge 0},$$
where $|\tilde{U}_R(s; \omega)| \le M_U$ uniformly for $s \in (0, L_\alpha)$ and $\omega \in \mathcal{R}_m$, and the Friedrichs domain selects $\psi(s) \sim c_\pm s_\pm^{\nu_\pm + 1/2}$ as $s_\pm \to 0^+$. Let $\delta := L_\alpha / 4$, write $U_R = (\nu_-^2 - 1/4)s^{-2} + \hat{U}_-$ on $(0, \delta]$ with $m_- < \hat{U}_- < M_-$ (and similarly $m_+ < \hat{U}_+ < M_+$ on $[L_\alpha - \delta, L_\alpha)$), and let $|U_R| \le M_{\mathrm{mid}}$ on $[\delta, L_\alpha - \delta]$.

Fix $j \ge \ell_0$ large enough that
$$\lambda_1 := \lambda_j^R(\omega) > \max\bigl(1,\, 2 M_- + 2,\, 2 M_+ + 2,\, \delta^{-2} + M_-,\, \delta^{-2} + M_+,\, 2 M_I + 1 - m_-,\, 2 M_I + 1 - m_+\bigr),$$
let $\lambda_2 := \lambda_{j + 1}^R(\omega)$ and $k_* := \sqrt{\lambda_1}$, and assume $\lambda_2 - \lambda_1 \le 2 M_I + 1$ (otherwise the gap already exceeds $2 M_I$). Let $\alpha_\lambda(s)$ be the continuous $k_*$-scaled Prüfer angle $\tan\alpha_\lambda(s) = k_* \psi_\lambda(s) / \psi_\lambda'(s)$ with $\alpha_\lambda(0^+) = 0$, so $\alpha_{\lambda_1}(L_\alpha) = (j - \ell_0 + 1)\pi$ and $\alpha_{\lambda_2}(L_\alpha) = (j - \ell_0 + 2)\pi$. On $(0, \delta]$, Sturm comparison against the exact Bessel solutions $\phi_\kappa(s) = \sqrt{s}\,J_{\nu_-}(\kappa s)$ at $\kappa_1 = \sqrt{\lambda_1 - M_-}$ and $\kappa_2 = \sqrt{\lambda_2 - m_-}$ gives $\alpha_{\lambda_2}(\delta) - \alpha_{\lambda_1}(\delta) \le \alpha_{\mathrm{Bes}}(\kappa_2; \delta) - \alpha_{\mathrm{Bes}}(\kappa_1; \delta)$. For every $\kappa \in [\kappa_1, \kappa_2]$, the threshold on $\lambda_1$ guarantees $\kappa^2 \ge \lambda_1 - M_- > \max(\delta^{-2}, \lambda_1/2)$ and $\kappa^2 \le \lambda_1 + 2 M_I + 1 - m_- < 2\lambda_1$, so both frequency ratios satisfy $k_*/\kappa < \sqrt{2} < 2$ and $\kappa/k_* < \sqrt{2} < 2$. Differentiating $-\phi_\kappa'' + ((\nu_-^2 - 1/4)s^{-2} - \kappa^2)\phi_\kappa = 0$ in $\kappa$, integrating by parts on $(0, \delta]$, and applying Lommel's integral $2\kappa^2 \int_0^\delta \phi_\kappa^2\,ds = \delta[(\phi_\kappa'(\delta) - \frac{1}{2\delta}\phi_\kappa(\delta))^2 + (\kappa^2 - \frac{\nu_-^2}{\delta^2})\phi_\kappa(\delta)^2]$ yields (since $2\delta = L_\alpha/2$)
$$\frac{\partial \alpha_{\mathrm{Bes}}(\kappa; \delta)}{\partial \kappa} = \frac{2\kappa k_* \int_0^\delta \phi_\kappa^2\,ds}{(\phi_\kappa'(\delta))^2 + k_*^2 \phi_\kappa(\delta)^2} \le 2\delta \max\!\left(\frac{k_*}{\kappa}, \frac{\kappa}{k_*}\right) \le L_\alpha,$$
so $\alpha_{\lambda_2}(\delta) - \alpha_{\lambda_1}(\delta) \le L_\alpha(\kappa_2 - \kappa_1) \le L_\alpha(2 M_I + 1 + M_- - m_-)/(2\sqrt{\lambda_1 - M_-})$. By the same threshold at the right endpoint (with $\nu_+ = |m - 2|$, $m_+$, $M_+$), the same bound holds for the backward angle increment $\tilde{\alpha}_{\lambda_2}(\delta) - \tilde{\alpha}_{\lambda_1}(\delta)$ at $L_\alpha$. On $[\delta, L_\alpha - \delta]$, subtracting $\alpha'_\lambda = k_* + (\lambda - k_*^2 - U_R)k_*^{-1}\sin^2\alpha_\lambda$ for $\lambda_1, \lambda_2$ gives $(\alpha_{\lambda_2} - \alpha_{\lambda_1})' \le (\lambda_2 - \lambda_1)k_*^{-1} + M_{\mathrm{mid}} k_*^{-1}(\alpha_{\lambda_2} - \alpha_{\lambda_1})$, and Gronwall yields
$$\pi = \bigl(\alpha_{\lambda_2}(L_\alpha - \delta) - \alpha_{\lambda_1}(L_\alpha - \delta)\bigr) + \bigl(\tilde{\alpha}_{\lambda_2}(\delta) - \tilde{\alpha}_{\lambda_1}(\delta)\bigr) \le \frac{C_*(m, a, \Lambda, R_m)}{\sqrt{\lambda_1 - \max(M_-, M_+, 0)}},$$
a contradiction once $j(j + 1) - 4 - M_R$ is large enough that both the $\lambda_1$ threshold holds and the right-hand side is strictly less than $\pi$. This defines $j_*(m, a, \Lambda, R_m) \ge \ell_0$ such that $\lambda_{j + 1}^R(\omega) - \lambda_j^R(\omega) > 2 M_I$ for every $j \ge j_*$. Setting $\ell_*(m, a, \Lambda, R_m) := j_*(m, a, \Lambda, R_m) + 1$, every $\ell \ge \ell_*$ has both $j = \ell - 1 \ge j_*$ and $j = \ell \ge j_*$, so both adjacent gaps satisfy $\lambda_\ell^R(\omega) - \lambda_{\ell - 1}^R(\omega) > 2 M_I$ and $\lambda_{\ell + 1}^R(\omega) - \lambda_\ell^R(\omega) > 2 M_I$. Therefore the boundary of the rectangle $\Gamma_\ell := [\frac{1}{2}(\lambda_{\ell-1}^R + \lambda_\ell^R), \frac{1}{2}(\lambda_\ell^R + \lambda_{\ell+1}^R)] \times [-M_I - 1, M_I + 1]$ stays at distance $> M_I$ from $\sigma(\mathcal{A}_R(\omega))$, so the Riesz spectral projection of $\mathcal{A}_R(\omega) + i\varepsilon\,\mathrm{Im}\,W_{\mathrm{rem}}$ along $\Gamma_\ell$ preserves rank $1$ for $\varepsilon \in [0, 1]$, isolating a unique simple eigenvalue $\lambda_{m,\ell}(\omega) \in \overline{D}(\lambda_\ell^R(\omega), M_I)$ with $\mathrm{Re}\,\lambda_{m,\ell}(\omega) \ge \lambda_\ell^R(\omega) - M_I \ge \ell(\ell + 1) - 4 - M_R - M_I$.
```{=latex}
\end{proof}
```

# Interval certification engines {#sec.engines}

All three C99 interval certifiers (listed under Code and data) operate purely on IEEE-754 binary64 arithmetic under hardware SSE2 upward rounding (verified in the processor status register), representing intervals $[a, b]$ as pairs $(-a, b)$ so that addition, subtraction, multiplication, and division round outward without changing rounding mode. Square roots are enclosed either by integer downward root extraction or by a single complex Newton disk division off the branch cut. Disassembly confirms zero external math library calls, zero fused multiply-add instructions, zero hardware square roots, and zero x87 instructions, and all $47$ paired runs yield byte-identical output at optimization levels `-O0` and `-O2`.

## Proof of Theorem \ref{thm:modes}: 2D-box winding integration {#sec.cert-modes}

For Theorem \ref{thm:modes}, the 2D-box winding certifier places the entire closed binary64 box $\mathcal{B}_k$ into the parameter intervals for $a$, $\Lambda$, $h$, $\alpha$, and $\Xi$, finds the horizon roots $r_3 < 0 < r_- < r_+ < r_c$ by interval Newton on $\Delta$, and constructs first-order Taylor models in $(\omega, \lambda)$ whose coefficient rectangles already enclose all $(a/M, \Lambda M^2) \in \mathcal{B}_k$. At each step, the angular branch enclosure certifies that $A(\omega, \cdot)$ has a unique zero in the fixed square of half-width $2$ about a center near $\ell(\ell + 1) - 4$ across every $\omega \in \mathcal{R}_m$, and the contour integrator evaluates the argument change of $F(\omega, \lambda_{m,\ell}(\omega))$ along $\partial\mathcal{R}_m$ with quadratic Frobenius renormalization. Table 3 summarizes the $7$ certified branches and Table 4 summarizes the $8$ adversarial sabotage and control runs.

| $(m, \ell)$ | Box | $R_m$ | $W$ | $\lambda$-boxes | Pieces | $A$-evals | $F$-evals |
|-------|-----|--------------:|---:|------:|------:|--------:|-------:|
| $(1, 2)$ | $\mathcal{B}_1$ | $0.0634765625$ | $0$ | $1$ | $135$ | $8{,}241$ | $206$ |
| $(2, 2)$ | $\mathcal{B}_1$ | $0.1259765625$ | $0$ | $4$ | $477$ | $68{,}872$ | $890$ |
| $(1, 3)$ | $\mathcal{B}_1$ | $0.0634765625$ | $0$ | $4$ | $86$ | $5{,}673$ | $108$ |
| $(2, 3)$ | $\mathcal{B}_1$ | $0.1259765625$ | $0$ | $16$ | $260$ | $23{,}626$ | $456$ |
| $(3, 3)$ | $\mathcal{B}_2$ | $0.1884765625$ | $0$ | $16$ | $611$ | $46{,}721$ | $1{,}158$ |
| $(4, 4)$ | $\mathcal{B}_2$ | $0.2500000000$ | $0$ | $64$ | $1{,}019$ | $94{,}837$ | $1{,}974$ |
| $(5, 5)$ | $\mathcal{B}_3$ | $0.3125000000$ | $0$ | $1{,}024$ | $2{,}116$ | $324{,}955$ | $4{,}136$ |

: Certified 2D-box winding exclusions for $s = -2$ across $(m, \ell)$ (byte-identical `-O0 == -O2`).

To verify that the winding counter detects actual roots and refuses Frobenius poles, Table 4 records eight adversarial sabotage and control checks.

| Check | Target | Expected | Certified output |
|---|---|---|---|
| QNM enclosure ($m=1, 2$) | Small squares around damped QNMs $\omega_{1,2}, \omega_{2,2}$ | $W = 1$ | $W = 1$, $W = 1$ |
| Shifted control ($m=1, 2$) | Shifted squares ($+3\,\mathrm{hw}$) off $\omega_{1,2}, \omega_{2,2}$ | $W = 0$ | $W = 0$, $W = 0$ |
| Frobenius pole ($m=1, 2$) | Squares enclosing $m\Omega_c - i\kappa_c$ | Refused | Rejected (pole inside contour) |
| Angular multiplicity ($m=2, 5$) | Single vs. double angular eigenvalue square | $1$; $2$ | $1$ zero; $2$ zeros |

: Theorem \ref{thm:modes} sabotage and control tests (all $8$ byte-identical `-O0 == -O2`).

```{=latex}
\begin{proof}[Proof of Theorem \ref{thm:modes}]
```
For each of the seven positive-$m$ harmonic branches $(m, \ell)$ on its closed binary64 box $\mathcal{B}_k$, the 2D-box winding certifier verifies $r_3 < 0 < r_- < r_+ < r_c$, certifies that $A(\omega, \cdot)$ has a unique simple zero $\lambda_{m,\ell}(\omega)$ in the square of half-width $2$ centered at the dyadic ($1/1024$) Newton seed near $\ell(\ell + 1) - 4$ across all $\omega \in \mathcal{R}_m$ (with $\ell(\ell + 1) - 4$ lying inside each certified square, as recorded in the archived certified outputs), confirms that $\mathcal{R}_m$ contains both the open half-disk and the superradiant interval of [CT, Theorem 2], removes the Frobenius poles at $\delta_c \in \{1, 2\}$ analytically via the quadratic Frobenius renormalization factor $(1 - \delta_c)(2 - \delta_c)$, and certifies winding number $W = 0$ on $\partial\mathcal{R}_m$ (Table 3, with all eight adversarial checks in Table 4 passing). Proposition \ref{prop:conj} transfers the identical exclusion to the seven reflected negative-$m$ branches. Together with [CT, Theorem 2], this rules out all mode solutions in $\mathrm{Im}\,\omega \ge 0$ (outside the $\omega = 0$ stationary/gauge classification sector) for all $14$ branches across $\mathrm{int}(\mathcal{B}_k)$.
```{=latex}
\end{proof}
```

## Proof of Theorem \ref{thm:scc1d}: QR-reframed Taylor models and continuous joins {#sec.cert-scc1d}

Across $r \in [r_-, r_c]$, naive interval wrapping blows up exponentially in spin $a$. In the 1D spin-interval certifier, QR reframing replaces standard interval Taylor propagation with a QR-reframed first-order Taylor model that tracks the centered linear part separately and rotates the two-dimensional error rectangle into an orthonormal QR frame aligned with the local growth direction at each step, paired with $3$-step angular shooting ($z = \pm 1 \to \pm 0.5 \to \pm 0.25 \to 0$). On each patch $x = x_0 + \delta_x t$ ($|t| \le 1$), $24$-node Chebyshev interpolation and a $32$-sided regular polygon complex contour bound with constants $\Lambda_{24} \le 3.01294 < 3.1$ and $E_0 < 1.5561 \times 10^{-16}$ enclose the Newton map and establish contraction $c < 0.9$, a strictly positive Cauchy-horizon Wronskian floor $|W_{\mathrm{CH}}| > 0$, and $\beta_{\mathrm{grav}}(a) < 1/2$ across $64$ subintervals $j/32$ of $[-1, 1]$.

Table 5 lists all $20$ contiguous segments ($80$ patches) covering $x \in [1.96875, 2.216796875]$ with zero gaps in $x$, and Table 6 lists all $19$ exact hexadecimal forward endpoint joins verified under strict ceiling-rounded decimal arithmetic ($\mathrm{ratio}_{\mathrm{fwd}}(j) = (\max(|dw|, |d\lambda|) + \tau_{\mathrm{prev}})/r_{\mathrm{next}} < 1$).

| Seg | Exact dyadic $x = r_+$ | Inner-rounded $a/M$ | Patches | Certified $\beta_{\mathrm{grav}}(a)$ | Floor $|W_{\mathrm{CH}}(a)| >$ |
|-----|------------------------|-------------------------|--------:|--------------------------------------|-------------------------------|
| `s00` | $[2.2109375,$ $2.216796875]$ | $[0.05148640814,$ $0.1130413938]$ | $6$ | $[0.0001671952177,$ $0.0008110268886]$ | $7.228847018$ |
| `s01` | $[2.1953125,$ $2.2109375]$ | $[0.1130413947,$ $0.1989327806]$ | $4$ | $[0.0008108644065,$ $0.002560324667]$ | $2.478177151$ |
| `s02` | $[2.1796875,$ $2.1953125]$ | $[0.1989327821,$ $0.2570249206]$ | $2$ | $[0.002559045935,$ $0.004361049144]$ | $1.307242514$ |
| `s03` | $[2.1640625,$ $2.1796875]$ | $[0.2570249226,$ $0.3037085194]$ | $2$ | $[0.004358025746,$ $0.00621460643]$ | $0.793491885$ |
| `s04` | $[2.1484375,$ $2.1640625]$ | $[0.3037085217,$ $0.3436615671]$ | $2$ | $[0.006210351212,$ $0.008123680921]$ | $0.518568117$ |
| `s05` | $[2.1328125,$ $2.1484375]$ | $[0.3436615697,$ $0.3790157179]$ | $2$ | $[0.008118174798,$ $0.01009028487]$ | $0.3550783193$ |
| `s06` | $[2.1171875,$ $2.1328125]$ | $[0.3790157207,$ $0.4109570467]$ | $3$ | $[0.01008437322,$ $0.01211355646]$ | $0.2510422487$ |
| `s07` | $[2.1015625,$ $2.1171875]$ | $[0.4109570498,$ $0.4402266916]$ | $3$ | $[0.01210935802,$ $0.01420070948]$ | $0.1818985433$ |
| `s08` | $[2.0859375,$ $2.1015625]$ | $[0.4402266949,$ $0.4673247288]$ | $3$ | $[0.01419642501,$ $0.01635293416]$ | $0.1343019409$ |
| `s09` | $[2.0703125,$ $2.0859375]$ | $[0.4673247323,$ $0.4926076064]$ | $4$ | $[0.01634717571,$ $0.01856709464]$ | $0.1005877297$ |
| `s10` | $[2.0546875,$ $2.0703125]$ | $[0.4926076101,$ $0.5163400917]$ | $5$ | $[0.01856292134,$ $0.02085093041]$ | $0.07626946771$ |
| `s11` | $[2.0390625,$ $2.0546875]$ | $[0.5163400956,$ $0.538725281]$ | $6$ | $[0.02084674739,$ $0.02320507712]$ | $0.0584107202$ |
| `s12` | $[2.0234375,$ $2.0390625]$ | $[0.5387252851,$ $0.5599230363]$ | $10$ | $[0.02320165027,$ $0.0256307022]$ | $0.04510388114$ |
| `s13a` | $[2.015625,$ $2.0234375]$ | $[0.5599230405,$ $0.5701177759]$ | $3$ | $[0.02562676217,$ $0.02687305741]$ | $0.03974848599$ |
| `s13b` | $[2.0078125,$ $2.015625]$ | $[0.5701177801,$ $0.5800618796]$ | $4$ | $[0.02686747401,$ $0.02813080743]$ | $0.03507402457$ |
| `s14` | $[1.9921875,$ $2.0078125]$ | $[0.5800618839,$ $0.5992469784]$ | $7$ | $[0.02812690724,$ $0.03071005742]$ | $0.02744297296$ |
| `s15a` | $[1.984375,$ $1.9921875]$ | $[0.5992469828,$ $0.6085097513]$ | $4$ | $[0.03070506182,$ $0.03202847361]$ | $0.02432043632$ |
| `s15b` | $[1.9765625,$ $1.984375]$ | $[0.6085097559,$ $0.6175656871]$ | $4$ | $[0.03202347689,$ $0.03336730578]$ | $0.02157896302$ |
| `s16a` | $[1.97265625,$ $1.9765625]$ | $[0.6175656917,$ $0.6220188634]$ | $3$ | $[0.03336265209,$ $0.03404263415]$ | $0.02033199691$ |
| `s16b` | $[1.96875,$ $1.97265625]$ | $[0.622018868,$ $0.6264235692]$ | $3$ | $[0.03404049285,$ $0.03472612782]$ | $0.01916657295$ |

: Certified continuous spin segments for $M = 1$, $\Lambda M^2 = 3/50$, $s = -2$, and $m = 2$ ($80$ patches total, all $-O0 = -O2$ byte-identical).

Table 6 records the exact hexadecimal endpoint matching across all $19$ segment joins verified under strict ceiling-rounded decimal arithmetic.

| Join | Shared hex $x = r_+$ | $|dw| \le$ | $|d\lambda| \le$ | $\mathrm{ratio}_{\mathrm{fwd}} \le$ | $\mathrm{ratio}_{\mathrm{bwd}} \le$ |
|---|---|---:|---:|---:|---:|
| `s00 -> s01` | `0x1.1bp+1` | $8.328 \times 10^{-14}$ | $3.191 \times 10^{-14}$ | $0.3262$ | $0.7491$ |
| `s01 -> s02` | `0x1.19p+1` | $1.612 \times 10^{-13}$ | $7.606 \times 10^{-14}$ | $0.3214$ | $0.6064$ |
| `s02 -> s03` | `0x1.17p+1` | $8.434 \times 10^{-14}$ | $5.952 \times 10^{-14}$ | $0.3850$ | $0.4261$ |
| `s03 -> s04` | `0x1.15p+1` | $3.664 \times 10^{-14}$ | $4.273 \times 10^{-14}$ | $0.3621$ | $0.3968$ |
| `s04 -> s05` | `0x1.13p+1` | $1.117 \times 10^{-13}$ | $1.119 \times 10^{-13}$ | $0.3100$ | $0.4533$ |
| `s05 -> s06` | `0x1.11p+1` | $4.581 \times 10^{-14}$ | $3.333 \times 10^{-14}$ | $0.3382$ | $0.4330$ |
| `s06 -> s07` | `0x1.0fp+1` | $8.414 \times 10^{-14}$ | $1.077 \times 10^{-13}$ | $0.3324$ | $0.4515$ |
| `s07 -> s08` | `0x1.0dp+1` | $4.979 \times 10^{-14}$ | $7.421 \times 10^{-14}$ | $0.3199$ | $0.5429$ |
| `s08 -> s09` | `0x1.0bp+1` | $4.445 \times 10^{-13}$ | $6.222 \times 10^{-13}$ | $0.4918$ | $0.5139$ |
| `s09 -> s10` | `0x1.09p+1` | $1.381 \times 10^{-13}$ | $2.131 \times 10^{-13}$ | $0.4228$ | $0.6410$ |
| `s10 -> s11` | `0x1.07p+1` | $3.383 \times 10^{-13}$ | $5.227 \times 10^{-13}$ | $0.4939$ | $0.8989$ |
| `s11 -> s12` | `0x1.05p+1` | $2.063 \times 10^{-13}$ | $3.436 \times 10^{-13}$ | $0.6141$ | $0.9074$ |
| `s12 -> s13a` | `0x1.03p+1` | $1.207 \times 10^{-13}$ | $1.945 \times 10^{-13}$ | $0.6068$ | $0.7346$ |
| `s13a -> s13b` | `0x1.02p+1` | $2.768 \times 10^{-13}$ | $4.886 \times 10^{-13}$ | $0.7473$ | $0.7384$ |
| `s13b -> s14` | `0x1.01p+1` | $1.649 \times 10^{-13}$ | $2.920 \times 10^{-13}$ | $0.4148$ | $0.9481$ |
| `s14 -> s15a` | `0x1.fep+0` | $5.072 \times 10^{-13}$ | $9.341 \times 10^{-13}$ | $0.6077$ | $0.8354$ |
| `s15a -> s15b` | `0x1.fcp+0` | $6.844 \times 10^{-14}$ | $1.114 \times 10^{-13}$ | $0.6424$ | $0.8331$ |
| `s15b -> s16a` | `0x1.fap+0` | $1.763 \times 10^{-13}$ | $3.183 \times 10^{-13}$ | $0.5601$ | $0.8177$ |
| `s16a -> s16b` | `0x1.f9p+0` | $3.621 \times 10^{-13}$ | $6.747 \times 10^{-13}$ | $0.4222$ | $0.5827$ |

: All $19$ exact hexadecimal forward branch joins verified under strict ceiling-rounded decimal arithmetic ($\mathrm{ratio}_{\mathrm{fwd}} < 1$ asserted).

Six adversarial sabotage tests (tightened $\beta_{\mathrm{grav}}$ cap, impossible contraction radius, perturbed initial seed, mismatched mode indices $m=3$ and $m=1$, and subextremal branch perturbation) all fail closed as expected with nonzero exit code and byte-identical `-O0 == -O2` diagnostics.

```{=latex}
\begin{proof}[Proof of Theorem \ref{thm:scc1d}]
```
By Section \ref{sec.horizons}, $x \mapsto a(x)$ is real-analytic and strictly decreasing on $[1.96875, 2.216796875]$ ($d(a^2)/dx < -1.21 < 0$), mapping that interval bijectively onto a continuous spin interval containing $[0.05148640814, 0.6264235692]$. Across the $20$ contiguous segments in Table 5 ($80$ Chebyshev patches), the 1D spin-interval certifier certifies contraction $c < 0.9$, $0.0001671952177 < \beta_{\mathrm{grav}}(a) < 0.03472612782 \ll 1/2$, and $|W_{\mathrm{CH}}(a)| > 0.01916657295 > 0$ (in the step-normalized symmetric Frobenius basis at $r_{\mathrm{m}}$). By Table 6, all $19$ exact hexadecimal forward joins satisfy $\mathrm{ratio}_{\mathrm{fwd}} \le 0.7473 < 1$, so the existence disc of radius $\tau_{\mathrm{prev}}$ from each segment lies strictly inside the uniqueness disc of radius $r_{\mathrm{next}}$ of the next, pasting the local patches into a continuous QNM branch $(\omega(a), \lambda(a))$ across $[0.05148640814, 0.6264235692]$ that is unique within the union of the certified Newton-Kantorovich tubes starting at $a/M = 0.05148640814$ (with no certified branch bridge down to $a = 0$).
```{=latex}
\end{proof}
```

## Proof of Theorem \ref{thm:scc2d}: 2D Chebyshev-Hermite and Cartesian inscription {#sec.cert-scc2d}

For two-dimensional parameter certification on sheared patches, we parameterize $(t, s) \in [-1, 1]^2$ via the sheared map
$$x(t, s) = x_0 + \delta_x t + \gamma \delta_h s, \qquad h(s) = h_0 + \delta_h s \quad (\Lambda M^2 = 3h).$$
Let $t_1, \dots, t_{24}$ be the Chebyshev nodes of $T_{24}$ and $T = 5/2$. By Hermite's contour integral on $|z| = T$ and the Bernstein-grid bound verified symbolically in the companion verification script, the 1D Lebesgue constant satisfies $\Lambda_{24} \le 3.01294 < 3.1$, the Hermite remainder constant satisfies $E_0 = \frac{2T/(T-1)}{\rho_h^{24} - \rho_h^{-24}} < 1.5561 \times 10^{-16}$ ($\rho_h = T + \sqrt{T^2 - 1}$), and a circumscribing regular $32$-sided polygon of vertex radius $2.52$ has apothem $2.52 \cos(\pi/32) > 2.5$.

```{=latex}
\begin{lemma}[iterated 2D Chebyshev-Hermite remainder]\label{lem:cheb2d}
```
Let $g(t, s)$ be continuous on $[-1, 1]^2$, analytic in $t$ on a neighborhood of $|t| \le T$ for each $s \in [-1, 1]$, and analytic in $s$ on a neighborhood of $|s| \le T$ for each $t \in [-1, 1]$. Let $P_{24}(t, s)$ be the bivariate Chebyshev interpolant at $(t_j, t_k)$ ($1 \le j, k \le 24$). Then
$$\sup_{(t, s) \in [-1, 1]^2} |g(t, s)| \le \Lambda_{24}^2 \max_{1 \le j, k \le 24} |g(t_j, t_k)| + \Lambda_{24} E_0 \sup_{\substack{|t| \le T \\ s \in [-1, 1]}} |g(t, s)| + E_0 \sup_{\substack{t \in [-1, 1] \\ |s| \le T}} |g(t, s)|.$$
```{=latex}
\end{lemma}
```

<!-- statement
id: lem-cheb2d
label: PROVED
-->

```{=latex}
\begin{proof}
```
Write $I_t$ and $I_s$ for the 1D Chebyshev-node interpolation operators in $t$ and $s$, and set $P_{24} = I_t I_s g$. By the triangle inequality,
$$|g(t, s) - P_{24}(t, s)| \le |g(t, s) - (I_s g)(t, s)| + |(I_s(g - I_t g))(t, s)|.$$
The first term is bounded by $E_0 \sup_{t \in [-1, 1],\, |s| \le T} |g(t, s)|$ by 1D Hermite interpolation, and the second term is bounded by $\Lambda_{24} \sup_{s \in [-1, 1]} |g(t, s) - (I_t g)(t, s)| \le \Lambda_{24} E_0 \sup_{|t| \le T,\, s \in [-1, 1]} |g(t, s)|$. Finally, $|P_{24}(t, s)| \le \Lambda_{24}^2 \max_{j, k} |g(t_j, t_k)|$.
```{=latex}
\end{proof}
```

In the 2D patch certifier, analyticity on both $E_t \times [-1, 1]$ and $[-1, 1] \times E_s$ (with $16$ abutting sub-boxes covering $|t| \le 2.54$) is verified by checking no horizon collision and no integer Frobenius exponent difference. Combining Lemma \ref{lem:cheb2d} with a direct real-box bound for the quadratic Newton remainder certifies contraction $c < 0.9$ across $(t, s) \in [-1, 1]^2$, and a $16 \times 16$ subgrid certifies $\beta_{\mathrm{grav}}$ and $|W_{\mathrm{CH}}|$. To inscribe a Cartesian rectangle, the program computes $a_{\mathrm{left}} \ge \sup_{s \in [-1, 1]} a(x(+1, s), h(s))$ and $a_{\mathrm{right}} \le \inf_{s \in [-1, 1]} a(x(-1, s), h(s))$ and requires $a_{\mathrm{left}} < a_{\mathrm{right}}$; by continuity of $t \mapsto a(x(t, s), h(s))$ at each fixed $s \in [-1, 1]$, the image contains $[a_{\mathrm{left}}, a_{\mathrm{right}}]$, so the entire closed Cartesian rectangle $[a_{\mathrm{left}}, a_{\mathrm{right}}] \times [3 h_l, 3 h_r]$ lies inside the certified image of $[-1, 1]^2$. Table 7 records the two certified rectangles and three 2D sabotage tests.

| Run | Certified Cartesian rectangle / perturbation | $\beta_{\mathrm{grav}}$ bounds / outcome | $|W_{\mathrm{CH}}| >$ | $c$, $\tau$ |
|------------|--------------------------------|----------------------------------|----------------------|-------------------|
| $\mathcal{R}_{0.26}$ | $[0.2444457008,$ $0.2693745076] \times$ $[0.05982971214,$ $0.06019592263]$ | $[0.003887468839,$ $0.004853076065]$ | $1.139068669$ | $0.335$, $8.42 \times 10^{-9}$ |
| $\mathcal{R}_{0.50}$ | $[0.4999051398,$ $0.5006345191] \times$ $[0.05998992942,$ $0.06003570534]$ | $[0.01923637513,$ $0.01932144533]$ | $0.09161190654$ | $0.553$, $6.32 \times 10^{-8}$ |
| Sabotage 1 | Tightened $\beta_{\mathrm{grav}} \le 0.004$ on $\mathcal{R}_{0.26}$ | Rejected ($\beta_{\mathrm{grav}}$ bound failed) |  |  |
| Sabotage 2 | Impossible contraction radius $0.5$ on $\mathcal{R}_{0.26}$ | Rejected (contraction bound failed) |  |  |
| Sabotage 3 | Wrong $m=3$ with $m=2$ seed on $\mathcal{R}_{0.26}$ | Rejected (initial step failed) |  |  |

: Certified 2D open Cartesian rectangles and 2D sabotage controls (byte-identical `-O0 == -O2`).

As an independent $50$-digit multiprecision check (not part of the certified proof), we separately evaluate the Schwarzschild-de Sitter $(a = 0, \Lambda M^2 = 3/50, \ell = 2)$ numerical anchor $\omega = 0.25328922295749428569 - 0.06304252802861670999i$ matching [Z] (without claiming a certified branch continuation from $a = 0$ to the first certified tube at $a/M = 0.05148640814$), verify $s = -2 \leftrightarrow +2$ Teukolsky-Starobinsky isospectrality to $\le 1.49 \times 10^{-32}$ for $m = 1, \dots, 5$, and reproduce the endpoints of Theorem \ref{thm:scc1d} and the SW/NE corners of both rectangles in Theorem \ref{thm:scc2d} strictly inside the certified enclosures.

```{=latex}
\begin{proof}[Proof of Theorem \ref{thm:scc2d}]
```
For both $\mathcal{R}_{0.26}$ and $\mathcal{R}_{0.50}$ in Table 7, the 2D patch certifier verifies analyticity on the complex extension strips, applies Lemma \ref{lem:cheb2d} with the real-box quadratic remainder bound to certify contraction $c < 0.9$ (proving existence and uniqueness of the sheet inside the certified Newton-Kantorovich patch neighborhood), verifies $0 < \beta_{\mathrm{grav}} < 1/2$ and $|W_{\mathrm{CH}}| > 0$ (in the step-normalized symmetric Frobenius basis at $r_{\mathrm{m}}$) on the $16 \times 16$ subgrid, and verifies $a_{\mathrm{left}} < a_{\mathrm{right}}$ so that the open Cartesian rectangles $\mathcal{R}_{0.26}$ and $\mathcal{R}_{0.50}$ lie strictly inside the certified sheared patches.
```{=latex}
\end{proof}
```

# Smooth-data linearized gravitational blow-up {#sec.blowup}

In this section we prove Theorem \ref{thm:generic}. Fix any Kerr-de Sitter black hole $(a/M, \Lambda M^2)$ certified by Theorem \ref{thm:scc1d} or Theorem \ref{thm:scc2d}, and let $(\omega, \lambda)$ be its certified $s = -2$, $m = 2$ gravitational Teukolsky quasinormal mode with $\mathrm{Re}\,\omega > 0$, $0 < \beta_{\mathrm{grav}} := -\mathrm{Im}\,\omega/\kappa_- < 1/2$, and $W_{\mathrm{CH}} \neq 0$.

## Regular charts, Kinnersley tetrad, and time functions {#sec.charts}

Set $\rho^2 := r^2 + a^2 \cos^2\theta$, $\Delta_\theta := 1 + \alpha \cos^2\theta$, and $b(r) := \Xi\bigl((r^2 + a^2)/\Delta(r) - 1\bigr)$. Define outgoing coordinates $(u, r, \theta, \phi_{\mathrm{o}})$ by $du = dt - \frac{\Xi(r^2 + a^2)}{\Delta}\,dr$ and $d\phi_{\mathrm{o}} = d\phi - \frac{\Xi a}{\Delta}\,dr$, and ingoing coordinates $(v, r, \theta, \phi_{\mathrm{in}})$ by $dv = dt + \frac{\Xi(r^2 + a^2)}{\Delta}\,dr$ and $d\phi_{\mathrm{in}} = d\phi + \frac{\Xi a}{\Delta}\,dr$.

```{=latex}
\begin{lemma}[regular charts, Kinnersley tetrad, and time functions]\label{lem:charts}
```
On the Kerr-de Sitter spacetime:

1. In outgoing coordinates $(u, r, \theta, \phi_{\mathrm{o}})$, the metric $g_{\mathrm{out}}$ has no $1/\Delta$ denominator ($g_{rr} = 0$, $g_{ur} = -1/\Xi$) and is real-analytic across $\mathcal{H}_c^+$ and $\mathcal{CH}_R^+$. In ingoing coordinates $(v, r, \theta, \phi_{\mathrm{in}})$, the metric $g_{\mathrm{in}}$ has no $1/\Delta$ denominator ($g_{rr} = 0$, $g_{vr} = +1/\Xi$) and is real-analytic across $\mathcal{H}_R^+$.
2. In outgoing coordinates, the Kinnersley null tetrad $(l_{\mathrm{Kin}}, n_{\mathrm{Kin}}, m_{\mathrm{Kin}}, \bar{m}_{\mathrm{Kin}})$ satisfies $l_{\mathrm{Kin}} = \partial_r$ identically, is smooth and nondegenerate across $\mathcal{H}_c^+$ and $\mathcal{CH}_R^+$, and satisfies $\nabla_{l_{\mathrm{Kin}}} l_{\mathrm{Kin}} = 0$ and $\epsilon_{\mathrm{NP}} = 0$ identically (so the GHP radial derivative $\text{\th}$ equals $\partial_r$). Across $\mathcal{H}_R^+$ in ingoing coordinates, the boosted tetrad $(\Delta l_{\mathrm{Kin}}, \Delta^{-1} n_{\mathrm{Kin}}, m_{\mathrm{Kin}}, \bar{m}_{\mathrm{Kin}})$ is real-analytic and nondegenerate.
3. For all $r > 0$, both $\tau_{\mathrm{in}} := v - \Xi r$ and $\tau_{\mathrm{out}} := u + \Xi r$ have strictly timelike gradients wherever their charts are regular:
   $$\rho^2 g^{-1}(d\tau_{\mathrm{in}}, d\tau_{\mathrm{in}}) = \rho^2 g^{-1}(d\tau_{\mathrm{out}}, d\tau_{\mathrm{out}}) = \Xi^2\!\left(\Delta - 2(r^2 + a^2) + \frac{a^2 \sin^2\theta}{\Delta_\theta}\right) \le -\Xi^2 r^2 < 0.$$
   Orienting the exterior by $t$, $\tau_{\mathrm{in}}$ increases to the future across $\mathcal{D}_{\mathrm{ext}} \cup \mathcal{H}_R^+ \cup \mathcal{B}$ (where $\Delta < 0$ and $\rho^2 g^{-1}(d\tau_{\mathrm{in}}, dr) = \Xi(r^2 + a^2 - \Delta) > 0$, so $r$ decreases to the future). Inside the interior $\mathcal{B} = \{r_- < r < r_+\}$, $g^{-1}(d\tau_{\mathrm{in}}, d\tau_{\mathrm{out}}) > 0$, so $d\tau_{\mathrm{in}}$ and $d\tau_{\mathrm{out}}$ lie in opposite time cones and $\tau_* := -(u + \Xi r)$ increases to the future across $\mathcal{B} \cup \mathcal{CH}_R^+$.
```{=latex}
\end{lemma}
```

<!-- statement
id: lem-charts
label: PROVED
-->

```{=latex}
\begin{proof}
```
The algebraic identities for $g^{-1}$, $g_{\mathrm{out}}$, $g_{\mathrm{in}}$, the Kinnersley tetrad inner products, $l_{\mathrm{Kin}} = \partial_r$, $\nabla_{l_{\mathrm{Kin}}} l_{\mathrm{Kin}} = 0$, $\epsilon_{\mathrm{NP}} = 0$, and the absence of $\Delta$ from the denominators of $g_{\mathrm{out}}$, $g_{\mathrm{in}}$, and the boosted tetrad identically on the locus $\Delta = 0$ are verified symbolically in the companion verification script. For the timelike inequality in part 3, writing $\Delta = (r^2 + a^2)(1 - h r^2) - 2r$ and $\frac{\sin^2\theta}{\Delta_\theta} = \frac{1 - \cos^2\theta}{1 + h a^2 \cos^2\theta}$ gives the exact identity $\rho^2 g^{-1}(d\tau_{\mathrm{in}}, d\tau_{\mathrm{in}}) + \Xi^2 r^2 = -\Xi^2\!\left(\frac{a^2 \cos^2\theta\,\Xi}{\Delta_\theta} + h r^2(r^2 + a^2) + 2 r\right)$ (verified symbolically in the companion verification script), which rearranges to
$$\rho^2 g^{-1}(d\tau_{\mathrm{in}}, d\tau_{\mathrm{in}}) = \rho^2 g^{-1}(d\tau_{\mathrm{out}}, d\tau_{\mathrm{out}}) = -\Xi^2\!\left(\frac{a^2 \cos^2\theta\,\Xi}{\Delta_\theta} + h r^2(r^2 + a^2) + 2 r + r^2\right) \le -\Xi^2 r^2 < 0$$
for all $r > 0$, since every term inside the parentheses is nonnegative and $2r + r^2 > r^2 > 0$. For the opposite-cone sign inside $\mathcal{B}$ where $\Delta < 0$, the exact symbolic identity gives
$$\rho^2 g^{-1}(d\tau_{\mathrm{in}}, d\tau_{\mathrm{out}}) = -\Delta b(r)^2 + \frac{\Xi^2 a^2 \sin^2\theta}{\Delta_\theta} - \frac{\Xi^2 (r^2 + a^2)^2}{\Delta} > 0,$$
because $-\Delta b(r)^2 \ge 0$, $\Xi^2 a^2 \sin^2\theta/\Delta_\theta \ge 0$, and $-\Xi^2(r^2 + a^2)^2/\Delta > 0$ when $\Delta < 0$.
```{=latex}
\end{proof}
```

## Compact Cauchy slice and domain of dependence {#sec.past}

Choose a smooth cutoff $c(r) \in [0, 1]$ with $c \equiv 0$ for $r \le r_+ + \varepsilon$ and $c \equiv 1$ for $r \ge r_c - \varepsilon$ (for small $\varepsilon > 0$), and set $\tau_0 := t + \int (1 - 2c(r)) b(r)\,dr$ (normalized so $\tau_0 = v - \Xi r$ for $r \le r_+ + \varepsilon$, and $\tau_0 = u + \Xi r + \text{const}$ for $r \ge r_c - \varepsilon$), together with a similarly regularized azimuthal angle $\phi_0 = \phi + \Phi(r)$. On the spacetime region $N := \{r_- < r < r_c + d_c\}$ (for $d_c > 0$ small enough that $g^{-1}(d\tau_0, d\tau_0) < 0$ across $N$), $\tau_0$ is a smooth global time function, so $N$ is stably causal. Fix $0 < d_1 < d < r_+ - r_-$ and define
$$\begin{aligned}
\Sigma_0 &:= \{\tau_0 = 0,\, r_+ - d \le r \le r_c + d_c/2\}, \qquad
\Sigma_1 := \{\tau_0 = 0,\, r_+ - d_1 < r \le r_c\}, \\
\mathcal{CH}_0 &:= \{p \in \mathcal{CH}_R^+ : \tau_*(p) < k(r_+ - d_1)\}, \qquad
k(r) := 2(r^* - \Xi r),
\end{aligned}$$
where $k'(r) = 2\Xi\bigl((r^2 + a^2)/\Delta - 1\bigr) < 0$ on $(r_-, r_+)$ because $\Delta < 0$ there. Note that $\mathcal{CH}_0$ is nonempty and open in $\mathcal{CH}_R^+$ since $\tau_* \to -\infty$ toward the bifurcation-horizon direction and $\tau_* \to +\infty$ toward $r_c$.

```{=latex}
\begin{lemma}[domain of dependence]\label{lem:past}
```
The hypersurface $\Sigma_0$ is compact and acausal in $N$, and $\mathcal{D} := \mathrm{int}\,D^+(\Sigma_0)$ is globally hyperbolic. For every $p \in \mathcal{CH}_0$ and every sufficiently small open box $U$ around $p$ in outgoing coordinates $(u, r, \theta, \phi_{\mathrm{o}})$ with $U_{\mathrm{int}} := U \cap \{r > r_-\}$, every past-inextendible causal curve in $N$ starting from $q \in U_{\mathrm{int}}$ meets $\Sigma_1$. Hence $U_{\mathrm{int}} \subset \mathcal{D}$, any hyperbolic solution on $D^+(\Sigma_0) = \mathcal{D} \cup \Sigma_0$ restricted to $U_{\mathrm{int}}$ depends only on its Cauchy data on $\Sigma_1$, and for every compact $K' \subset U_{\mathrm{int}}$, $J^-(K') \cap \{\tau_0 \ge 0\}$ is compact in $D^+(\Sigma_0)$.
```{=latex}
\end{lemma}
```

<!-- statement
id: lem-past
label: PROVED
-->

```{=latex}
\begin{proof}
```
Near $\mathcal{CH}_R^+$, $u$ is bounded and $r^* \to +\infty$, so $\tau_0 = v - \Xi r = u + 2r^* - \Xi r \to +\infty$. Choose $U$ with compact closure and small enough that $\tau_* < k(r_+ - d_1)$ and $\tau_0 > 0$ on $U_{\mathrm{int}}$. Let $q \in U_{\mathrm{int}}$ and follow a past-directed causal curve $\gamma$ from $q$ as long as $\tau_0 \ge 0$. While $\gamma$ lies in the interior $\mathcal{B}$, Lemma \ref{lem:charts}(3) implies that $r$ increases along $\gamma$ (so $r \ge r(q) > r_-$) and $\tau_*$ decreases. It can leave $\mathcal{B}$ only through $\mathcal{H}_R^+$ (the other component of $\{r = r_+\}$ lies at $v = -\infty$, whereas here $v \ge \Xi r$). Once in the exterior $\{r_+ \le r \le r_c\}$, $\gamma$ cannot re-enter $\mathcal{B}$ across $\mathcal{H}_R^+$ or cross $r > r_c$ across $\mathcal{H}_c^+$ because future-directed causal curves cross $\mathcal{H}_R^+$ only inward and $\mathcal{H}_c^+$ only outward. Nor can $\gamma$ reach the past horizons ($v \to -\infty$ on $\mathcal{H}_R^-$ and $u \to -\infty$ on $\mathcal{H}_c^-$) while $\tau_0 \ge 0$, because $\tau_0 \to -\infty$ on both. Thus $\gamma$ stays in the compact set $\{0 \le \tau_0 \le \tau_0(q),\, r(q) \le r \le r_c\} \subset N$ while $\tau_0 \ge 0$. Since $N$ is stably causal, no past-inextendible causal curve can remain imprisoned in a compact set [HE, Proposition 6.4.7], so $\gamma$ hits $\{\tau_0 = 0\}$. If it hits $\{\tau_0 = 0\}$ in the interior, then $k(r) = \tau_* \le \tau_*(q) < k(r_+ - d_1)$, forcing $r > r_+ - d_1$ because $k$ is strictly decreasing; otherwise $r_+ \le r \le r_c$. In both cases the intersection lies in $\Sigma_1 \subset \mathrm{int}\,\Sigma_0$. Since the same holds on a neighborhood of $q$, $U_{\mathrm{int}} \subset \mathcal{D}$. For compact $K' \subset U_{\mathrm{int}}$, $J^-(K') \cap \{\tau_0 \ge 0\}$ is closed in $D^+(\Sigma_0)$ and contained in the compact set $\{0 \le \tau_0 \le \max_{K'} \tau_0,\, \min_{K'} r \le r \le r_c\} \subset N$.
```{=latex}
\end{proof}
```

## Hertz-potential metric reconstruction from a smooth cutoff mode {#sec.hertz}

Let $\Psi_H(t, r, \theta, \phi) := e^{-i\omega t} e^{2 i \phi} S(\theta) R^{[-2]}(r)$ be the exact certified $s = -2$, $m = 2$ quasinormal mode solving the spin $-2$ Teukolsky wave equation $\mathcal{O}_{[-2]} \Psi_H = 0$ on $N$.

```{=latex}
\begin{lemma}[smooth compactly supported vacuum Einstein datum]\label{lem:hertz}
```
There exists a smooth, real, compactly supported, constraint-satisfying linearized vacuum Einstein Cauchy datum $f_0 \in \mathcal{X}_{\mathrm{Ein}}(\Sigma_0)$ whose evolution $h_0$ in ingoing radiation gauge satisfies $\mathcal{E} h_0 = 0$ on $\mathcal{D}$ and agrees identically with $\mathrm{Re}(\mathcal{S}_{[+2]}^\dagger \Psi_H)$ on $U_{\mathrm{int}}$ for every $p \in \mathcal{CH}_0$ and box $U$ as in Lemma \ref{lem:past}.
```{=latex}
\end{lemma}
```

<!-- statement
id: lem-hertz
label: PROVED
-->

```{=latex}
\begin{proof}
```
Because $F(\omega, \lambda) = 0$ and $A(\omega, \lambda) = 0$: across $\mathcal{H}_R^+$ in the boosted ingoing tetrad, $\Delta^{-2} \Psi_H \sim e^{-i\omega v + 2 i \phi_{\mathrm{in}}}$ times a real-analytic function of $r - r_+$; across $\mathcal{H}_c^+$ in the Kinnersley tetrad, $\Psi_H \sim e^{-i\omega u + 2 i \phi_{\mathrm{o}}}$ times a real-analytic function of $r_c - r$; and at $z = \pm 1$, $|m + s|/2 = 0$ and $|m - s|/2 = 2$, so $S(\cos\theta) e^{2 i \phi}$ is a smooth section of the spin-weight $-2$ bundle on $S^2$. Hence $\Psi_H$ is smooth on $N$ (for small $d_c > 0$) and has smooth Cauchy data $f_H$ on $\Sigma_0$.

Choose a cutoff $c_1(r) \in C_c^\infty(\mathrm{int}\,\Sigma_0)$ with $c_1 \equiv 1$ on $\Sigma_1$. Since $\mathcal{O}_{[-2]} \Psi = 0$ is an unconstrained linear wave equation on the globally hyperbolic spacetime $\mathcal{D}$, the compactly supported smooth data $c_1 f_H$ launch a unique smooth solution $\Psi_0 \in C^\infty(\mathcal{D})$ of $\mathcal{O}_{[-2]} \Psi_0 = 0$ (e.g., [BGP, Theorem 3.2.11]). By Lemma \ref{lem:past} and domain-of-dependence uniqueness on $D^+(\Sigma_1) \supset U_{\mathrm{int}}$, $\Psi_0 \equiv \Psi_H$ on $U_{\mathrm{int}}$.

On any four-dimensional Petrov type D Einstein spacetime ($R_{\mu\nu} = \Lambda g_{\mu\nu}$, including Kerr-de Sitter), the linearized vacuum Einstein operator $\mathcal{E}$ satisfies the covariant Wald adjoint identity $\mathcal{E}\mathcal{S}_{[+2]}^\dagger = \mathcal{T}_{[+2]}^\dagger \mathcal{O}_{[-2]}$ ([Wa, AAB, AABKW, Ar, GHZ]). Setting
$$h_0 := \mathrm{Re}\bigl(\mathcal{S}_{[+2]}^\dagger \Psi_0\bigr)$$
gives an exact smooth real solution of $\mathcal{E} h_0 = 0$ on $\mathcal{D}$ in ingoing radiation gauge ($h_{0\,\mu\nu} l_{\mathrm{Kin}}^\nu = 0$, $g^{\mu\nu} h_{0\,\mu\nu} = 0$). Since $\mathcal{S}_{[+2]}^\dagger$ is a local second-order differential operator and the Cauchy data of $\Psi_0$ are supported in $\mathrm{supp}(c_1) \subset \mathrm{int}\,\Sigma_0$, the induced Cauchy data $f_0 := (h_0|_{\Sigma_0}, \mathcal{L}_{n_{\Sigma_0}} h_0|_{\Sigma_0})$ belong to $\mathcal{X}_{\mathrm{Ein}}(\Sigma_0)$ and have compact support in $\mathrm{int}\,\Sigma_0$. On $U_{\mathrm{int}}$, $\Psi_0 \equiv \Psi_H$ gives $h_0 \equiv \mathrm{Re}(\mathcal{S}_{[+2]}^\dagger \Psi_H)$.
```{=latex}
\end{proof}
```

## Gauge-invariant extreme Weyl blow-up in $H^{-1}_{\mathrm{loc}}$ {#sec.weyl}

Let $\Psi_0[h] := \mathcal{T}_{[+2]} h = \delta C_{\mu\nu\rho\sigma}[h]\, l_{\mathrm{Kin}}^\mu m_{\mathrm{Kin}}^\nu l_{\mathrm{Kin}}^\rho m_{\mathrm{Kin}}^\sigma$ be the linearized extreme $s = +2$ Weyl scalar in the smooth Kinnersley tetrad on $U$.

```{=latex}
\begin{lemma}[gauge-invariant $H^{-1}_{\mathrm{loc}}$ blow-up]\label{lem:weyl}
```
For every $p \in \mathcal{CH}_0$ and every neighborhood $U$ as in Lemma \ref{lem:past}, $\|\Psi_0[h_0]\|_{H^{-1}(U_{\mathrm{int}})} = +\infty$. Consequently, $h_0$ admits no $H^1_{\mathrm{loc}}(U)$ extension across $p$ in any gauge.
```{=latex}
\end{lemma}
```

<!-- statement
id: lem-weyl
label: PROVED
-->

```{=latex}
\begin{proof}
```
Because background $\Psi_0^{(0)} = \Psi_1^{(0)} = 0$ on Petrov type D Kerr-de Sitter, the Stewart-Walker lemma ensures $\Psi_0[h + \mathcal{L}_\xi g] = \Psi_0[h]$ for every linearized diffeomorphism $\mathcal{L}_\xi g$. Since $\mathcal{T}_{[+2]}$ is a second-order differential operator with smooth coefficients in $(u, r, \theta, \phi_{\mathrm{o}})$ on $U$, if $h_0$ admitted an $H^1_{\mathrm{loc}}(U)$ extension $\tilde{h} = h_0 + \mathcal{L}_\xi g \in H^1(U_{\mathrm{int}})$ in some gauge, integration by parts against $\chi \in C_c^\infty(U_{\mathrm{int}})$ would bound
$$\|\Psi_0[h_0]\|_{H^{-1}(U_{\mathrm{int}})} = \|\Psi_0[\tilde{h}]\|_{H^{-1}(U_{\mathrm{int}})} = \sup_{\chi \in C_c^\infty(U_{\mathrm{int}}),\, \|\chi\|_{H^1} \le 1} \left|\int_{U_{\mathrm{int}}} \Psi_0[\tilde{h}]\,\chi\,dV\right| \le C_U \|\tilde{h}\|_{H^1(U_{\mathrm{int}})} < \infty.$$

We now prove $\|\Psi_0[h_0]\|_{H^{-1}(U_{\mathrm{int}})} = +\infty$. On $U_{\mathrm{int}}$, $h_0 = \mathrm{Re}(\mathcal{S}_{[+2]}^\dagger \Psi_H)$. Under ingoing radiation gauge reconstruction on Kerr-de Sitter, by the covariant Petrov type D decoupling and reconstruction identities ([Ar, Theorem 1.3'], [DERS, eqs. (5.60)-(5.61)]), the unconjugated term $\mathcal{S}_{[+2]}^\dagger \Psi_H$ is annihilated by $\mathcal{T}_{[+2]}$, while the conjugated term yields the exact radial Teukolsky-Starobinsky identity (in the GHP normalization of [Ar, DERS]):
$$\Psi_0[h_0] = -\frac{1}{4}\,\text{\th}^4 \overline{\Psi_H} = -\frac{1}{4}\,\partial_r^4 \overline{\Psi_H} \qquad \text{on } U_{\mathrm{int}},$$
using $\text{\th} = \partial_r$ from Lemma \ref{lem:charts}(2).

Write $y := r - r_- > 0$ and $\sigma := (\mathrm{Re}\,\omega - 2\Omega_-)/\kappa_- \in \mathbb{R}$. Because $0 < \beta_{\mathrm{grav}} < 1/2$, the Cauchy-horizon exponent difference $\delta_- = 2 + \beta_{\mathrm{grav}} + i\sigma$ avoids all integers, so the radial Frobenius basis at $r_-$ consists of two analytic branches. Since Theorems \ref{thm:scc1d} and \ref{thm:scc2d} certify $W_{\mathrm{CH}} \neq 0$, the singular branch carries a strictly nonzero coefficient $B \neq 0$. Transforming $e^{-i\omega t + 2i\phi}$ into outgoing coordinates $(u, r, \theta, \phi_{\mathrm{o}})$ via $r^* \sim -\frac{1}{2\kappa_-}\ln y + \text{const}$ ($\Delta'(r_-) < 0$) cancels the complex time factor on the outgoing-smooth branch and gives
$$\begin{aligned}
\Psi_H(u, y, \theta, \phi_{\mathrm{o}})
&= e^{-i\omega u + 2 i \phi_{\mathrm{o}}} S(\theta) \bigl[B\,y^{2 + \beta_{\mathrm{grav}} + i\sigma}(1 + O(y)) \\
&\qquad + A_{\mathrm{sm}}(1 + O(y))\bigr].
\end{aligned}$$
Applying $-\frac{1}{4}\partial_y^4$ to $\overline{\Psi_H}$ (verified symbolically in the reconstruction script) yields
$$\begin{aligned}
\Psi_0[h_0](u, y, \theta, \phi_{\mathrm{o}})
&= -\frac{1}{4}\,\overline{B}\,\overline{P_{\mathrm{TS}}(\beta_{\mathrm{grav}}, \sigma)}\,e^{i\bar{\omega} u - 2 i \phi_{\mathrm{o}}} \\
&\qquad \times \overline{S(\theta)}\,y^{\beta_{\mathrm{grav}} - 2 - i\sigma}(1 + O(y)) + O(1),
\end{aligned}$$
where $P_{\mathrm{TS}}(\beta, \sigma) := \prod_{k=-1}^{2}(k + \beta + i\sigma)$. For all $\beta \in (0, 1/2)$ and $\sigma \in \mathbb{R}$, each factor satisfies $|(k + \beta) + i\sigma| \ge |k + \beta|$, giving the elementary strictly positive floor
$$|P_{\mathrm{TS}}(\beta, \sigma)| \ge \beta(1 - \beta)(1 + \beta)(2 + \beta) > 0.$$
Because the zeros of the analytic function $S(\theta)$ are isolated, choose a small product box $I_u \times (0, y_0) \times I_\theta \times I_\phi \subset U_{\mathrm{int}}$ on which $|e^{i\bar{\omega} u}\overline{S(\theta)}| \ge c_0 > 0$ and the total complex phase variation of $e^{i\bar{\omega} u - 2 i \phi_{\mathrm{o}}}\overline{S(\theta)}$ is at most $\pi/6$. Choose $\delta \in (0, 1/2)$ with $|\sigma|\ln(1 + \delta) \le \pi/6$. Pick nonnegative bump functions $\eta_0 \in C_c^\infty((1, 1 + \delta))$ with $\int \eta_0 = 1$ and $\eta_\perp \in C_c^\infty(I_u \times I_\theta \times I_\phi)$ with $\int \eta_\perp = 1$, and set $\chi_\varepsilon(u, y, \theta, \phi_{\mathrm{o}}) := \eta_0(y/\varepsilon)\eta_\perp(u, \theta, \phi_{\mathrm{o}}) \in C_c^\infty(U_{\mathrm{int}})$ for $0 < \varepsilon < y_0/2$. On $\mathrm{supp}(\chi_\varepsilon)$, the phase of $y^{-i\sigma} e^{i\bar{\omega} u - 2 i \phi_{\mathrm{o}}}\overline{S(\theta)}$ varies by at most $\pi/6 + \pi/6 = \pi/3$, so projection onto its central phase has factor $\ge \cos(\pi/3) = 1/2$. Substituting $y = \varepsilon s$ ($s \in [1, 1 + \delta]$) gives
$$\int_1^{1+\delta} (\varepsilon s)^{\beta_{\mathrm{grav}} - 2} \eta_0(s)\,\varepsilon\,ds = \varepsilon^{\beta_{\mathrm{grav}} - 1}\int_1^{1+\delta} s^{\beta_{\mathrm{grav}} - 2}\eta_0(s)\,ds,$$
while $\|\nabla\chi_\varepsilon\|_{L^2}^2 = \int \varepsilon^{-2}\eta_0'(s)^2 \eta_\perp^2\,\varepsilon\,ds + O(\varepsilon)$, so $\|\chi_\varepsilon\|_{H^1(U_{\mathrm{int}})} \le C_2 \varepsilon^{-1/2}$. Therefore
$$\frac{\left|\int_{U_{\mathrm{int}}} \Psi_0[h_0]\,\chi_\varepsilon\,dV\right|}{\|\chi_\varepsilon\|_{H^1(U_{\mathrm{int}})}} \ge c_3 \varepsilon^{\beta_{\mathrm{grav}} - 1/2} - C_3 \varepsilon^{3/2} \xrightarrow{\varepsilon \to 0^+} +\infty$$
because $\beta_{\mathrm{grav}} < 1/2$. Thus $\|\Psi_0[h_0]\|_{H^{-1}(U_{\mathrm{int}})} = +\infty$.
```{=latex}
\end{proof}
```

## Non-cancellation and Baire/Haar genericity {#sec.baire}

```{=latex}
\begin{lemma}[non-cancellation by pure-gauge and linearized Kerr-de Sitter modes]\label{lem:noncancel}
```
For every linearized diffeomorphism $\mathcal{L}_\xi g$ and every stationary perturbation $h_{\mathrm{KdS}} \in \mathrm{span}\{\partial_M g, \partial_a g, \partial_\Lambda g\}$, $\|\Psi_0[h_0 + \mathcal{L}_\xi g + h_{\mathrm{KdS}}]\|_{H^{-1}(U_{\mathrm{int}})} = +\infty$.
```{=latex}
\end{lemma}
```

<!-- statement
id: lem-noncancel
label: PROVED
-->

```{=latex}
\begin{proof}
```
By the Stewart-Walker lemma, $\Psi_0[\mathcal{L}_\xi g] \equiv 0$. By Lemma \ref{lem:charts}(1), the outgoing-chart metric $g_{\mathrm{out}}(u, r, \theta, \phi_{\mathrm{o}}; M, a, \Lambda)$ is real-analytic in $(M, a, \Lambda, u, r, \theta, \phi_{\mathrm{o}})$ across $\mathcal{CH}_R^+$. Hence $h_{\mathrm{KdS}}$ and its Kinnersley Weyl scalar $\Psi_0[h_{\mathrm{KdS}}]$ are smooth on $\overline{U}$, contributing at most $O(\varepsilon^{3/2})$ to the pairing ratio in Lemma \ref{lem:weyl}.
```{=latex}
\end{proof}
```

```{=latex}
\begin{proof}[Proof of Theorem \ref{thm:generic}]
```
The real Fréchet space $\mathcal{X}_{\mathrm{Ein}}(\Sigma_0)$ of smooth real constraint-satisfying linearized vacuum Einstein Cauchy data on $\Sigma_0$ is a closed linear subspace of $C^\infty(\Sigma_0) \times C^\infty(\Sigma_0)$, hence completely metrizable. For each $f \in \mathcal{X}_{\mathrm{Ein}}(\Sigma_0)$, let $h_f \in C^\infty(\mathcal{D}; S^2 T^*\mathcal{D})$ be the unique smooth solution of the linearized harmonic/DeTurck-gauge vacuum Einstein hyperbolic system on $\mathcal{D}$ ([Wa2, Theorem 10.1.2], [BGP, Theorem 3.2.11]), which propagates the linearized constraints and solves $\mathcal{E} h_f = 0$.

1. For the datum $f_0$ of $h_0$ from Lemma \ref{lem:hertz}, uniqueness modulo linearized diffeomorphisms implies $h_{f_0} - h_0 = \mathcal{L}_\xi g$ on $\mathcal{D}$, so $\Psi_0[h_{f_0}] \equiv \Psi_0[h_0]$ by Stewart-Walker. Parts 1 and 2 of Theorem \ref{thm:generic} follow immediately from Lemmas \ref{lem:weyl} and \ref{lem:noncancel}.
2. Fix a box $U$ around $p \in \mathcal{CH}_0$ as in Lemma \ref{lem:past}, and set $V(U) := \{f \in \mathcal{X}_{\mathrm{Ein}}(\Sigma_0) : \|\Psi_0[h_f]\|_{H^{-1}(U_{\mathrm{int}})} < \infty\}$. Then $V(U)$ is a linear subspace and $f_0 \notin V(U)$, so $V(U)$ is proper. By definition, $\|\Psi_0[h_f]\|_{H^{-1}(U_{\mathrm{int}})} = \sup \{|\int_{U_{\mathrm{int}}} \Psi_0[h_f]\,\chi\,dV| : \chi \in C_c^\infty(U_{\mathrm{int}}),\, \|\chi\|_{H^1(U_{\mathrm{int}})} \le 1\}$. For each test $\chi \in C_c^\infty(U_{\mathrm{int}})$, $J^-(\mathrm{supp}(\chi)) \cap \{\tau_0 \ge 0\}$ is compact in $D^+(\Sigma_0)$ by Lemma \ref{lem:past}, so standard symmetric-hyperbolic energy estimates imply that $f \mapsto |\int_{U_{\mathrm{int}}} \Psi_0[h_f]\,\chi\,dV|$ is continuous on $\mathcal{X}_{\mathrm{Ein}}(\Sigma_0)$. As a pointwise supremum of continuous functionals, $f \mapsto \|\Psi_0[h_f]\|_{H^{-1}(U_{\mathrm{int}})}$ is lower semicontinuous, each sublevel set $F_M(U) := \{f : \|\Psi_0[h_f]\|_{H^{-1}(U_{\mathrm{int}})} \le M\}$ is closed, and $V(U) = \bigcup_{M=1}^\infty F_M(U)$. Since $V(U)$ is a proper subspace, each $F_M(U)$ has empty interior, so $V(U)$ is meager. Furthermore, for any $f \in \mathcal{X}_{\mathrm{Ein}}(\Sigma_0)$, the affine line $s \mapsto f + s f_0$ intersects $V(U)$ in at most one point, so $V(U)$ is Borel and Haar null.
3. Because $\mathcal{CH}_0$ is second countable, choose a countable family $\{U_i\}_{i \ge 1}$ of boxes as in Lemma \ref{lem:past} such that every neighborhood of every $p \in \mathcal{CH}_0$ contains some $U_i$. Setting $\mathcal{G} := \mathcal{X}_{\mathrm{Ein}}(\Sigma_0) \setminus \bigcup_{i=1}^\infty V(U_i)$, Baire's category theorem yields that $\mathcal{G}$ is a dense $G_\delta$ set, and a countable union of Haar-null sets is Haar null, so $\mathcal{G}$ is Haar conull. Every $f \in \mathcal{G}$ satisfies $\|\Psi_0[h_f]\|_{H^{-1}(U_{\mathrm{int}})} = +\infty$ on every neighborhood $U$ of every $p \in \mathcal{CH}_0$, ruling out any $H^1_{\mathrm{loc}}$ metric extension in any gauge. Finally, if $\Sigma \supset \Sigma_0$ admits a continuous linear right inverse $E : \mathcal{X}_{\mathrm{Ein}}(\Sigma_0) \to \mathcal{X}_{\mathrm{Ein}}(\Sigma)$ for restriction, then $E(f_0)$ lies outside the preimage of $V(U_i)$ and the same continuity, meagerness, and Haar-nullness argument holds on $\mathcal{X}_{\mathrm{Ein}}(\Sigma)$; in the unconstrained Hertz-potential Fréchet space, Seeley's extension theorem [S] supplies $E$ unconditionally.

This completes the proof of all three parts of Theorem \ref{thm:generic}.
```{=latex}
\end{proof}
```

# Concluding remarks {#sec.end}

For spin-$2$ gravitational perturbations on subextremal Kerr-de Sitter black holes, the combination of directed-rounding interval certification and covariant Hertz-potential reconstruction proves that fourteen mode branches are free of unstable modes in $\mathrm{Im}\,\omega \ge 0$ on narrow two-dimensional boxes around $(1/2, 3/50)$, that a continuous $m = 2$ gravitational quasinormal mode branch with $\beta_{\mathrm{grav}} < 1/2$ and nonvanishing Cauchy-horizon connection coefficient $W_{\mathrm{CH}}$ persists across $a/M \in [0.05148640814, 0.6264235692]$ at $\Lambda M^2 = 3/50$ and on two thin two-dimensional open Cartesian rectangles, and that generic smooth real linearized vacuum Einstein Cauchy data blow up in $H^1_{\mathrm{loc}}$ across the controlled right Cauchy horizon in every gauge.

The scope of each theorem is bounded explicitly. Theorem \ref{thm:modes} certifies fourteen individual branches on small boxes rather than all $(\ell, m)$ uniformly, and excludes the separate $\omega = 0$ stationary/gauge classification sector; unconditional all-$(\ell, m)$ mode stability remains open. Theorem \ref{thm:scc1d} certifies a branch on $a/M \in [0.05148640814, 0.6264235692]$ with $\beta_{\mathrm{grav}} < 0.03473$ (neither certifying a connected branch bridge down to $a = 0$ nor approaching extremality), while Theorem \ref{thm:scc2d} covers two thin open rectangles in $(a/M, \Lambda M^2)$; uniqueness in both theorems is within the certified moving Newton-Kantorovich tubes (with $|W_{\mathrm{CH}}|$ defined in the step-normalized symmetric Frobenius basis at $r_{\mathrm{m}}$). Theorem \ref{thm:generic} treats linearized vacuum Einstein perturbations with explicit non-cancellation of pure-gauge and $\mathrm{span}\{\partial_M g, \partial_a g, \partial_\Lambda g\}$ perturbations; full nonlinear gravitational strong cosmic censorship on Kerr-de Sitter remains open.

# Code and data {#sec.code .unnumbered}

The code and data are archived at https://github.com/mik-tf/kerr-ds-spin2-scc (DOI: 10.5281/zenodo.25620868).

The archive contains:

- `code/kds_spin2_cert.c`, `code/kds_spin2_scc_cert.c`, and `code/kds_spin2_scc_2d.c`, the three C99 directed-rounding interval programs behind Theorems \ref{thm:modes}, \ref{thm:scc1d}, and \ref{thm:scc2d};
- `code/link_check.py`, which verifies the $19$ exact hexadecimal forward joins of Theorem \ref{thm:scc1d} in exact `Decimal` upward-rounded arithmetic;
- `verify_spin2_reconstruction.py` and `verify_mpmath.py` (in `code/`), which verify all symbolic Kerr-de Sitter metric, tetrad, Teukolsky-Starobinsky, and symmetry identities, `mpmath.iv` Chebyshev-Hermite constants, and $50$-digit QNM cross-checks;
- `code/replay01_p2.sh`, `code/replay02_scc_p2.sh`, `code/replay03_2d.sh`, and `code/replay_spot.sh`, together with `code/make_figures.py` and `code/make_intro_figure.py`;
- `results/`, containing all $47$ paired `-O0 == -O2` certified and sabotage outputs, `results/link_check.txt`, `results/verify_spin2_reconstruction.txt`, `results/verify_mpmath.txt`, `results/binary_audit_p2.txt`, and `results/SHA256SUMS`.

All three C99 certifiers were compiled with GCC 13.3.0 on x86-64 using `-std=c99 -fno-fast-math -ffp-contract=off -frounding-math -mno-fma -fno-builtin` with zero `libm` dependency. Binary disassembly confirms zero FMA, hardware square-root, or x87 instructions, and SHA-256 comparison confirms byte-identical `-O0 == -O2` outputs across all $47$ paired runs.

# Use of AI {#sec.ai .unnumbered}

Claude (Anthropic), Gemini (Google) and Grok (xAI) were used in December 2026, under the author's direction, for exploratory computation, derivations, code, figures, checks, literature search and drafting.

# References {#sec.references .unnumbered}

[AAB] S. Aksteiner, L. Andersson, T. Bäckdahl, *New identities for linearized gravity on the Kerr spacetime*, Phys. Rev. D 99 (2019), 044043, [arXiv:1601.06084](https://arxiv.org/abs/1601.06084).

[AABKW] S. Aksteiner, L. Andersson, T. Bäckdahl, I. Khavkine, B. F. Whiting, *Compatibility complex for black hole spacetimes*, Commun. Math. Phys. 384 (2021), 1585-1614, [arXiv:1910.08756](https://arxiv.org/abs/1910.08756).

[Ar] B. Araneda, *Symmetry operators and decoupled equations for linear fields on black hole spacetimes*, Class. Quantum Grav. 34 (2017), 035002, [arXiv:1610.00736](https://arxiv.org/abs/1610.00736).

[BGP] C. Baer, N. Ginoux, F. Pfaeffle, *Wave equations on Lorentzian manifolds and quantization*, European Mathematical Society (2007), [arXiv:0806.1036](https://arxiv.org/abs/0806.1036).

[CCDHJ] V. Cardoso, J. L. Costa, K. Destounis, P. Hintz, A. Jansen, *Quasinormal modes and strong cosmic censorship*, Phys. Rev. Lett. 120 (2018), 031103, [arXiv:1711.10502](https://arxiv.org/abs/1711.10502).

[Chr] D. Christodoulou, *The formation of black holes in general relativity*, European Mathematical Society (2009), [arXiv:0805.3880](https://arxiv.org/abs/0805.3880).

[CT] M. Casals, R. Teixeira da Costa, *Hidden spectral symmetries and mode stability of subextremal Kerr(-de Sitter) black holes*, Commun. Math. Phys. 394 (2022), 797-832, [arXiv:2105.13329](https://arxiv.org/abs/2105.13329).

[D1] S. Dyatlov, *Quasi-normal modes and exponential energy decay for the Kerr-de Sitter black hole*, Commun. Math. Phys. 306 (2011), 119-163, [arXiv:1003.6128](https://arxiv.org/abs/1003.6128).

[D2] S. Dyatlov, *Asymptotic distribution of quasi-normal modes for Kerr-de Sitter black holes*, Ann. Henri Poincaré 13 (2012), 1101-1166, [arXiv:1101.1260](https://arxiv.org/abs/1101.1260).

[DERS] O. J. C. Dias, F. C. Eperon, H. S. Reall, J. E. Santos, *Strong cosmic censorship in de Sitter space*, Phys. Rev. D 97 (2018), 104060, [arXiv:1801.09694](https://arxiv.org/abs/1801.09694).

[DRS] O. J. C. Dias, H. S. Reall, J. E. Santos, *Strong cosmic censorship: taking the rough with the smooth*, J. High Energy Phys. 2018, no. 10, 001, [arXiv:1808.02895](https://arxiv.org/abs/1808.02895).

[DSR] M. Dafermos, Y. Shlapentokh-Rothman, *Rough initial data and the strength of the blue-shift instability on cosmological black holes with $\Lambda > 0$*, Class. Quantum Grav. 35 (2018), 195010, [arXiv:1805.08764](https://arxiv.org/abs/1805.08764).

[GHZ] S. R. Green, S. Hollands, P. Zimmerman, *Teukolsky formalism for nonlinear Kerr perturbations*, Class. Quantum Grav. 37 (2020), 075001, [arXiv:1908.09095](https://arxiv.org/abs/1908.09095).

[H] P. Hintz, *Mode stability and shallow quasinormal modes of Kerr-de Sitter black holes away from extremality*, J. Eur. Math. Soc. 27 (2025), 4891-4996, [arXiv:2112.14431](https://arxiv.org/abs/2112.14431).

[H2] P. Hintz, *Mode stability for the Klein-Gordon equation on subextremal Kerr-de Sitter spacetimes*, preprint (2026), [arXiv:2608.25868](https://arxiv.org/abs/2608.25868).

[HE] S. W. Hawking, G. F. R. Ellis, *The large scale structure of space-time*, Cambridge University Press (1973).

[HV] P. Hintz, A. Vasy, *The global non-linear stability of the Kerr-de Sitter family of black holes*, Acta Math. 220 (2018), 1-206, [arXiv:1606.04014](https://arxiv.org/abs/1606.04014).

[S] R. T. Seeley, *Extension of $C^\infty$ functions defined in a half space*, Proc. Amer. Math. Soc. 15 (1964), 625-626, doi:10.1090/S0002-9939-1964-0165392-8.

[Te] S. A. Teukolsky, *Perturbations of a rotating black hole. I. Fundamental equations for gravitational, electromagnetic, and neutrino-field perturbations*, Astrophys. J. 185 (1973), 635-647, doi:10.1086/152444.

[V] A. Vasy, S. Dyatlov, *Microlocal analysis of asymptotically hyperbolic and Kerr-de Sitter spaces*, main text by A. Vasy and appendix by S. Dyatlov, Invent. Math. 194 (2013), 381-513, [arXiv:1012.4391](https://arxiv.org/abs/1012.4391).

[Wa] R. M. Wald, *Construction of solutions of gravitational, electromagnetic, or other perturbation equations from solutions of decoupled equations*, Phys. Rev. Lett. 41 (1978), 203-206, doi:10.1103/PhysRevLett.41.203.

[Wa2] R. M. Wald, *General relativity*, University of Chicago Press (1984).

[Z] A. Zhidenko, *Quasi-normal modes of Schwarzschild-de Sitter black holes*, Class. Quantum Grav. 21 (2004), 273-280, [gr-qc/0307012](https://arxiv.org/abs/gr-qc/0307012).
