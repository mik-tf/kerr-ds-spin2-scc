---
title: 'Gravitational ripples at the inner horizon of spinning black holes'
description: "An introduction, almost without equations, to a computer-assisted proof that linearized gravitational waves become infinitely steep at the inner horizon of spinning black holes in an expanding universe, and that fourteen gravitational mode branches have no unstable growing tones on tiny parameter boxes."
author: "Michaël Perreault"
date: "2026-12-25"
format: "article"
toc: false
mainfont: "Latin Modern Roman"
monofont: "Latin Modern Mono"
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "Gravitational ripples at the inner horizon"
header-includes:
  - |
    ```{=latex}
    \usepackage{float}\floatplacement{figure}{H}
    ```
---

**Abstract.** Gravitational waves inside a spinning black hole race toward a hidden inner boundary where Einstein's equations normally lose the power to predict the future, testing whether gravity destroys that boundary before any observer can cross it. In an expanding universe, whether nature rescues determinism depends on a contest between two rates: how fast gravitational ripples fade outside the black hole, and how violently the inner horizon squeezes them as they fall in. This introduction explains, almost without equations, how a computer-assisted proof tracks a slowly fading gravitational tone across a broad range of spins up to $0.6264$ (and across two thin two-dimensional parameter rectangles), verifies fourteen gravitational harmonic branches against growing instabilities on tiny parameter boxes around spin one half, and turns that slow tone into a proof that generic smooth linearized gravitational perturbations cannot cross the inner horizon with finite slope energy. Extending strong cosmic censorship to the full nonlinear Einstein equations remains open. It accompanies the research paper *Spin-2 gravitational Teukolsky mode stability for fourteen branches and linearized strong cosmic censorship on Kerr-de Sitter black holes*.

**Keywords.** Kerr-de Sitter black hole; gravitational waves; Cauchy horizon; strong cosmic censorship; computer-assisted proof; introductory text.

*Version 1.0.1, 2026-12-25. DOI: [10.5281/zenodo.25620868](https://doi.org/10.5281/zenodo.25620868). This text is licensed under CC BY 4.0.*

# Three horizons and a race against determinism {#sec.horizons .unnumbered}

Physics rests on prediction. Give Einstein's equations the shape and motion of space at one instant, and they determine the future. Almost everywhere in general relativity, this rule holds without exception. The famous threat to it hides deep inside a spinning black hole.

In a universe whose expansion accelerates, described by a positive **cosmological constant** $\Lambda$, a spinning black hole is a **Kerr-de Sitter black hole**. It has three concentric horizons. Far outside lies the **cosmological horizon**, beyond which cosmic expansion carries light away faster than it can return. Closer in sits the **event horizon**, the point of no return of the black hole itself. Deep inside lies a third surface, the **Cauchy horizon**, named after Augustin-Louis Cauchy.

Up to the Cauchy horizon, everything that happens is uniquely fixed by the initial state outside and near the black hole. Beyond it, the equations cease to choose a single future. **Strong cosmic censorship**, proposed by Roger Penrose, conjectures that this breakdown never actually occurs in nature: tiny realistic ripples should amplify as they pile up at the Cauchy horizon, turning it into a physical barrier rather than a smooth doorway.

# Fading outside against squeezing inside {#sec.contest .unnumbered}

In a universe with zero cosmological constant, ripples outside a black hole die away slowly, so the inward amplification easily overwhelms them. When $\Lambda > 0$, however, ripples also leak out across the cosmological horizon and decay exponentially fast. This creates a sharp race between two rates:

- the **fading rate** of a black hole's ringing tones, called **quasinormal modes**, and
- the **surface gravity** of the Cauchy horizon, which measures how strongly infalling waves are blueshifted and squeezed.

The outcome is governed by their quotient
$$\beta_{\mathrm{grav}} = \frac{\text{fading rate of the gravitational tone}}{\text{surface gravity of the Cauchy horizon}} .$$
Near the Cauchy horizon at radial distance $y$, the dangerous part of a gravitational metric ripple behaves roughly like $y^{\beta_{\mathrm{grav}}}$, while its radial slope behaves like $y^{\beta_{\mathrm{grav}} - 1}$. When $\beta_{\mathrm{grav}} < 1/2$, the square of that slope behaves like $y^{2\beta_{\mathrm{grav}} - 2}$, whose integral all the way to $y = 0$ diverges to infinity. In the sense formulated by Christodoulou [Chr09], a perturbation whose slope energy blows up in $H^1_{\mathrm{loc}}$ cannot cross the Cauchy horizon as a physically admissible weak solution of the field equations.

![How the quotient governs the slope energy at the inner horizon. When the quotient is $0.25$ (below $1/2$), the ripple arrives with an infinitely steep edge and its accumulated slope energy grows without limit as the distance to the horizon shrinks. When the quotient is $0.75$, the slope energy remains finite.](figures/edge.png){width=94%}

This threshold at one half is sharp for a single tone, and the next step is to handle the extra complexity of true gravitational waves.

# Why gravity is harder than a scalar wave {#sec.gravity .unnumbered}

Earlier work tested this picture with a simplified scalar wave, which ignores polarization and spin. Real gravitational waves in general relativity have spin weight $2$: they stretch and squeeze spacetime transversely. Their evolution obeys the **Teukolsky equation**, which couples the radial motion of the wave to an angular problem that changes with every frequency and spin.

Even more delicately, proving that a gravitational mode blows up requires knowing two things at once. First, no growing unstable mode should spoil the background spacetime in the first place. Second, the slowly fading tone that causes the blow-up must actually carry a nonzero singular piece at the Cauchy horizon, and nothing in the mathematical reconstruction of a genuine linearized metric perturbation from a Teukolsky scalar may cancel that blow-up or hide behind a coordinate choice.

# What the computer certifies {#sec.cert .unnumbered}

A numerical calculation in ordinary floating-point arithmetic can suggest an answer, as Dias, Eperon, Reall and Santos [Dia18] did with striking evidence, but rounding errors and discrete sampling cannot prove a theorem across continuous intervals of black hole parameters. The research paper replaces sampling by **directed-rounding interval arithmetic** in C99: every real number is replaced by an upper and lower bound, rounded outward at every arithmetic operation so the true mathematical value can never escape.

![Certified bounds on the gravitational quotient $\beta_{\mathrm{grav}}(a)$ across the continuous spin interval $a/M \in [0.051487,\, 0.626423]$ at $\Lambda M^2 = 3/50$. Each blue box encloses one parameter patch; all $80$ linked patches stay below $0.03473$, far under the threshold $1/2$.](figures/beta_gravity.png){width=94%}

The certified results cover three complementary pieces:

1. **No unstable modes on fourteen branches in tiny boxes.** Around spin $a/M = 1/2$ and cosmological constant $\Lambda M^2 = 3/50$, an analytic result of Casals and Teixeira da Costa [Cas22] already rules out growing gravitational modes everywhere except inside a finite frequency disk and a real superradiant interval. Using interval winding-number integration around a rectangle enclosing that entire remaining window, the program certifies winding number zero for seven positive harmonic branches ($m = 1, \dots, 5$), and an exact conjugation symmetry reflects the result to seven negative branches, giving fourteen certified branches on three narrow two-dimensional parameter boxes.
2. **A continuous slow gravitational branch across spin and parameter rectangles.** Using $80$ linked Chebyshev patches in $20$ contiguous segments, the program certifies a continuous $m = 2$ gravitational quasinormal mode branch across $a/M \in [0.051487,\, 0.626423]$ at $\Lambda M^2 = 3/50$, with $\beta_{\mathrm{grav}} < 0.03473 \ll 1/2$ and Cauchy-horizon connection coefficient $|W_{\mathrm{CH}}| > 0.01916$ everywhere. A two-dimensional extension certifies the same inequalities on two thin open Cartesian rectangles in $(a/M, \Lambda M^2)$ around $a/M \approx 0.26$ and $a/M \approx 0.50$.
3. **Byte-identical reproducibility.** All $47$ certified runs and adversarial sanity checks produce bit-for-bit identical output at optimization levels `-O0` and `-O2` without calling external math libraries.

Taken together, these three components yield a verifiable certificate that feeds directly into the analytical blow-up proof.

# From one gravitational tone to almost all smooth data {#sec.generic .unnumbered}

A single pure mode grows exponentially if followed backward in time toward the past. To obtain realistic smooth initial data on a compact spacelike slice that crosses both the event and cosmological horizons, the proof smoothly cuts off the Teukolsky mode outside a controlled region whose domain of dependence still contains a nonempty open piece of the right Cauchy horizon.

From that smooth cutoff scalar, an exact covariant operator identity reconstructs a smooth, real, compactly supported perturbation of the linearized vacuum Einstein equations satisfying all constraint equations identically. Because the Teukolsky-Starobinsky radial derivative raises the singular radial exponent into a $y^{\beta_{\mathrm{grav}} - 2}$ blow-up in the gauge-invariant extreme Weyl curvature scalar $\Psi_0$, no coordinate transformation (linearized diffeomorphism) and no stationary parameter variation of mass, spin, or cosmological constant can cancel the divergence. Pairing against rescaled smooth test functions proves that $\Psi_0$ is not in $H^{-1}_{\mathrm{loc}}$, so the metric perturbation admits no $H^1_{\mathrm{loc}}$ extension across the Cauchy horizon in any gauge. A Baire category and Haar-nullness argument then lifts this single example to a dense $G_\delta$ and Haar-conull set of smooth real vacuum Einstein Cauchy data.

# Honest limits of the proof {#sec.limits .unnumbered}

Every piece of the theorem has an explicit boundary. Mode stability is certified only for fourteen branches on three tiny boxes around $(1/2, 3/50)$, not across all spherical harmonics or all spins. The continuous gravitational strong cosmic censorship interval reaches spin $a/M = 0.626423$, well short of the extremal spin limit, and the two-dimensional rectangles are thin regions in parameter space. Finally, the blow-up theorem governs linearized gravitational perturbations on a fixed Kerr-de Sitter background; extending strong cosmic censorship to the full nonlinear Einstein equations remains open.

# Use of AI {#sec.ai .unnumbered}

Claude (Anthropic), Gemini (Google) and Grok (xAI) were used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {#sec.read .unnumbered}

This introductory text accompanies *Spin-2 gravitational Teukolsky mode stability for fourteen branches and linearized strong cosmic censorship on Kerr-de Sitter black holes*, by Michaël Perreault, published with its code and data at <https://github.com/mik-tf/kerr-ds-spin2-scc>.

# References {#sec.references .unnumbered}

**[Cas22]** M. Casals, R. Teixeira da Costa, *Hidden spectral symmetries and mode stability of subextremal Kerr(-de Sitter) black holes*, Commun. Math. Phys. 394 (2022), 797-832, arXiv:2105.13329.

**[Chr09]** D. Christodoulou, *The formation of black holes in general relativity*, European Mathematical Society (2009), arXiv:0805.3880.

**[Dia18]** O. J. C. Dias, F. C. Eperon, H. S. Reall, J. E. Santos, *Strong cosmic censorship in de Sitter space*, Phys. Rev. D 97 (2018), 104060, arXiv:1801.09694.
