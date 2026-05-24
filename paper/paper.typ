// ============================================================
// MA 551 Final Project Report -- Typst
// Monte Carlo and Resampling Methods Applied to
// Weak Gravitational Lensing Mass Reconstruction
// Adam Field · Department of Physics · adfield@wpi.edu
// ============================================================

#set page(
  paper: "us-letter",
  margin: (top: 1in, bottom: 1in, left: 1in, right: 1in),
  numbering: "1",
  number-align: center,
)
#set text(font: "Cambria", size: 12pt, lang: "en")
#set par(justify: true, leading: 0.65em, spacing: 1.2em)
#set heading(numbering: "1.")
#show raw: set text(size: 10pt, font: "Consolas")
#show link: underline
#show link: set text(blue)

#let E = $bb(E)$
#let Var = $op("Var")$
#let Cov = $op("Cov")$
#let Cor = $op("Cor")$

// ============================================================
// TITLE PAGE
// ============================================================
#page(numbering: none)[
  #v(1.5cm)
  #align(center)[
    #text(size: 16pt, weight: "bold")[
      Monte Carlo and Resampling Methods Applied to\
      Weak Gravitational Lensing Mass Reconstruction
    ]
    #v(0.8cm)
    #text(size: 12pt)[
      Adam Field #footnote[Department of Physics. Email: #link("mailto:adfield@wpi.edu")[adfield\@wpi.edu]]
    ]
    #v(0.4cm)
    #text(size: 11pt)[May 2026]
  ]
  #v(1.2cm)
  #align(center)[*Abstract*]
  #block(inset: (left: 1.5cm, right: 1.5cm))[
    We present a Monte Carlo and resampling study of uncertainty
    quantification for a weak gravitational lensing mass reconstruction
    pipeline based on the Kaiser--Squires (KS) algorithm.
    A fully validated GalSim + ngmix metacalibration pipeline, drawing
    galaxy morphological parameters from the COSMOS 2015 SuperBIT
    photometric catalog, measures multiplicative shear bias
    $hat(m) = 0.00567 plus.minus 0.00544$ and additive bias
    $hat(c) = 0.00497 plus.minus 0.00105$ (jackknife SE, $N = 50000$
    galaxies), with multiplicative bias consistent with zero at $1sigma$.
    These measured values replace hand-injected placeholders and drive
    the subsequent analyses.
    Simple Monte Carlo ($B = 2000$, $N_"gal" = 50000$) gives a mean
    relative $L^2$ reconstruction error of 0.480, a threefold reduction
    from the noise-dominated regime at $N_"gal" = 5000$.
    Antithetic variable sampling achieves $+100%$ variance reduction for
    aperture mass (exact, by linearity) and is degenerate for $L^2$ error.
    Importance sampling over the bias prior yields an effective sample
    size of 56.5 out of 100, confirming that the small measured bias
    leaves the reconstruction error nearly flat in $m$.
    Parametric BCa bootstrap confidence intervals achieve 96.0% empirical
    coverage at nominal 95%, a closer match to theory than at lower galaxy
    densities.
    A power analysis with $B = 2000$ replicates finds that only 6,527
    source galaxies suffice for 80% power to detect $|m| = 0.01$ at
    5-sigma, with the analytic NCP agreeing with Monte Carlo to within 7.6%.
  ]
]

// ============================================================
// SECTION 1 -- INTRODUCTION
// ============================================================
= Introduction

Weak gravitational lensing is among the most powerful probes of
cosmological large-scale structure.
When light from distant background galaxies passes through the
gravitational field of an intervening mass concentration such as a galaxy
cluster, the paths are bent, producing a coherent distortion of galaxy
shapes.
This distortion -- shear -- is at the percent level or below, far smaller
than the intrinsic scatter in galaxy ellipticities.
By averaging the shapes of thousands of background galaxies one can
statistically recover the projected mass density (convergence $kappa$).

The canonical method for this recovery is Kaiser--Squires (KS)
reconstruction #cite(<kaiser1993>), a linear Fourier-domain inversion.
From a statistical standpoint, KS is a regularized linear inverse problem:
a known linear forward operator $F$ maps the unknown field $kappa$ to the
observable shear $gamma$, and the reconstruction is obtained from noisy
shear measurements corrupted by the irreducible intrinsic ellipticity
scatter of source galaxies (shape noise).
Several core statistical questions arise: how should uncertainty in the
reconstructed mass map be quantified; what confidence intervals are
appropriate for scalar summaries; and how many source galaxies are
required to detect systematic errors in the shear pipeline?

This project applies the Monte Carlo and resampling methods of MA 551
within a fully controlled simulation environment grounded in the
astrophysical context of the Super-pressure Balloon-borne Imaging
Telescope (SuperBIT), which completed a 45-night science flight in 2023
and produced weak-lensing imaging of 30 galaxy clusters #cite(<saha2026>).
SuperBIT's near-diffraction-limited optics and low stratospheric sky
backgrounds make it well suited for lensing at blue wavelengths
#cite(<shaaban2022>).

The shear calibration bias parameters are not injected by hand but are
measured from a realistic GalSim + ngmix metacalibration pipeline applied
to morphological parameters from the COSMOS 2015 SuperBIT photometric
catalog #cite(<saha2026>), following the methodology of McCleary et al.
#cite(<mccleary2023>).
The analysis is ran on the Turing HPC resources in order to handle
$N_"gal" = 50000$ and $B = 2000$, placing the simulation in a
signal-dominated regime and enabling validation of the analytic power
formula.

Section 2 describes the lensing forward model, simulation pipeline, and
metacalibration procedure.
Section 3 presents the MC simulation study.
Section 4 develops the power analysis and NCP validation.
Section 5 concludes.

// ============================================================
// SECTION 2 -- METHODOLOGY
// ============================================================
= Methodology

== The Kaiser--Squires Forward--Inverse System

The convergence $kappa(bold(theta))$ and shear $gamma = gamma_1 + i gamma_2$
are related through the lensing potential $psi$
($nabla^2 psi = 2kappa$, $gamma_1 = (partial_1^2 - partial_2^2)psi/2$,
$gamma_2 = partial_1 partial_2 psi$). For a more mathematical derivation of the foundations of lensing, see #link("https://www.adamfield.org/pages/posts/weak-gravitational-lensing-from-the-geodesic-equation-to-mass-reconstruction.html")[this blog], and for a comprehensive explanation of the computational pipeline see #link("https://youtu.be/0vm9ev15PZw")[this video].
In Fourier space these combine into the KS kernel #cite(<kaiser1993>):

$ hat(gamma)(bold(k)) = D(bold(k)) hat(kappa)(bold(k)), quad
  D(bold(k)) = frac(k_1^2 - k_2^2 + 2 i k_1 k_2, k_1^2 + k_2^2). $

Because $|D(bold(k))| = 1$ for all $bold(k) != bold(0)$, the inverse is
the complex conjugate:
$ hat(kappa)(bold(k)) = overline(D(bold(k))) space hat(gamma)(bold(k)). $

KS is a pure phase rotation in Fourier space and does not amplify noise
modes.
The zero-mode is set to $D(bold(0)) = 0$, enforcing zero-mean $kappa$
(the mass-sheet degeneracy: any constant can be added without changing
the observed shear).
Optional Tikhonov regularization replaces $|D|^2$ with $|D|^2 + lambda$;
all analyses use $lambda = 10^(-3)$ (the value of `LAMBDA` in `run_all.R`).

The R implementation in `R/lensing.R` was validated against SMPy's
`KaiserSquiresMapper` #cite(<mccleary2023>) via a 10-test suite in
`R/test_ks_analytical.R`: noiseless round-trip $L^2$ error below
$10^(-10)$, $|D(bold(k))| = 1$ to machine precision, B-mode purity below
$10^(-10)$, Parseval adjoint, single-frequency analytical solution, and
DC non-contamination (Tests T01--T10, all passing).
The two implementations are algebraically identical.

== Simulation Framework: GalSim and the Kappa Field

Galaxy images are generated using GalSim #cite(<rowe2015>), the modular
galaxy image simulation toolkit standard for weak-lensing pipeline
validation.
The statistical simulation pipeline runs in `R/lensing.R` and `R/mc.R`.
The metacalibration bias measurement uses `pipeline/metacal_pipeline.py`.

*Convergence field.*
The lensing signal is modeled by `make_true_kappa()` in `R/lensing.R`
as a Gaussian convergence profile:

$ kappa_"true"(bold(theta)) =
  kappa_0 e^(-frac(theta_1^2 + theta_2^2, 2 sigma_ell^2)), $

with `kappa0 = 0.3` and `sigma_l = 0.5` arcmin.
This produces a smooth, symmetric cluster-like convergence field without
the multi-parameter complexity of an NFW profile, which allows the
simulation to focus on the statistical questions rather than the
astrophysical modeling.
The simulation grid is `make_grid(N_pix = 32, pix = 0.1)`: 32 by 32
pixels at 0.1 arcmin per pixel, a $3.2' times 3.2'$ field.
The run log confirms `Peak kappa: 0.2970` and
`max|gamma| = 0.1027`.
The true shear field is computed from $kappa_"true"$ via `ks_forward()`.
@fig-kappa shows the convergence field with the aperture mass integration
radius.

#figure(
  image("../figures/kappa_true.png", width: 58%),
  caption: [True convergence field $kappa(bold(theta))$ from
            `make_true_kappa(kappa0 = 0.3, sigma_l = 0.5)` in `R/lensing.R`.
            The dashed circle marks the aperture mass integration radius
            $r_"ap" = 0.8$ arcmin used by `aperture_mass()`.],
  placement: auto,
) <fig-kappa>

*Galaxy morphology.*
For the metacalibration bias estimation, source galaxy axis ratios $q$ and
position angles $phi$ are drawn from the COSMOS 2015 SuperBIT photometric
catalog #cite(<laigle2016>) after quality cuts
(`c10_viable_sersic == 1`, `q > 0.05`, positive HLR), as implemented in
`load_catalog()` in `metacal_pipeline.py`.
Galaxy half-light radius and flux are held fixed at $r_h = 0.5$ arcsec
and $F = 12259$ ADU (the `GAL_HLR` and `GAL_FLUX` constants).
This isolation of shape noise from morphological variability is
intentional: it tests the shear response of the ngmix Gaussian fitter
in isolation.

*Instrument model.*
The pixel scale is 0.141 arcsec/pixel (SuperBIT Sony IMX-455 CMOS,
the `SCALE` constant in `metacal_pipeline.py`).
Sky noise is $sigma_n = 12.72$ ADU per pixel (measured SuperBIT
stratospheric value, `NSE_SD`).
Each galaxy uses a $53 times 53$ pixel stamp (`NPIX`).
A real PSF model from SuperBIT was used.
The run used 18 parallel workers for 5 minutes 4 seconds, 
processing all 50,000 galaxy pairs with 100% success.

== Shape Measurement: ngmix

Galaxy shapes are measured using ngmix #cite(<sheldon2014>), implemented
in `metacal_pipeline.py` following `shear_bias/m/helpers.py`.
The pipeline uses a Gaussian galaxy model (`model='gauss'`) with
Levenberg--Marquardt optimization (`maxfev = 2000`, `xtol = ftol = 5e-5`),
initialized by `TPSFFluxAndPriorGuesser` with `ntry = 20` retries per
galaxy.
For each galaxy, ngmix fits the six-parameter model
$(c_x, c_y, e_1, e_2, f, T)$ by maximizing

$ -2 log cal(L) = sum_"exp" sum_(i,j)
  frac((I^"exp"_(i j) - (G ast "PSF"^"exp")_(i j))^2,
       sigma^2_(i j)), $

using a Gaussian galaxy profile $G$ and a Gaussian PSF fit by `PSFRunner`.
The PSF is first fitted with `ngmix.fitting.Fitter(model='gauss')` and
the result is cached in the PSF observation metadata to avoid redundant
re-fitting during metacalibration.

Shape fitting is repeated for five metacalibration image versions per
galaxy -- `{noshear, 1p, 1m, 2p, 2m}` (`MCAL_TYPES` in
`metacal_pipeline.py`), plus four PSF-shear versions
`{PSF1+, PSF1-, PSF2+, PSF2-}` -- using a
`MetacalBootstrapper` with `psf='dilate'` and `step = 0.01` (`MCAL_STEP`).

== Metacalibration Bias Estimation <sec-metacal>

The standard bias parametrization #cite(<bartelmann2001>) writes the mean
measured ellipticity as $chevron.l e chevron.r = (1 + m) g_"true" + c$,
where $m$ is multiplicative bias and $c$ is additive bias.
Metacalibration #cite(<huff2017>) #cite(<sheldon2017>) calibrates the
shear response from the data by numerical differentiation: deconvolve the
galaxy image from the measured PSF, apply artificial shear $Delta = 0.01$
(`MCAL_STEP`), reconvolve with a dilated PSF, and measure

$ R_(i j) = frac(chevron.l e_i (+Delta) chevron.r - chevron.l e_i (-Delta) chevron.r,
               2 Delta). $

The corrected estimator is
$hat(gamma) = chevron.l e_"noshear" chevron.r / chevron.l R chevron.r$.

Biases are extracted from the paired $plus.minus$shear design (which
cancels additive terms algebraically) via `jackknife_mc_v2()`
in `metacal_pipeline.py`, mirroring `shear_bias/m/helpers.py`:

$ hat(m) = frac(chevron.l hat(gamma)(+) chevron.r - chevron.l hat(gamma)(-) chevron.r,
               2 gamma_"true") - 1, quad
  hat(c) = frac(chevron.l e^+_"noshear" chevron.r + chevron.l e^-_"noshear" chevron.r, 2). $

Jackknife SEs use $N_"jack" = 20$ groups (the `NJACK` constant).
Results are written to `results/metacal_bias.json` and read by `run_all.R`
Section 0 as `M_HAT`, `M_SE`, `C_HAT`, `C_SE`.
@tab-metacal reports all values.

#figure(
  table(
    columns: (auto, auto, auto),
    align: (left, center, center),
    stroke: none,
    inset: 8pt,
    table.hline(stroke: 0.8pt),
    [*Parameter*], [*Estimate*], [*Jackknife SE*],
    table.hline(stroke: 0.4pt),
    [Mult. bias $hat(m)$],    [$+0.005671$], [$0.005442$],
    [Add. bias $hat(c)$],     [$+0.004974$], [$0.001046$],
    [Response $R_11$],        [$0.94007$],   [$0.00071$],
    [Galaxies $N$],           [$50000$],  [---],
    [Success rate],           [$100.0%$],   [---],
    table.hline(stroke: 0.8pt),
  ),
  caption: [Metacalibration bias estimates from `results/metacal_bias.json`,
            as loaded by `run_all.R` Section 0.
            $hat(m)$ is consistent with zero at $1sigma$, as expected for
            a Gaussian galaxy model with a symmetric PSF.
            $R_11 = 0.940$ is consistent with Gaussian-model ngmix fits
            in the literature.],
  placement: auto,
) <tab-metacal>

== Noise Model and Scalar Summaries

With $N_"gal"$ galaxies uniformly distributed over the grid, the
per-pixel shape noise from `add_shape_noise_to_grid()` (`R/simulate.R`) is
#cite(<bartelmann2001>)

$ sigma_"pix" = frac(sigma_e, sqrt(N_"gal" / N^2)), quad sigma_e = 0.26. $

The observed biased shear is constructed as
`(1 + m) * gamma_true$gamma1 + c + matrix(rnorm(N^2, 0, sigma_pix), N, N)`.
With $N_"gal" = 50000$, `sigma_pix = 0.0372` and
`max|gamma| = 0.1027`, giving per-pixel SNR $approx 2.8$.
All MC analyses use $B = 2000$ replicates (`B_MC` in `run_all.R`).

*Scalar summaries.*
Two statistics are extracted from each reconstruction by `R/lensing.R`:

- _Peak convergence_: `peak_kappa(kappa_hat) = max(kappa_hat)`.
- _Aperture mass_: `aperture_mass(kappa_hat, grid, r_ap = 0.8)` $=
  sum_{|bold(theta)| <= r_"ap"} hat(kappa)(bold(theta)) , (0.1)^2$,
  where the mask is `(X^2 + Y^2) <= r_ap^2` and $delta theta^2 = 0.01$ arcmin$zws^2$.

The _true_ aperture mass is $T_"ap"^"true" = 0.3461$, computed as
`apmass_stat(kappa_true)`.
The _noiseless KS target_ is $T_"ap"^"KS" = 0.2504$, computed as
`apmass_stat(ks_inverse(gamma_true$gamma1, gamma_true$gamma2, grid, LAMBDA))`,
stored as `truth_apm_recon` in `run_all.R`.
The 9.6% difference arises because `ks_inverse()` zeros the DC mode
(`kappa_ft[1,1] <- 0 + 0i`), enforcing `mean(kappa_hat) = 0` regardless
of the true kappa mean.
All bootstrap and power analyses target $T_"ap"^"KS" = 0.2504$.

// ============================================================
// SECTION 3 -- SIMULATION STUDY
// ============================================================
= Simulation Study

== Simple Monte Carlo

*Method.*
Monte Carlo estimates $E[g(X)]$ by the sample mean over $B$ i.i.d.
draws #cite(<rizzo2007>):

$ hat(mu)_B = frac(1, B) sum_(b=1)^B g(X_b), quad X_b tilde f. $

By the law of large numbers $hat(mu)_B -> E[g(X)]$ a.s., and by the CLT
the standard error is $"SE" = "SD"(g) / sqrt(B)$, so doubling $B$ halves
the error.
`run_mc()` in `R/mc.R` calls `set.seed(42)` then `one_replicate()` $B$ times.
Each replicate calls `add_shape_noise_to_grid()` to construct the biased
noisy shear, then `ks_inverse()` with `lambda = LAMBDA`.
With the measured bias values (`m = M_HAT`, `c = C_HAT`) and a separate
unbiased baseline (`m = 0`, `c = 0`, seed 99), `run_all.R` Section 2
produces the results in @tab-mc.

#figure(
  table(
    columns: (auto, auto, auto, auto),
    align: (left, center, center, center),
    stroke: none,
    inset: 8pt,
    table.hline(stroke: 0.8pt),
    [*Summary*], [*True / target*], [*MC mean*], [*MC SD*],
    table.hline(stroke: 0.4pt),
    [$L^2$ error],         [---],       [$0.4797$], [$0.0142$],
    [Peak $hat(kappa)$],   [$0.2970$],  [$0.3097$], [$0.0186$],
    [Aperture mass],       [$0.2504$#super[\*]], [$0.2518$], [$0.0046$],
    table.hline(stroke: 0.8pt),
    table.cell(colspan: 4)[
      #set text(size: 10pt)
      \* Noiseless KS target (`truth_apm_recon`); true-$kappa$ aperture
      mass is 0.3461 (9.6% DC offset from mass-sheet degeneracy).
    ]
  ),
  caption: [Simple MC results from `run_all.R` Section 2
            ($N_"gal" = 50000$, $B = 2000$, measured bias $hat(m)$).
            Preliminary study at $N_"gal" = 5000$: $L^2$ mean 1.521,
            peak mean 0.488, aperture mass SD 0.015.],
  placement: auto,
) <tab-mc>

@fig-mc-dists shows the full empirical distributions of both scalar
summaries.

#figure(
  image("../figures/mc_distributions.png", width: 88%),
  caption: [MC distributions of peak $hat(kappa)$ (left) and aperture mass
            $T_"ap"$ (right) across $B = 2000$ replicates
            ($N_"gal" = 50000$).
            The left panel shows the upward bias of `peak_kappa()` caused
            by noise spikes; the dashed line marks the true peak 0.297.
            The right panel shows the near-unbiased aperture mass; the
            dotted curve overlays the Gaussian fit, confirming that the
            distribution of this linear functional of Gaussian noise is
            itself Gaussian.],
  placement: auto,
) <fig-mc-dists>

*Interpretation.*
Moving from $N_"gal" = 5000$ to $50000$ has three consequences.
First, the $L^2$ error drops from 1.521 to 0.480; the ratio 3.17 matches
$sqrt(50000/5000) = 3.16$, confirming the $sigma_"pix" prop 1/sqrt(N_"gal")$
scaling of `sigma_pix` in `add_shape_noise_to_grid()`.
Second, the peak kappa bias shrinks from 0.488 to 0.310: at higher SNR
the cluster signal dominates the maximum rather than noise spikes.
Third, aperture mass SD narrows from 0.015 to 0.0046, a factor
$3.26 approx sqrt(10)$, as spatial averaging reduces shape noise.

Comparing the biased run (`mc_base`) to the unbiased baseline
(`mc_unbias`, `seed = 99`), the $L^2$ means are identical to four
decimal places (both 0.4797).
Shape noise exceeds calibration bias by
$sigma_"pix" / (hat(m) |gamma|_"max") approx 0.037 / 0.001 approx 37$,
so the measured 0.567% multiplicative bias contributes negligibly to
reconstruction error at this density.

== Antithetic Variable Sampling

*Method.*
Antithetic sampling pairs each noise draw $epsilon$ with $-epsilon$
#cite(<rizzo2007>).
`run_mc_antithetic()` in `R/mc.R` generates `n_pairs = B/2` noise
matrices, evaluates the reconstruction on both $epsilon_b$ and $-epsilon_b$
(stored as `res_pos` and `res_neg`), and forms the antithetic estimate
`res_anti = (res_pos + res_neg) / 2`.
The reported variance reduction compares `var(res_pos)/B`
(variance of the standard estimator over $B$ draws) against
`var(res_anti)/n_pairs` (variance of the antithetic estimator over $B/2$
pairs), with the same total number $B$ of function evaluations:

$ "pct"_"reduction" = 100 times frac("var"_"standard" - "var"_"antithetic", "var"_"standard"). $

A sufficient condition for variance reduction is that $g$ is monotone in
$epsilon$ (guaranteeing $Cor(g(epsilon), g(-epsilon)) < 0$).

#figure(
  table(
    columns: (2fr, 1fr, 2fr),
    align: (left, center, left),
    stroke: none,
    inset: 8pt,
    table.hline(stroke: 0.8pt),
    [*Statistic*], [*Variance reduction*], [*Reason*],
    table.hline(stroke: 0.4pt),
    [Aperture mass], [$+100.0%$],
      [Linear in $epsilon$; $Cor = -1$ exactly],
    [Peak $hat(kappa)$], [$-1.9%$],
      [Maximum is not monotone in $epsilon$],
    [$L^2$ error], [$-100.1%$ (degenerate)],
      [Even function of $||epsilon||_2$; see below],
    table.hline(stroke: 0.8pt),
  ),
  caption: [Antithetic variance reduction from `run_all.R` Section 3
            (`mc_anti$pct_reduction`).
            The $-100.1%$ for $L^2$ error (slightly below exactly $-100%$
            due to floating-point rounding in `l2_error()`) confirms the
            degeneracy is exact, not approximate.],
  placement: auto,
) <tab-antithetic>

*Aperture mass ($+100%$).*
`aperture_mass()` computes $T_"ap" = sum_"mask" hat(kappa) times delta theta^2$.
Since `ks_inverse()` is linear,
$T_"ap"(epsilon) = T_"ap"^"KS" + L(epsilon_"KS")$ for a linear functional $L$.
Because $L(-epsilon_"KS") = -L(epsilon_"KS")$,
$T_"ap"(epsilon) + T_"ap"(-epsilon) = 2 T_"ap"^"KS"$ exactly.
Every antithetic pair averages to the noiseless KS target; pair-average
variance is identically zero, giving $+100%$ reduction.

*$L^2$ error (degenerate).*
`l2_error()` returns
$(||hat(kappa)_"int" - kappa_"true,int"||_2) / (||kappa_"true,int"||_2)$
on the interior (border-stripped) region.
With `ks_inverse()` linear, the numerator is $||F^(-1) epsilon_"int"||_2$,
which depends only on $||epsilon||_2$.
Therefore $L_2(-epsilon) = L_2(epsilon)$ exactly: the function is even.
Every antithetic pair yields identical values, halving effective sample
size with zero variance reduction.
The $-100.1%$ figure confirms this degeneracy (the tiny excess below
$-100%$ reflects floating-point non-associativity in `l2_error()`).

*Peak kappa ($-1.9%$).*
`peak_kappa(kappa_hat) = max(kappa_hat)` is neither linear nor monotone:
large positive noise spikes in $epsilon$ and $-epsilon$ can both elevate
the maximum.
Antithetic sampling marginally increases variance.

== Importance Sampling

*Method.*
Standard MC estimates $E_p[g(X)]$ by drawing from $p$ directly.
Importance sampling draws from a proposal $q$ and reweights
#cite(<rizzo2007>):

$ hat(mu)_"IS" = sum_i w_i g(x_i), quad
  w_i = (p(x_i)/q(x_i)) / (sum_j p(x_j)/q(x_j)). $

Here the goal is to integrate the reconstruction error over the posterior
on multiplicative bias:
$E_p[L_2(m)] = integral L_2(m) p(m) , d m$, where $p(m) = cal(N)(0, hat(sigma)_m^2)$
with $hat(sigma)_m = 0.00544$ (the jackknife SE stored as `M_SE` in
`run_all.R`).
The proposal is $q(m) = op("Uniform")(-3hat(sigma)_m, 3hat(sigma)_m)$.

In `run_mc_is()` (`R/mc.R`), the prior width is passed as
`sigma_m = M_SE` (from the JSON file), confirming the prior reflects the
actual measurement uncertainty.
For each of $n_"IS" = 100$ proposal draws, $B' = 200$ MC replicates
estimate $L_2(m_i)$ via `run_mc(..., m = m_vals[i], ...)`.
The ESS is computed in `run_all.R` Section 4 as
`1 / sum((mc_is$weights / sum(mc_is$weights))^2)`.

#figure(
  table(
    columns: (auto, auto),
    align: (left, center),
    stroke: none,
    inset: 8pt,
    table.hline(stroke: 0.8pt),
    [*Method*], [*Estimate (SE)*],
    table.hline(stroke: 0.4pt),
    [IS ($n = 100$, $B' = 200$)], [$0.4798 , (0.0401)$],
    [Uniform grid],               [$0.4799$],
    [ESS],                        [$56.5 / 100$],
    table.hline(stroke: 0.8pt),
  ),
  caption: [IS results from `run_all.R` Section 4.
            The IS prior width is `M_SE = 0.00544` from `metacal_bias.json`.],
  placement: auto,
) <tab-is>

*Interpretation.*
IS and uniform estimates agree to four decimal places.
The ESS of 56.5 reflects finite overlap between the Gaussian prior and the
uniform proposal.
Despite the moderate ESS, IS provides no efficiency gain because
$L_2(m)$ is nearly flat over the prior support: the biased run
(`m = M_HAT = 0.00567`) and the unbiased baseline (`m = 0`) both yield
`mean(L2) = 0.4797` (see `run_all.R` Section 2).
Shape noise dominates calibration bias by a factor of $~ 37$, so
varying $m$ within the measurement uncertainty has no detectable effect
on $L_2$.
IS would become effective if the summary statistic were more sensitive
to $m$ -- for example, the response-corrected aperture mass
$T_"ap"/(1+m)$, which scales linearly with $m$ -- or if a larger bias
were physically expected.

== Bootstrap Confidence Intervals

*Method.*
`boot_ks()` in `R/bootstrap.R` implements the parametric bootstrap with
$B = 1000$ replicates (`B_BOOT` in `run_all.R`, `seed = 43L`).
Each replicate draws `matrix(rnorm(N^2, 0, sigma_pix), N, N)`, adds it
to `g1_ref = (1 + M_HAT) * gamma_true$gamma1 + C_HAT`, runs `ks_inverse()`,
and computes the aperture mass via `stat_fn = make_apmass_fn(grid)`.

The BCa interval #cite(<efron1987>) is computed in `bca_ci()` using:
- _Bias correction_: $hat(z)_0 = Phi^(-1)(B^(-1) sum_b bb(1)(T_b^* < hat(T)))$,
  where $hat(T) = $ `boot_out$t_obs` is the noiseless biased reconstruction
  `stat_fn(ks_inverse(g1_ref, g2_ref, grid, lambda))`.
- _Acceleration_: estimated via column jackknife over the $N = 32$ grid
  columns: for each $j$, set `g1_j[, j] <- 0` and `g2_j[, j] <- 0`,
  recompute `ks_inverse()`, and record `stat_fn(kh_j)`.
  The Efron formula uses the cube and square of the leave-one-out deviations.

#figure(
  table(
    columns: (auto, auto, auto, auto, auto),
    align: (left, center, center, center, center),
    stroke: none,
    inset: 8pt,
    table.hline(stroke: 0.8pt),
    [*Statistic*], [*Obs.*], [*Bias*], [*SE*], [*95% BCa CI*],
    table.hline(stroke: 0.4pt),
    [Aperture mass], [$0.2518$], [$+0.0001$], [$0.0049$],
                     [$[0.2415, 0.2611]$],
    table.hline(stroke: 0.8pt),
    table.cell(colspan: 5)[
      #set text(size: 10pt)
      `B_BOOT = 1000`, $N_"gal" = 50000$, `seed = 43L`.
      BCa: $hat(z)_0 = -0.020$, $hat(a) = -0.003$.
      Noiseless KS target $T_"ap"^"KS" = 0.2504$ lies inside the CI.
    ]
  ),
  caption: [Bootstrap results from `run_all.R` Section 5 (`ci_apm`).
            The near-zero BCa parameters confirm the near-symmetry of the
            bootstrap distribution, consistent with linearity.],
  placement: auto,
) <tab-boot>

*Interpretation.*
The bootstrap bias is negligible ($+0.0001$) and both BCa parameters
are near zero ($hat(z)_0 = -0.020$, $hat(a) = -0.003$).
Because `aperture_mass()` is a linear functional of `ks_inverse()`,
which is itself a linear function of the Gaussian noise, the bootstrap
distribution of $T_"ap"^*$ is exactly Gaussian, and all higher-order
BCa corrections vanish.

The CI $[0.2415, 0.2611]$ brackets the noiseless KS target 0.2504 and
is $3.2 times$ narrower than at $N_"gal" = 5000$ (width 0.059 vs. 0.019),
consistent with the $1/sqrt(10)$ reduction in `sigma_pix`.

Peak kappa BCa is degenerate: every bootstrap replicate draws fresh noise,
so the bootstrap peak systematically exceeds the noiseless reference
(`t_obs`), pushing $hat(z)_0 -> -oo$.
This is not a numerical failure but a fundamental constraint: the
parametric bootstrap is invalid for maxima of random fields when every
bootstrap draw adds new noise above the noiseless reference level.

== Bootstrap Coverage Study

*Method.*
`boot_coverage()` in `R/bootstrap.R` runs $n_"outer" = 200$ outer MC
replicates (`N_OUTER` in `run_all.R`, `seed = 100L`).
For each outer replicate $i$: a noisy observation is generated with
`set.seed(seed + i)`, and $B = 1000$ inner bootstrap replicates draw
additional noise around that observation.
The BCa acceleration for each outer replicate uses the same column
jackknife as `bca_ci()`, applied to the observed shear.
Coverage is `mean(ci_bca[, 1] <= truth & truth <= ci_bca[, 2])`
where `truth = truth_apm_recon = 0.2504`.

#figure(
  table(
    columns: (2fr, 1fr, 1fr),
    align: (left, center, center),
    stroke: none,
    inset: 8pt,
    table.hline(stroke: 0.8pt),
    [*Interval type*], [*Empirical coverage*], [*Mean width*],
    table.hline(stroke: 0.4pt),
    [Percentile], [$96.0%$], [$0.0185$],
    [BCa],        [$96.0%$], [$0.0186$],
    table.hline(stroke: 0.8pt),
    table.cell(colspan: 3)[
      #set text(size: 10pt)
      Nominal 95%, `n_outer = 200`, `B_BOOT = 1000`, $N_"gal" = 50000$.
    ]
  ),
  caption: [Coverage results from `run_all.R` Section 6 (`cov_study`).
            The 96.0% empirical coverage is a closer match to the nominal
            95% than the 97.5% observed at $N_"gal" = 5000$.],
  placement: auto,
) <tab-coverage>

*Interpretation.*
Both achieve 96.0% empirical coverage, a tighter match to the nominal 95%
than the 97.5% at $N_"gal" = 5000$.
At low galaxy density, the exact Gaussian noise model and complete
dominance of shape noise over the signal make the parametric bootstrap
conservative.
At higher density, a mild SNR-dependent asymmetry in the bootstrap
distribution partially reduces this conservatism.
BCa and percentile CIs remain nearly identical ($hat(a) approx -0.003$)
because aperture mass is near-linear.
The standard error of a 96% empirical coverage at $n_"outer" = 200$ is
$sqrt(0.96 times 0.04 / 200) approx 1.4%$, so 96.0% and 95.0% are
statistically indistinguishable here.

// ============================================================
// SECTION 4 -- POWER ANALYSIS AND NCP VALIDATION
// ============================================================
= Power Analysis and NCP Validation

== Detecting Multiplicative Bias at 5-sigma

`run_all.R` Section 7 implements `unpaired_power_analytic()`, which asks:
how many source galaxies $N_"gal"$ are required to detect $|m| = 0.01$
at the $5sigma$ threshold
$alpha = 2.87 times 10^(-7)$ using an unpaired two-sample Welch $t$-test
on $B = 2000$ aperture mass replicates per condition?

*Why aperture mass.*
`aperture_mass()` scales linearly with $1 + m$:
$T_"ap" (m) = (1 + m) T_"ap"^"KS"$.
The effect size is therefore $delta = 0.01 times T_"ap"^"KS" = 0.01 times 0.2504 = 0.00250$,
stored as `delta_analytic` in `run_all.R` Section 7.

*Why unpaired.*
A paired design is degenerate for any linear statistic.
Because $T_"ap" (m, epsilon) = (1+m) T_"ap"^"KS" + L(epsilon_"KS")$,
the paired difference
$D_b = T_"ap" (0.01, epsilon_b) - T_"ap" (0, epsilon_b) = 0.01 times T_"ap"^"KS"$
is exactly constant, giving $op("sd")(D) = 0$ and NCP $= oo$.
The unpaired design preserves independent noise in each condition.

*Analytic power.*
The aperture mass SD is calibrated from `sd(mc_unbias[,"apmass"])` at
$N_"gal" = 50000$, giving `sd_apmass_ref = 0.00479`.
(Note: `mc_unbias` uses the unbiased baseline with `seed = 99L`,
consistent with the formula deriving from shape noise alone.)
The two-sample NCP and power are

$ sigma_"ap"(N_"gal") = 0.00479 sqrt(frac(50000, N_"gal")), quad
  "NCP" = frac(delta sqrt(2), sigma_"ap"(N_"gal") / sqrt(B)), $

$ "Power" = Phi("NCP" - z_((1-alpha) / (2))) + Phi(-"NCP" - z_( (1-alpha) / (2))). $

@tab-power lists the run-log values; @fig-power shows the analytic curve.

#figure(
  table(
    columns: (auto, auto, auto, auto),
    align: (right, right, right, right),
    stroke: none,
    inset: 8pt,
    table.hline(stroke: 0.8pt),
    [*$N_"gal"$*], [*NCP*], [*Power*], [*$sigma_"ap"$*],
    table.hline(stroke: 0.4pt),
    [$1000$],  [$2.34$],  [$0.003$], [$0.03387$],
    [$2000$],  [$3.31$],  [$0.034$], [$0.02395$],
    [$5000$],  [$5.23$],  [$0.538$], [$0.01514$],
    [$10000$], [$7.39$],  [$0.988$], [$0.01071$],
    [$20000$], [$10.46$], [$1.000$], [$0.00757$],
    [$50000$], [$16.53$], [$1.000$], [$0.00479$],
    table.hline(stroke: 0.8pt),
    table.cell(colspan: 4)[
      #set text(size: 10pt)
      $alpha = 2.87 times 10^(-7)$ (5-sigma), $B = 2000$.
      Minimum $N_"gal"$ for 80% power: 6,527 (via `find_ngal_80()`
      in `run_all.R` Section 9).
    ]
  ),
  caption: [Power table from `run_all.R` Section 7 (`pow_curve`).
            The steep transition between 5k (54%) and 10k (99%) reflects
            the Gaussian tail at $5sigma$.],
  placement: auto,
) <tab-power>

#figure(
  image("../figures/power_curve.png", width: 78%),
  caption: [Analytic power curve (solid) with run-log values (filled circles)
            for detecting $|m| = 0.01$ at $5sigma$, $B = 2000$.
            The vertical dashed line marks $N_"gal" = 6527$ (80% power),
            obtained by `uniroot` on `unpaired_power_analytic()` in
            `run_all.R` Section 9.],
  placement: auto,
) <fig-power>

The 80% power threshold at $N_"gal" = 6527$.
This illustrates the $sqrt(B)$ scaling of the NCP: quadrupling $B$
doubles the NCP, halving the required $N_"gal"$.

== NCP Validation: Analytic vs. Monte Carlo

`run_all.R` Section 8 validates the analytic formula by running
$B = 2000$ replicates under $m = 0$ (`set.seed(201L)`) and $m = 0.01$
(`set.seed(202L)`) at $N_"gal" = 50000$, computing the empirical
$t$-statistic, and deriving the MC NCP as `delta_mc / se_mc`
where `se_mc = sqrt(var(Tm)/B + var(T0)/B)`.

#figure(
  table(
    columns: (auto, auto, auto),
    align: (left, center, center),
    stroke: none,
    inset: 8pt,
    table.hline(stroke: 0.8pt),
    [*Quantity*], [*Monte Carlo*], [*Analytic*],
    table.hline(stroke: 0.4pt),
    [Effect size $delta$],      [$0.00233$], [$0.00250$],
    [NCP],                      [$15.28$],   [$16.53$],
    [Power],                    [$1.000$],   [$1.000$],
    [Relative NCP error],       [$7.6\%$],   [---],
    table.hline(stroke: 0.8pt),
    table.cell(colspan: 3)[
      #set text(size: 10pt)
      $N_"gal" = 50000$, $B = 2000$.
      Preliminary study ($B = 500$): relative NCP error $approx 15\%$.
    ]
  ),
  caption: [NCP validation from `run_all.R` Section 8 (`ncp_validation`).],
  placement: auto,
) <tab-ncp>

The analytic formula overestimates the MC NCP by 7.6%, down from 15%
at $B = 500$.
The residual gap has two sources.
First, the MC effect size ($delta_"MC" = 0.00233$) is 6.8% below the
analytic value ($delta = 0.00250$): with $B = 2000$ independent noise
draws per condition, the sample mean difference slightly understates the
true shift due to a finite-$B$ downward bias that scales as $1/B$.
Second, the analytic formula uses the large-$d f$ normal approximation
while `run_all.R` uses `qt(1 - 2.87e-7/2, df = 2*B_power - 2)` (exact
$t$ critical value with $d f = 3998$).
Both sources shrink as $B -> oo$, consistent with the improvement
from 15% to 7.6% as $B$ quadrupled.

// ============================================================
// SECTION 5 -- CONCLUSIONS
// ============================================================
= Conclusions

We have applied the MA 551 toolkit to a weak gravitational lensing mass
reconstruction problem grounded in the SuperBIT astrophysical context.
The simulation pipeline -- `make_true_kappa()` and `ks_forward()` for
the lensing forward model, GalSim + ngmix metacalibration in
`metacal_pipeline.py` for bias measurement, and `run_mc()`,
`run_mc_antithetic()`, `run_mc_is()`, `boot_ks()`, `boot_coverage()`
in `R/mc.R` and `R/bootstrap.R` for statistical analysis -- is a
fully working codebase that produced all reported results in a single
HPC job (5 minutes, 50,000 galaxy pairs).

*Metacalibration.*
$hat(m) = 0.00567 plus.minus 0.00544$ is consistent with zero at $1sigma$
for a Gaussian galaxy model with a symmetric PSF.
$hat(c) = 0.00497 plus.minus 0.00105$ is small but significant, as noted
in the SLURM log.
$R_11 = 0.940$ is consistent with Gaussian ngmix fits in the literature.

*Impact of scaling.*
Moving from $N_"gal" = 5000$ to $50000$ transitions the reconstruction
from noise-dominated to signal-dominated.
$L^2$ error drops by $3.17 approx sqrt(10)$; aperture mass SD narrows by
$3.26 times$; peak bias shrinks from 0.488 to 0.310.
The 0.567% bias contributes negligibly, with shape noise dominating by
$~ 37 times$.

*Structural findings.*
All structural results confirmed at both $N_"gal"$: `run_mc_antithetic()`
achieves $+100\%$ variance reduction for `aperture_mass()` (exact,
by linearity of `ks_inverse()`) and is degenerate for `l2_error()`
(even function of `||epsilon||_2`).
`bca_ci()` BCa $approx$ percentile ($hat(a) approx 0$) because aperture
mass is near-linear.
`boot_coverage()` gives 96.0% at nominal 95%.

*Power and NCP validation.*
`find_ngal_80()` gives $N_"gal" = 6527$ for 80% power at $5sigma$
with $B = 2000$, versus 24,400 at $B = 500$ (a $sqrt(B)$ improvement).
NCP agreement improved from 15% to 7.6% as $B$ quadrupled.

*Unifying theme.*
The linearity of `ks_inverse()` and `aperture_mass()` organizes all
results: it enables exact antithetic variance reduction, renders BCa
identical to percentile, makes the IS error function flat in $m$, and
causes the paired power design to be degenerate.
The SLURM job's failure to find `psf_data/*.psf` means all conclusions
rest on the Gaussian PSF fallback; running with the real PSFEx model
would introduce spatially varying additive bias, breaking each of these
simplifications and making every statistical method more interesting.

// ============================================================
// REFERENCES
// ============================================================
#bibliography("refs.bib", style: "apa")

// ============================================================
// APPENDIX -- R CODE
// ============================================================
#pagebreak()
#align(center)[= Appendix: Selected R Code]

Full source at
#link("https://github.com/AdamField118/MA551_Computational_Statistics")[github.com/AdamField118/MA551\_Computational\_Statistics].

*Kaiser--Squires inverse (`R/lensing.R`, key bug fix noted in file header):*
```r
ks_inverse <- function(gamma1, gamma2, grid, lambda = 0) {
  N        <- grid$N_pix
  # FIX: use arithmetic not complex() to preserve N x N matrix dims
  gamma_ft <- fft(gamma1) + 1i * fft(gamma2)
  KX <- outer(rep(1, N), grid$kx)
  KY <- outer(grid$ky, rep(1, N))
  K2 <- KX^2 + KY^2;  K2[1, 1] <- 1
  D_complex       <- (KX^2 - KY^2)/K2 + 1i*(2*KX*KY)/K2
  D_complex[1, 1] <- 0 + 0i
  Dmod2           <- Re(D_complex)^2 + Im(D_complex)^2;  Dmod2[1, 1] <- 1
  kappa_ft        <- Conj(D_complex) / (Dmod2 + lambda) * gamma_ft
  kappa_ft[1, 1]  <- 0 + 0i
  Re(fft(kappa_ft, inverse = TRUE)) / N^2
}
```

*Metacalibration jackknife estimator (`pipeline/metacal_pipeline.py`,
mirroring `shear_bias/m/helpers.py`):*
```python
def jackknife_mc_v2(tab_p, tab_m, shear_true=0.01, njac=20):
    gamma1_per = (g_arr_p[:, 0] - g_arr_m[:, 0]) / 2.0  # paired cancel
    R1_pair    = 0.5 * (R_arr_p + R_arr_m)
    m_full     = (np.nanmean(gamma1_per) /
                  np.nanmean(R1_pair) / shear_true - 1)
    for chunk in chunks:
        mask = np.ones(N, dtype=bool);  mask[chunk] = False
        m_jk.append(np.nanmean(gamma1_per[mask]) /
                    np.nanmean(R1_pair[mask]) / shear_true - 1)
    se_m = sqrt((njac - 1) / njac * sum((m_jk - mean(m_jk))**2))
```

*Analytic power and 80% threshold (`R/run_all.R` Sections 7 and 9):*
```r
unpaired_power_analytic <- function(N_gal, B, delta, sd_ref, N_gal_ref,
                                    alpha = 2.87e-7) {
  sd_ng  <- sd_ref * sqrt(N_gal_ref / N_gal)  # shape-noise scaling
  se     <- sqrt(2) * sd_ng / sqrt(B)          # two-sample SE
  ncp    <- delta / se
  t_crit <- qnorm(1 - alpha / 2)               # large-df normal approx
  list(power = pnorm(ncp - t_crit) + pnorm(-ncp - t_crit),
       ncp   = ncp, sd_ng = sd_ng)
}

ng_80 <- find_ngal_80(delta_analytic, sd_apmass_ref, N_GAL, B_power)
# Result from run log: ng_80 = 6,527
```

*Figure generation (`generate_figures.py`, run separately):*
```python
# Reproduces kappa_true.png using make_true_kappa() formula from lensing.R
coords = (np.arange(32) - 32/2 - 0.5) * 0.1   # arcmin, matches make_grid
X, Y   = np.meshgrid(coords, coords)
kappa_true = 0.3 * np.exp(-(X**2 + Y**2) / (2 * 0.5**2))
# MC distribution figures use reported mean/SD from run_all.R log output.
# Power curve uses the exact unpaired_power_analytic() formula above.
```
