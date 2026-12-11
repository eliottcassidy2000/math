# Equivariant cusp mass recovers the degree factor, with an inertia-dependent cap

The [cusp transport computation](https://github.com/eliottcassidy2000/math/commit/55d4527c3cd6b036161af596abec298b2d7b1d12) distinguishes unrestricted upstairs mass optimization (local factor 1/e) from pullback-only optimization (factor 1/d). There is a sharp way to retain the deck mark: optimize only within a prescribed unitary equivariance type. **Every such type recovers 1/d without a degree cap**, but the local inertia eigenvalue gives an exact finite-cap crossover.

Let pi:Y->X be a connected finite Galois cover of degree d between stable marked complex curves, étale off the marked divisor and with D_Y=pi^(-1)(D_X). Let w be the downstairs scalar mass weight, with expansion c(log(1/|z|))^(-gamma) at the marked cusp, gamma<=1 as in the cited result. Pull it back as w∘pi. Fix a nonzero finite-dimensional unitary representation rho of the deck group. Consider meromorphic V-valued m-differentials with

    g^* omega = rho(g) omega.

Use ||f||^(2/m) for point evaluation and the mass density in a local chart. In dimension one this is simply the scalar deck-character sector. At the chosen upstairs cusp take coordinates z=u^e and an inertia generator carrying u to zeta u. Let k be the least positive integer with zeta^k an eigenvalue of rho(g); the invariant eigenvalue contributes k=e. Put L=log(1/|u|). For a common absolute cap M with M/L->tau in (0,infinity], define F_gamma(T) by

    F_gamma(T) = max_(v>=2/T) v^(1-gamma) exp(-v), gamma<1,
    F_1(T) = exp(-2/T).

Then the ratio between the upstairs equivariant envelope and the pullback of the unrestricted downstairs envelope with the same degree cap tends to

    (1/d) F_gamma(tau/k) / F_gamma(tau/e).

The equivariant envelope divided by the unrestricted upstairs envelope tends to (e/d) F_gamma(tau/k)/F_gamma(tau). In particular the local loss e/d due to forcing equal mass in every orbit collar survives at infinite cap; the inertia selection only changes the finite-cap part. The trivial sector agrees *exactly* with pullback-only optimization times 1/d for all caps.

## Local upper bound and the orbit penalty

Write omega=U(u)(du/u)^m. Finite mass and gamma<=1 force positive vanishing order at the cusp. Inertia gives U(zeta u)=rho(g)U(u), so its first nonzero order is at least k. The [Hardy log-convex integral-mean bound](https://doi.org/10.1112/plms/s2_14.1.269) applies unchanged to ||U||^(2/m): average the scalar directional integrals |<U,v>|^(2/m) over the unit sphere, then use Hölder for the log-convexity and subharmonicity for the point bound. Factoring the minimal zero gives supporting slope at most -2k/m, and hence a lower Laplace cutoff 2k/M in the cusp mass comparison. The scalar hull is exactly the same as before with tau replaced by tau/k.

There are d/e disjoint cusp collars over the same downstairs cusp. A deck map identifies any two of them, and the point norm and mass transform isometrically since rho is unitary. The collar masses are therefore exactly equal; the denominator must include d/e copies of the local lower bound. Weight pullback changes the cusp coefficient to c e^(-gamma). The cited scalar transport formula contributes 1/e, and the orbit penalty multiplies by e/d, giving 1/d before cap comparison. The downstairs logarithmic radius is eL, so its cap parameter is tau/e.

## Globally realizing the least inertia residue

Choose a large fixed degree m0. The upstairs log canonical degree is positive by log Riemann–Hurwitz. Impose pole order at most m0-k at each cusp over the chosen downstairs cusp, and at most floor((1-delta)m0) elsewhere, with delta>0 sufficiently small. Riemann–Roch then permits arbitrary leading coefficients at the selected orbit: imposing one more zero at each orbit cusp still leaves degree greater than 2g_Y-2. Choose the leading vector v in the eigenvalue zeta^k space at the target, with zero leading coefficients at the other orbit points. Project an initial vector differential eta_0 by

    eta = (1/d) sum_g rho(g)^(-1) g^* eta_0.

This is equivariant. At the target, only the inertia terms can contribute to the leading coefficient, and every one of them gives the same v. Thus the projection does not erase the leading term. Its translated leading coefficients have equal norm at the other orbit points, and it retains the prescribed margin elsewhere.

Also choose a fixed-degree invariant differential omega_0 pulled back from downstairs, having exact full logarithmic pole at the chosen cusp and a strict fractional pole margin at the others. Such a downstairs differential exists at sufficiently large m0 by Riemann–Roch, simultaneously with the preceding upstairs construction. Use omega_0^(b-1) eta, of degree b m0, whose deficiency stays exactly k and whose mass away from the orbit remains bounded uniformly in b. After normalizing the leading coefficients, the radial integrals give the scalar leading Laplace term times d/e, with decay parameter 2k/(b m0). Choosing degrees on the arithmetic progression b m0 attains the constrained optimum. This also proves the result for nonabelian unitary vector representations; it does not assert that arbitrary scalar vectors in a nonabelian isotypic component have equal orbit masses.

## The same cover distinguishes capped deck types

On z=u² from the four-punctured sphere to the pair of pants, d=2. Over a ramified puncture the invariant sector has k=2 and the sign sector k=1. For gamma=1 and M~tau L, their evaluation ratio (sign divided by invariant) tends to exp(2/tau); over a split puncture e=1 both have k=1 and the ratio is one. Their unrestricted envelope ratios to the pullback are indistinguishable at 1/2, while the unrestricted, unmarked upstairs optimization gives 1/2 at ramified cusps and 1 at split cusps. Thus width, orbit size, and inertia residue are three separate pieces of data.

Replay: 5,040 profile comparisons through e=20, testing the exact critical ratio, trivial sector, uncapped equality, and monotonicity in the first inertia exponent. This is archimedean transport on fixed curves and vector bundles. It does not produce descent of the actual level-11 crystalline Hodge line, an adelic comparison, an absolute shtuka, or effective Roth.
