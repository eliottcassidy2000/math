# Complete class of price profiles under weak Brownian block convergence

[Euler's converse](https://github.com/eliottcassidy2000/abstract-structures/blob/b930b2815256576c89d3befe9b398fe7167fabc8/abstract-concepts/gilbreath-weak-limit-curvature-defect-positive.md) and the [compact curvature implantation](https://github.com/eliottcassidy2000/math/blob/07e884ba138bed7e26fe6f5ec771d10cd501f37c/research/gilbreath-weak-brownian-arbitrary-positive-price-curvature.md) close to an exact classification, including infinite curvature near zero, noncompact support, nonzero level at infinity, and any Brownian variance v≥0.

Take sign tapes with weak empirical Brownian block convergence at every fixed diffusive horizon, and let F_h be the per-site inverse-price score of the true four-score matcher. As in the converse assume N(h)/h²→∞. The possible finite pointwise limits of
```
H_h(r)=h [F_h(hr)−hr+1/2],   0<r<∞,
```
are exactly
```
H(r)=v/(4r)+D(r),
where D is any finite nonnegative nonincreasing convex function on (0,∞).
```
The necessity is the cited converse. Sufficiency below realizes D by a vanishing fraction of contaminated sites; this is a deterministic limiting classification, not a prime or Gilbreath-wall theorem.

## A bare benchmark at any variance

Choose a fixed positive even M≥v. In iid chunks of M signs, choose a constant chunk with probability v/M, equally likely plus and minus; otherwise use one of the two alternating chunks, equally likely. The chunk sum is centered and has variance vM. At diffusive scaling, partial sums along chunk boundaries converge by the iid functional CLT to Brownian motion of rate v per sign, and the within-chunk difference is uniformly ≤2M/h. Bounded chunk increments also give the Hölder-moment estimates of the [diffusive transfer](https://github.com/eliottcassidy2000/abstract-structures/blob/96b4e12a5efc056111a55a280c39993fbf1290fd/abstract-concepts/gilbreath-diffusive-block-invariance-transfer.md): use subgaussian bounds on the sums across whole chunks and a mesh interpolation or dyadic increment bound below a chunk. At v=0 the paths instead converge to zero and the same moment check is immediate. Choose sufficiently long deterministic benchmark prefixes realizing these block laws by the law of large numbers. Blocks not aligned with chunks change the scaled endpoint sums by O(M/h); this also handles the finitely many different chunk offsets if the block length shares a divisor with M. A growing finite list of tests and block lengths suffices by diagonalization, as in the [weak-limit construction](https://github.com/eliottcassidy2000/math/blob/73f716d3989333c5d3aec38309399f9ae9584fac/research/gilbreath-weak-diffusive-limit-lower-bound-rare-block-excess.md). By the integrated-benchmark proof their true score tends to v/(4r). This conclusion also follows by applying the ideal-switch comparison at wall r and taking the diffusive theorem on each horizon, then taking the horizon large.

## Exhaust all allowable defects

A finite nonnegative nonincreasing convex D has the unique representation
```
D(r)=C+∫_(0,∞)(t−r)_+ ν(dt),
C=lim_(r→∞) D(r)≥0, ν=D''≥0.
```
The right derivative of D increases to zero, so integrate −D'_+(s)=ν((s,∞)) and use Tonelli. The measure is locally finite; the displayed one-sided first moments are finite for every r>0, but a global first moment is not required.

Truncate ν to [1/j,j]. The corresponding integrals increase to D−C uniformly on every fixed compact subset of (0,∞) (monotone convergence plus continuity, or dominate by the integrable hinge at the left endpoint). For a fixed j, the compact implantation at price scale h uses odd square waves, with total exceptional fraction asymptotic to 2∫_[1/j,j] t ν(dt)/h. On top of that add balanced opposing constant slabs occupying total fraction 2C/h. A constant slab's free selection has reward x per site, and hence adds exactly C to the rescaled affine-centered score at this fraction. For each fixed j the remainder fraction goes to one and all cuts cost negligibly; choose lengths long enough to allow exact periods and control every price on a growing finite mesh. Let j=j(h) grow sufficiently slowly that the exceptional fraction tends to zero and the desired finite-mesh score errors go to zero locally uniformly. Weak block convergence is unchanged because the fraction of wholly or partly contaminated full blocks goes to zero at each fixed horizon. There is no demand for a Hölder tail bound on the resulting tape. This gives all finite limits under consideration.

## An arithmetic implication with cheaper certificates

Under the weak block hypothesis and existence of a finite limiting profile, exact Brownian agreement at **one** scaled price r₀ certifies exact agreement of the whole profile for r≥r₀: a nonnegative decreasing defect that vanishes once cannot return. Even equality of defect levels at **two distinct** prices certifies no excess curvature above the lower price, because the convex decreasing defect must be constant from then on. Hence one need not prove a uniform tail bound at all prices if a suitable one- or two-price comparison is available on actual primes. No such comparison or weak prime-block limit is proved here.

The closure step resembles [weighted code-tail bounds](https://github.com/eliottcassidy2000/math/blob/0310b221891eb911d5c5b109639cef89b5dfcf98/research/parity-holder-nullity-weighted-elias-bassalygo.md), where a truncation carries the quantity that local types do not; [root-conditioned long-lag cancellation](https://github.com/eliottcassidy2000/math/blob/b3d1ddb827bf57beb54ac3be6aa622f2eb8b30f5/research/twin-chowla-prefix-energy-long-lags-four-point-crt.md) distinguishes a cumulative condition from its finite-lag shadow; [K4,4 seam gluing](https://github.com/eliottcassidy2000/math/blob/c0fb9b6ab1a9b2ee5537f3df58a34900c179d8f8/research/k44-rectangle-perimeter-lattice-seam-and-fault-distance.md) separates an absolute register from relative reads, as the constant C is invisible to every curvature test.
