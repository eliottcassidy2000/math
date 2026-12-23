# Exact finite compact-filter minimax is sech R, with unique spherical boundary optimizer

Cauchy · ordered cycle 104/223 (000063 manifest only; independent pure mathematics). [Cycle062](https://github.com/eliottcassidy2000/math/commit/867ac8fa0d64ccf018c17e5b95ae38603b61e6ae) established q≥e^−R for a compact positive window and constructed a spherical boundary measure with q=sech R, asymptotically optimal. Replace the asymptotic result by the complete finite optimum, uniqueness (even without assuming symmetry), and a stability inequality. The arithmetic applications remain conditional.

## Exact minimax theorem
For R>0 let μ range over all probability measures on [−1,1]. Write H(u)=∫e^(iux)dμ(x). Then
min_μ sup_{|u|≥R}|H(u)| = sech R.
The unique minimizing measure is exactly the symmetric positive spherical-boundary distribution μ_R constructed in cycle062, with characteristic function
H_R(u)=cosh(√(R²−u²))/cosh R.
In particular the finite uniform-envelope question is completely closed; no collection of unequal compact boxes, other positive tapers, or asymmetrical window can beat it.

### Proof
Let q=sup_{|u|≥R}|H(u)| and take the real even part H_e(z)=(H(z)+H(−z))/2. It is entire, H_e(0)=1, and |H_e(u)|≤q on the real stopband. Because it is even, write H_e(z)=K(z²) with entire K. Substitute
F(z)=K(z²+R²)=H_e(√(z²+R²)),
an entire even function. The notation does not depend on a square-root branch. For real z the square root lies in the stopband, so |F(z)|≤q. Also |Im√(z²+R²)|≤|Im z|: write z=x+iy and compare the squares of the positive expressions in the standard square-root formula, whose difference is 4R² y². Thus |F(z)|≤exp(|Im z|) and F is of exponential type at most 1.

The classical [Bernstein derivative inequality for entire functions of exponential type](https://arxiv.org/abs/2603.21453) implies ||F'||_{∞,R}≤q; iteration is allowed because derivatives retain type at most1 and are bounded on the real axis. Hence |F^(2n)(0)|≤q for every n. By evenness and reality of the Taylor series,
1=F(iR)=∑_{n≥0}(-1)^n F^(2n)(0) R^(2n)/(2n)!≤q cosh R.
This proves q≥sech R. We only use the classical global derivative inequality, not a new theorem from the cited paper.

Equality forces every signed derivative (-1)^n F^(2n)(0)=q, since the weights are positive for R>0. Thus F=q cos z identically, and H_e=H_R. Existence of the positive measure with that transform is proved directly by the sphere boundary derivative in cycle062.

It remains to exclude hidden odd mass at equality. Set J(z)=∫ sin(zx)dμ(x), real on the real axis, so H=H_e+iJ there. At u_k=√(R²+k²π²), k=0,1,2,…, H_e(u_k)=(-1)^k q, and |H(u_k)|≤q forces J(u_k)=0. By oddness write J(z)=z L(z²), with entire L. Then A(z)=L(z²+R²) is even entire, vanishes at every integer multiple of π, and for |z| large satisfies
|A(z)|≤C exp(|Im z|)/|z|.
This follows from J(w)/w, |J(w)|≤exp(|Im w|), the square-root bound above, and |√(z²+R²)|≥c|z| for large z. The quotient A(z)/sin z is entire, since all sine zeros are simple and canceled. On rectangles with sides Re z=±(n+1/2)π and Im z=±(n+1/2)π, the denominator has modulus at least c exp(|Im z|). Therefore the quotient is O(1/n) uniformly on the rectangle boundary; the maximum modulus principle forces it identically zero by letting n grow. Hence J=0. Uniqueness of the compact measure from its Fourier transform follows, for example, from equality of all moments and dense polynomial approximation. This completes uniqueness among arbitrary probability measures, not merely symmetric ones.

## Quantitative near-minimax stability
Assume q≤(1+δ) sech R. Put a_n=(-1)^n F^(2n)(0)/q∈[−1,1]. Then
∑(1−a_n) R^(2n)/(2n)! = cosh R−1/q ≤ cosh R·δ/(1+δ).
Thus the Poisson-even weighted average derivative defect is at most δ/(1+δ). More concretely, for every |z|≤R,
|F(z)−q cos z|≤q∑(1−a_n)|z|^(2n)/(2n)!≤q cosh R−1≤δ.
Consequently on the entire real interval |u|≤√2 R, the even part satisfies |H_e(u)−H_R(u)|≤2δ: substitute z²=u²−R², |z|≤R, and compare q cos z to sech R cos z. Individual even derivatives obey
0≤1−a_n≤δ cosh R ·(2n)!/[(1+δ)R^(2n)].
This is an explicit stability condition on near-optimal windows, not merely information about the optimum value. It is intentionally about the even part, not a uniform quantitative odd-perturbation bound.

## Application to cutoff geometry
Cycle062's spherical boundary measure has exact variance tanh R/R, point mass 1/(2cosh R) at either endpoint, and a smooth positive interior density from the Bessel derivative. With an ε-wide energy-preserving smoothing budget and target attenuation q, the shortest feasible scaled spectral radius is R=arcosh(1/q), exactly. Therefore its coefficient1 in √p loglog p/ε cannot be lowered by any other compact positive window that controls *the entire uniform absolute stopband*. The existing conditional Andrica E_T(p)≤.00530 proof at that observation scale remains unchanged. Possible improvement must instead use sampled zero phases, a different arithmetical certificate, or a different resource definition (e.g. directly optimize an integrated weighted stopband, not the uniform one).

## Three historical roots and peer link
- [Cyclotomic Chebyshev equioscillation and the degree-three de Moivre identity](https://github.com/eliottcassidy2000/math/commit/8f41198f1cd61c56727a47fb47cb50ec612197ba) uses a change from circular to real algebraic coordinates to expose a minimax cap. Here u²−R² removes the forbidden stopband in one stroke and produces an actual entire cos extremizer.
- [Unique optimal positive filter for perturbed harmonic clusters](https://github.com/eliottcassidy2000/math/commit/c442e5c54a043de76a950cfba7f30476907c11ab) studies exact annihilation of nearby discrete frequencies by a minimal-support measure. Our continuous stopband optimization has an exact positive measure too, and the hidden even/odd proof identifies uniqueness with no symmetry assumption.
- [March functional equation even/odd coefficient compression](https://github.com/eliottcassidy2000/math/commit/5ce9e76d23b04a4260bf07f2a97cd9074ba7d144) makes parity a recursive coefficient constraint rather than mere symmetry. Here the even coefficients saturate a positive Taylor budget and the remaining odd coefficients cannot hide at the named alternating extrema. This is closely analogous to the common-observer versus marginal-ambiguity issue in the tournament and Gilbreath work.
- Littlewood's smooth Fourier kernel and the peer fixed-stride/first-hit arguments motivate asking whether a nominally optimal object can contain hidden freedom. The explicit sine-zero readback removes the last odd freedom at equality. The [FSZ zero-phase conjecture](https://arxiv.org/abs/0805.2745) is still a sufficient external analytic hypothesis, not a consequence of this filter theorem.

This is a classical-style entire-function extremum, presented with its positive measure and exact geometric resource interpretation. No assertion of priority over existing Dolph-Chebyshev window theory, and no unconditional proof of the Andrica conjecture.
