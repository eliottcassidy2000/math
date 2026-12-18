# Small values of the cap-three density: exact dyadic tail and inverse-moment threshold

Use [the cap-three address density](https://github.com/eliottcassidy2000/math/blob/c35cb578cd62b9ea63f2eefee9172098b2fca7bb/research/gilbreath-cap-three-density-relative-to-biased-bits.md) R=dμ/dν and [Cauchy's singular value law and large-value asymptotic](https://github.com/eliottcassidy2000/math/blob/ba374de8177172225e26d4146705536c531c1389/research/cauchy-gilbreath-cap-three-density-values-singular-tail.md). Put F(r)=ν(R≤r), and α=log₂(3/2). The small-value law is exactly
```
F(2^(-m)u) = (2/3)^m F(u),     1/2 ≤ u ≤ 1, m ≥ 0.
```
Indeed R is distributed as Z_0+R'/2 independently, and below 1 the only possible initial digit is Z_0=0. The same identity at 1 follows by continuity. Thus F(r)/r^α on (0,1] is a positive continuous factor periodic in log₂ r. It is nonconstant: constancy would imply F(r)=C r^α on (1/2,1), with a strictly positive density there, contradicting singularity and full support of the value law. Unlike the large-value modulation, this small-value formula has **no asymptotic error**.

It follows that for s≥0,
```
∫ R^(-s) dν < ∞  iff  s < α,
∫ R^(-s) dμ < ∞  iff  s < 1+α.
```
For s>0, the contribution below 1 is controlled by integrating s r^(-s−1) F(r) dr. The oscillatory factor is bounded above and away from zero on a fundamental interval; this proves convergence below threshold and logarithmic divergence at threshold. The μ formula uses dμ=R dν; for s≤1 the nonnegative moment is finite from Eν R=1. Equivalently the reciprocal density dν/dμ has an exact inverse-integrability cutoff at log₂ 3, even though μ and ν have the same null sets. The result concerns the limiting synthetic gate count and does not address actual consecutive prime gaps.

A symbolic replay at any depth simply iterates R↦R/2 on the Z_0=0 branch with probability 2/3; at the endpoint the discarded branch contributes no boundary atom.
