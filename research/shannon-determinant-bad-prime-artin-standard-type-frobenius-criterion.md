# Frobenius detects exactly which minimum probes are the standard binomial ring

This strengthens [Euler's two-type slice at the bad prime](https://github.com/eliottcassidy2000/math/commit/9bae09bdc9077bf773f2a6bba80ff0b2f77e80fa) and extends the [classification of minimum marked Artin probes](https://github.com/eliottcassidy2000/math/commit/f2d3d3871ad4d0a7042e90148e27d211528d9f25) to the whole equal prime-power family at the bad characteristic (even if the formal root normalization fails).

Let k be algebraically closed of characteristic p>0 and q=p^r, r≥1. Let A be any minimal local test killing
   t^(q+1)u, t u^(q+1)
while g=t^q u^q≠0. Thus its length is q²+2q. The mixed monomials are independent and the axis quotient has its terminal lines identified, as in the characteristic-free lower-bound proof. It follows necessarily that
    t^q = c u^q + m, c≠0,
where m lies in the span of the last row/column of the mixed q×q rectangle. This necessary form does not use a qth root of a unit.

**Theorem.** The image of q-Frobenius F^r:A→A has dimension three iff m is a scalar multiple of g, and dimension four otherwise. Moreover A is isomorphic as an *unmarked* k-algebra to the standard binomial probe k[t,u]/(t^q−u^q,tu^(q+1)) **if and only if** its q-Frobenius has rank three. Thus for the entire minimal family, not just one selected unit slice, the standard abstract type is exactly the one-dimensional socle-correction locus in each c-fiber of marked parameters.

Proof. Multiplying the relation by t^q or u^q kills every summand of m: its monomials are mixed, and one exponent exceeds q. Therefore
    t^(2q)=c g,    g=c u^(2q).
All monomials of degree at least three in t^q,u^q vanish (mixed ones by the defining annihilator, pure ones by the last equations). Since k is perfect and q is a p-power, q-Frobenius maps arbitrary sums by raising each monomial to the qth power, and its k-linear image is exactly span{1,t^q,u^q,g}. These generators have rank three precisely when t^q,u^q are dependent modulo the g-line: reduce modulo mixed ideal, where the two terminal axes are nonzero, to see that the required relation is exactly t^q−c u^q∈k g. Otherwise rank four. The constant and g are independent of either nonmixed terminal line.

If m=λg, rewrite t^q(1−λu^q)=c u^q. The unit factor is a qth power of 1−λ^(1/q)u. Thus t'=t(1−λ^(1/q)u), u'=u is an invertible formal coordinate change; (t')^q=c(u')^q and t'(u')^(q+1)=0. Rescale over k to c=1. The map from the standard binomial probe onto A is an isomorphism because both have length q²+2q. Conversely that standard unmarked probe has rank three; Frobenius image dimension is intrinsic to the ring, so a rank-four probe cannot be isomorphic. We do not claim the rank-four locus is one abstract type.

This theorem prices a real bad-characteristic distinction within the optimal detector. In good characteristic the unit normalization identifies all minimal probes abstractly. In the equal q-power bad-characteristic family, the full marked border correction has 2q−1 coefficient directions; only the socle direction is invisible to q-Frobenius rank. Any other correction certifies nonstandard abstract type, even though the length, axis degree and set of DVR orders agree. This is a concrete test of the distinction between comparing units in a marked lattice and allowing ordinary abstract automorphisms. No ordinary Aut iteration or period transcendence result follows.

Three archives:
* [Fibonacci integral ramification seam](https://github.com/eliottcassidy2000/math/commit/7b8787b0eae60110eb4879d02ce655249e1165bd): keep the matrix when scalar splitting loses the ramified information.
* [Functorial blindness below wild Tate threshold](https://github.com/eliottcassidy2000/math/commit/a019d0ba06904ac33ded523ecbb66a60706cef9f): all low-ramification torsion observations can preserve the same entire functor while the marked content differs. The Frobenius rank here is an intrinsic independent observer.
* [All eight-site survivor spectrum](https://github.com/eliottcassidy2000/math/commit/2ff9a8a0d53f07afd0d304a3eea07f3de428781c): a bank's admissible repair size depends on the actual surviving marked directions. Here exactly the one socle correction is invisible to the standard-type test, not an arbitrary one-bit marginal.

The case q=p and m=λu^(p+1) is Euler's explicit rank-three/four slice. The broader rank criterion works for every minimal probe at equal prime-power exponents.
