# Prime-power half-weight forces nonlocal higher Boolean gauges

[Hardy's Pascal ceiling](hardy-odd-hypersimplex-boolean-gauge-pascal-ceiling.md) and [coordinate-gauge spectral separation](shannon-odd-hypersimplex-gauge-coordinate-eigenspace-rigidity.md) ask whether the cubic eigenspace can carry +/-1 gauges at m=5 and other m=2^a+1. A prime-power obstruction answers every small-coordinate construction, including all five known Fermat primes (with the appropriate odd m).

**Theorem.** Let m=p^a be an odd prime power. On the m-subsets of [2m], a Boolean function f with values +/-1 which is orthogonal to constant and all coordinate containment indicators cannot depend on at most m coordinate-membership bits. In particular any higher Boolean eigengauge has essential coordinate support at least m+1. This does not require a bound on its degree.

Proof. Pad the purported support to an m-set J, and choose u∈J. Orthogonality to the constant and coordinate u makes the sum of f over all A with u∉A zero. A pattern B=A∩J⊆J\\{u} occurs in C(m,m−|B|) extensions. All these binomial coefficients for 0<|B|<m vanish mod p by (1+X)^{p^a}=1+X^{p^a} in F_p[X]. The sole surviving pattern is B=empty, whose multiplicity is 1. The balanced sum modulo p is therefore f(empty pattern)=±1, impossible. QED.

For m=5, a cubic gauge must use at least six of the ten names. For m=17,257,65537 the corresponding lower bounds are 18,258,65538. These are genuinely global coordinate-support constraints, not exclusions of the entire cubic eigenspace. At m=3 the six outer pentagon gauges use at least four labels, agreeing with the six-vs-three transition.

This is the complementary prime-power analogue of Hardy's dyadic valuation bound on harmonic degree. A degree ceiling and an essential support floor have different roles. If a degree-d Boolean junta theorem on the slice supplies a uniform support ceiling strictly below m+1, the two statements would exclude higher gauges in that degree at that m. No such theorem with a sufficiently small explicit constant is asserted here.
