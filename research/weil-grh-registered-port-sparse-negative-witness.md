# How many residue ports are needed to see a negative sector?

This is a finite sparse-observation result for the [registered Dirichlet Weil comparison board](https://github.com/eliottcassidy2000/abstract-structures/blob/30a2fbbb238b54c89405f748f6c0eb985769e3f4/research/grh-prime-power-ray-single-registered-tournament-board.md). It complements the [unweighted squared-error triangle encoding](https://github.com/eliottcassidy2000/math/blob/7490ff944f4592eba1b9e9e81e79e71325f9249f/research/dirichlet-grh-one-unweighted-tournament-triangle-deficit.md), which does not retain individual Weil sectors. Neither finite representation is meant as a uniform positivity proof.

Write m=|G| for the number of residue ports, V for the fixed finite bank of test functions, and K on C^G⊗V for the Hermitian board whose blocks in the group Fourier basis are M_χ. A size-s test permits any amplitude vector on any s residue labels, and any combination of bank tests at those labels. It sees precisely PSD of each principal port block K[S]. Let D=(1/m)Σ_χ M_χ, the common diagonal port block.

## Exact threshold for one exceptional sector

Fix a character χ₀. Set Mχ=B for all χ≠χ₀ and Mχ₀=A, where A,B are arbitrary Hermitian matrices with B PSD. In physical coordinates,
```
K = I_m ⊗ B + (u u*) ⊗ (A−B),       u_g = χ₀(g)/√m.
```
For every S of s ports, it follows that
```
K[S] ≽ 0    iff    (1−s/m) B+(s/m) A ≽ 0.
```
Indeed u restricted to S has squared length s/m. Along its normalized direction the indicated block acts, and on its orthogonal complement the board still acts by B. This proof needs no relation between eigenspaces of A and B.

For scalar B=b>0 and A=−δ<0, the first possible negative witness uses exactly
```
1 + floor(m b / (b+δ))
```
ports, independent of their positions. A vector proportional to the restricted character achieves that minimum. Thus even checking *every* proper port subset misses this negative sector whenever δ≤b/(m−1). Equality gives a zero on size m−1, not a negative test. For a conjugation-symmetric real example take χ₀ real (one may take a nontrivial quadratic character when available); then u is real. This proof applies over complex coordinates to any character. When χ₀ is genuinely nonreal and conjugate sectors must agree, the analogous exceptional summand has rank two in the port factor and its restriction can depend on the chosen subset; this rank-one formula is not a claim for that case.

## What positive small blocks actually certify

Suppose for some 2≤s≤m all size-s blocks satisfy K[S]≽μ I. Let P_S be the orthogonal coordinate projector. Averaging P_S K P_S over the s-subsets gives the off-diagonal inclusion probability s(s−1)/(m(m−1)), while a port diagonal has probability s/m. Averaging the right-hand side and dividing gives the operator-order certificate
```
K ≽ (m−1)/(s−1) μ I  −  (m−s)/(s−1) I_m ⊗ D.
```
It also holds separately for each M_χ on V, since I_m⊗D is unchanged by the port Fourier transform. In particular μ≥((m−s)/(m−1)) λ_max(D) suffices to certify all sectors. With μ=0 the best universal conclusion is the lower bound −((m−s)/(s−1))λ_max(D), not positivity. Both the operator bound and this scalar constant are sharp: the rank-one family with B=b gives equality along u when μ is the eigenvalue (1−s/m)b+(s/m)A and A≤b. The same bound holds when measurements choose the s-subsets deterministically with constant one-port and two-port inclusion frequencies (a balanced block design suffices), without having to check all subsets if such a family is available. At s=1 there is no off-diagonal information.

These are observation-layer restrictions. A principal port block is not a character sector, a smaller modulus, or an arbitrary induced orientation of the unweighted triangle-count board. The counterexample is an algebraic family of symmetry-preserving boards, not asserted to be realized by the actual von Mangoldt weights or to contain a GRH counterexample.

## Why this observation was the natural archive test

- [The marked APB seam](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/ramanujan_tournament_frobenius_registered_seam_tensor_20261212.md) keeps the middle port name before contraction; projecting onto averaged ports in the Weil board keeps only the trivial sector.
- [Exact/noisy trace atlas](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/exact-vs-noisy-traces) motivates checking the exact observation operator before asking for error bounds. Here one-port/ two-port inclusion counts, not raw board size, control the guarantee.
- [The score compiler's triangle-invisible modes](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/grh_triangle_invisible_score_compiler_20261203/README.md) and the [Cayley multiradius pencil](https://github.com/eliottcassidy2000/math/blob/main/research/grh-cayley-tournament-multiradius-pencil-and-multiplicity.md) split compression from phase retention. The sparse threshold is a third case: how much retained phase can ever be used in a local test.

## Exact extension for a conjugate pair

Suppose χ is nonreal and the identical exceptional block A is used at χ and its conjugate, with all other blocks B PSD. The restricted two-column port matrix has Gram eigenvalues
```
λ±(S) = (s ± |Σ_(g∈S) χ(g)²|)/m.
```
This follows because its diagonal entries are s/m and its cross entry is the restricted squared-character sum divided by m. The most dangerous direction is λ+: if (1−λ+)B+λ+A is PSD, then the same holds for every smaller λ by convexity with B. Arbitrary conjugate-but-not-identical exceptional matrix blocks do not fall under this formula.

Let ζ=exp(2πi/h), where h is the order of χ², and t=m/h. Each of the h squared phases occurs t times. Write s=tℓ+r with 0≤r<t. The maximum over all size-s port subsets of the absolute squared-character sum is exactly
```
| t Σ_(j=0)^(ℓ−1) ζ^j + r ζ^ℓ |.
```
To maximize the norm, project onto the direction of an optimal sum. An optimal projection chooses the closest phase blocks in angular distance, up to capacity t. These occupy a consecutive circular interval. A tie at its two ends may be resolved by filling one end first: changing the allocation between the two tied bins traces a line segment on which the norm is convex, so an endpoint is optimal. A rotation and, if necessary, conjugation put the partial bin on the right. Conversely every such block allocation is attainable. Thus for scalar A=−δ and B=b>0 the exact witness condition is that s plus the displayed maximum exceed m b/(b+δ). I checked the formula by enumerating all port subsets for the 18 cyclic group/character-order cases with m≤13 and nonreal characters (one case per order).

At arbitrarily weak negativity the formula simplifies further. The smallest bank that catches every δ>0 when precisely this conjugate pair is negative has **m−m/h ports**. A nonzero vector in span(χ,χ̄) can vanish only where χ² has one prescribed value, so it can vanish on at most m/h ports, and a suitable combination attains those zeros (with conjugate coefficient choice one can take a real vector). Equivalently λ+=1 iff the restricted port space intersects that two-character space nontrivially. Thus a genuine conjugate pair saves exactly one squared-phase fiber, despite the full-port requirement for a single weak real character. This is complementary to the [primitive-conductor cut](https://github.com/eliottcassidy2000/math/blob/60f6dbdf06addc2600905e2f5fdb4c3d2341d54e/research/dirichlet-grh-primitive-port-cycles-and-erasure-threshold.md), which asks for an arbitrary nonzero vector in the entire primitive subspace and established the scalar single-character obstruction, and to the [exact-conductor energy slice](https://github.com/eliottcassidy2000/abstract-structures/blob/84f7c6ea3e78455032db05886ef80a7fff39b896/research/grh-exact-conductor-energy-unweighted-tournament-slices.md), which compresses the whole slice to a nonnegative count-error energy instead of reading signed Weil sectors.
