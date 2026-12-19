# The half-disk lower bound survives varying real normalizations

**PROVED in the bounded, non-thin-row regime.** Let v₁,...,v_N represent distinct primitive integral projective directions and let R=√N. Suppose real unimodular T_N can place all T_N v_i in a disk of radius CR, for fixed C. Let λ_N be the shortest nonzero vector length in the determinant-one lattice Λ_N=T_N Z². If Rλ_N→∞, then
```
liminf [ (2/N²) Σ_(i<j) log |det(v_i,v_j)| − log N ]
   ≥ log(π/6)−1.
```
This extends the [bounded-scale continuum result](https://github.com/eliottcassidy2000/math/blob/b376294ab464faff98a6c11f0321ce984466840a/research/absolute-shtuka-projective-continuum-disk-optimality.md) to **varying real** frames and thus to some degenerating lattices. No logarithmic rate of divergence of Rλ_N is needed. The half-disk attains the bound. Equality limits in this regime are saturated centered half-ellipses, using the [circle log-HLS shape result](https://github.com/eliottcassidy2000/math/blob/f47325d10cac09cf988ec9171794c844c2c2ac2c/research/absolute-shtuka-projective-radial-shape-log-energy-gap.md). The hypothesis does not assert that every minimizing frame can be so placed.

## The density cap needs only a finite sieve

Rotate a shortest primitive lattice vector onto the horizontal axis, and choose all representatives in the upper half plane, with either sign convention on its boundary. Rotate each T_N independently if needed; signs and rotations preserve determinant magnitudes. Lattice lines parallel to that vector are spaced 1/λ_N apart, with points λ_N apart along each line. The lattice dΛ_N has the corresponding spacings d/λ_N and dλ_N, possibly with a translated origin on a row, which does not change the row counting error. Thus a fixed axis-aligned rectangle of normalized side lengths u,w contains
```
R² u w/d² + O(Ru/(d λ_N) + Rw λ_N/d + 1)
```
points of dΛ_N after dilating it by R. This comes by counting the rows first and multiplying by the count in each, with an error of at most a constant in each row. The shortest length of a determinant-one planar lattice is uniformly bounded above, e.g. by the area pigeonhole argument on a fixed large disk. Hence for each fixed d the error is o(R²). No sieve uniform in d is required.

For any fixed finite set of primes, a primitive point cannot belong to pΛ_N for any of those primes. Inclusion–exclusion over that fixed set bounds the mass of any fixed open rectangle in a subsequential empirical limit by its area times the product of (1−1/p²) over that set (use the open-set inequality of weak convergence). Now increase the finite set. Every limit probability density is bounded almost everywhere by c=1/ζ(2), and is supported in the fixed half-disk of radius C. In particular the axis or an individual row cannot carry a limit atom in this regime.

## Integer determinant lines replace the thick-strip boundary error

Fix a primitive u∈Λ_N in the radius-CR disk. Each nonempty line det(u,v)=k, k∈Z, meets Λ_N in a translate of Z u. Thus for nonzero |k|≤δR² there are at most 2⌊δR²⌋ lines, each with O(1+R/|u|) points in the disk. The zero line contains no distinct projective direction that we count.

We have Σ_i 1/|T_N v_i|=O_C(R). Indeed at most one representative is on the shortest line, contributing ≤1/λ_N=O(R). Off that line every vector has norm at least 1/λ_N. For s≥1/λ_N the row bound for the ball is O((1+sλ_N)(1+s/λ_N))=O(s²), using the uniform upper bound for λ_N. Summing inverse norms in dyadic annuli up to CR gives O_C(R). Consequently the normalized proportion of non-diagonal pairs with determinant magnitude /R² at most δ is O_C(δ), **with no additive strip error**. Integrating this tail from δ=e^(−L) to zero shows the logarithm is uniformly integrable. For each fixed cutoff −L, the truncated determinant logarithm is continuous and bounded on the compact support; inclusion of diagonal terms changes its pair average by O(L/N). Letting L grow now passes the whole normalized pair energy to each subsequential density limit. The difference between the sample statistic displayed above and the normalized off-diagonal energy is −log(N)/N, since there are N(N−1) ordered distinct pairs.

## Sharp constant and the remaining escape

For any such density ρ write f(θ)=∫ρ(r,θ)r dr, with θ modulo π. At fixed f, monotonicity of log r makes the radial integral smallest by filling each ray with density c up to r²=2f/c. The resulting lower bound on the pair energy is
```
log(1/(π c))−1
 + ∫ f log(π f) dθ
 + ∬ f(θ)f(φ) log(2|sin(θ−φ)|) dθ dφ.
```
The last two terms have nonnegative sum by [Carlen–Loss, Theorem 1 on the circle](https://gdz.sub.uni-goettingen.de/download/pdf/PPN359089402_0002/PPN359089402_0002.pdf#page=99), with angular coordinate doubled. Their equality densities and radial saturation give the stated half-ellipses. This connects the discrete argument to the shape theorem without assuming that the discrete points densely fill a fixed measurable set.

If a family bounded in these real frames beats the disk coefficient along a subsequence, then along that subsequence Rλ_N must stay bounded after possibly restricting further: otherwise apply the theorem on a divergent subsubsequence. A bounded Rλ_N confines the original directions to bounded values of one primitive integral linear functional. Indeed after the above rotation it corresponds to det(u,v) for the shortest vector u; its absolute value is at most CRλ_N. Thus the still-open bounded-frame escape is a **bounded number of lattice rows**, not a progressively denser thin cloud. Unbounded enclosing radius in every real normalized frame is not ruled out either. There is no global optimum or arithmetic height claim.
