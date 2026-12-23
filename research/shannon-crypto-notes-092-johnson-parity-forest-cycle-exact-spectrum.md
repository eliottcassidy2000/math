# Uniform set intersections: forest independence and exact Johnson cycle defect

Source [000092](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000092-alekhnovich-kem-size-lower-bound/README.md) motivates independent random sets and overlap parity. This is an independent graph/association-scheme theorem, with no applied cryptographic technique.

At every vertex of a simple graph put an independent uniform k-subset of [n], k≤n/2. Give each edge sign (-1)^|A∩B|. On every forest the edge signs are mutually independent with common mean β: eliminate leaves, since conditional on its neighbor's set, a leaf edge has a constant distribution independent of the other sets. Cycles have a different exact law.

Let K act on functions on the k-subsets with kernel (-1)^|A∩B| / binom(n,k). For j=0,...,k its eigenvalues and multiplicities are
 λ_j=(-2)^j [z^(k-j)](1−z)^(k-j)(1+z)^(n−k−j)/binom(n,k),
 d_j=binom(n,j)−binom(n,j−1).
Here binom(n,−1)=0 and λ_0=β. Therefore for a simple cycle of length ℓ≥3,
 E product(edge signs)=tr K^ℓ=Σ_j d_j λ_j^ℓ.
In particular every even cycle has nonnegative excess over the independent sign prediction β^ℓ.

Proof: for a j-set T, put f_T(B)=1[T⊂B] and W_j=span of these. They are nested, since summing f_T over T containing a fixed (j−1)-set gives (k−j+1) times the latter indicator. Their dimensions are binom(n,j): the incidence operator from j-sets up to k-sets is injective, as the up/down operators U,D on subset levels obey D U−U D=(n−2s)I at level s, so ||Uv||²=||Dv||²+(n−2s)||v||² gives injectivity before the middle. Composed U maps are the inclusion operator times factorial. The image Kf_T at A depends only on u=|A∩T|, and equals
 (-1)^u [z^(k-j)](1−z)^(k-u)(1+z)^(n−j−k+u) / binom(n,k).
Expand as a polynomial in binom(u,i) (i≤j). Its top Newton coefficient is the jth finite difference at 0; the binomial sum produces the stated λ_j. Lower terms belong to W_(j−1). Since K is symmetric, W_j ∩ W_(j−1)^perp is an eigenspace with the stated multiplicity. Finally expanding tr K^ℓ equals averaging the cycle product over all independent vertex sets.

## Square-root collision regime: exact leading defect
Assume k/√n→c>0 and fixed even cycle length 2r≥4. Then
 β→exp(−2c²),
 n^(r−1)(E product−β^(2r)) → (2c exp(−2c²))^(2r).
Indeed λ_1=−2k(n−k)/(n(n−1)) times the mean parity for two (k−1)-sets on n−2 elements; thus √n λ_1→−2c exp(−2c²). The mean-parity limit follows by factorial moments: for overlap H, E binom(H,s)=(k)_s²/(s!(n)_s); expanding E(1−2)^H gives the exponential series, dominated uniformly by C^s/s! because k=O(√n). For j≥2, triangle inequality on the polynomial coefficient gives
 |λ_j|≤2^j binom(n−2j,k−j)/binom(n,k)≤(C'/√n)^j,
 by the product of j falling-factorial ratios (valid uniformly j≤k). Since d_j≤n^j/j!, their sum at power 2r is O(n^(2−2r)). The j=1 term alone gives the displayed limit. Hence the shortest bipartite cycle, a 2×2 rectangle, has an order-1/n defect, while the six-edge cycle has order-1/n². Named edge pairs on forests cannot see it. This gives a precise matrix-vs-tournament relational-moment analogy without asserting equivalence of all their identities.

## Archive connections
- [binomial-frobenius-shortest-cycle-and-mark-loss.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/binomial-frobenius-shortest-cycle-and-mark-loss.md)
- [cycle-syndrome-ordered-candidates.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cycle-syndrome-ordered-candidates.md)
- [capped-prime-deletion-rectangle-and-marked-slide.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/capped-prime-deletion-rectangle-and-marked-slide.md)
The binomial Frobenius return card recovers a complete cycle profile from one shortest extension; here cycle products instead read full spectral power sums. The faulty cycle syndrome is a one-bit parity defect; here the first nonforest correlation is exactly a positive even-power trace. The capped deletion rectangle and slide counts named predecessor pairs by a separable chart, whereas the present 2×2 rectangle encodes an irreducible cycle correction. Peer connection: the Walsh short-relation theorem distinguishes local independence from longer circuit constraints; the Johnson eigenvalue ladder gives an exact quantitative version for a nonuniform sign ensemble.
