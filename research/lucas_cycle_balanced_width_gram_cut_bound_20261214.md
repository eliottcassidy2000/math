# A width-sensitive Lucas cycle cut bound from coordinate matchings

The [sharp cycle ratio](https://github.com/eliottcassidy2000/math/commit/d497d00d2c826934c06852d6ca451444e26abd27) approaches \(1/2\) when the low-word width grows with the cycle. The [extremal-width theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/fdc4e0533b9dbfa6edefdd474db1927f58744847/cards/marked-ray-escape/lucas-cycle-extremal-width.md) shows that equality needs a balanced equidistant panel. For a **balanced** panel with only \(m\) active low bits, a better bound follows from an explicit lottery over perfect matchings. It also prices the exact contribution of correlations between bits.

Let \(N\) be even, let the \(N\) cycle prefix words have Hamming width \(m>0\), and suppose each nonconstant coordinate has \(N/2\) ones. Discard any constant coordinates. Put \(X\in\{\pm1\}^{N\times m}\) for the sign matrix, \(r=\operatorname{rank}X\), \(M=mN/2\) for the true cycle price, and \(C_{\mathrm{dis}}\) for the best **integral** disjoint cut bank. Then
\[
\frac{C_{\mathrm{dis}}}{M}
 \ \ge\ \frac12+\frac{\|X^{\mathsf T}X\|_F^2}{2m^2N^2}
 \ \ge\ \frac12+\frac{1}{2r}
 \ \ge\ \frac12+\frac{1}{2\min(m,N-1)}.
\]
Equivalently the first lower bound is
\[
\frac12+\frac{1}{2m}
    +\frac{\|X^{\mathsf T}X-NI_m\|_F^2}{2m^2N^2}.
\]
Thus a narrow bank does not merely fail to attain the unrestricted extremum; it has an explicit larger ratio, with an exact quadratic correction from the off-diagonal sign correlations. Fractional cuts are unnecessary for this bound.

## Proof: choose a coordinate, then pair across its two sides

On a cycle the disjoint cut charge is the maximum weight of a matching on edge addresses with weight \(d_{ij}\) the Hamming distance of the prefix words. Choose uniformly one of the \(m\) active coordinates, then a uniformly random bijection between its two half-sized color classes. This creates a genuine perfect matching. Its probability of using the pair \(ij\) is
\[
                   \frac{2d_{ij}}{mN},
\]
because that pair is separated by exactly \(d_{ij}\) possible chosen coordinates, and then has matching probability \(2/N\). The expected matching weight is therefore \(\frac{2}{mN}\sum_{i<j}d_{ij}^2\).

For \(G=XX^{\mathsf T}\), \(d_{ij}=(m-G_{ij})/2\), and \(X^{\mathsf T}\mathbf1=0\) by balance. Sum over ordered pairs, including the zero diagonal distances, to get
\[
\sum_{i<j}d_{ij}^2=\frac{N^2m^2+\|G\|_F^2}{8}.
\]
A best matching is at least the expected one, and \(\|G\|_F=\|X^{\mathsf T}X\|_F\). Cauchy–Schwarz over its \(r\) nonzero eigenvalues gives \(\|G\|_F^2\ge (Nm)^2/r\). The diagonal entries of \(X^{\mathsf T}X\) are exactly \(N\), which gives the correlation form of the bound. This is a different lottery from a uniform perfect matching on all \(N\) times: it explicitly respects one of the actual binary marks before taking the average.

## Sharp width examples and a perturbative corollary

Let \(m=2^d-1\), use the \(m+1\) binary simplex words on these active coordinates, and repeat every word equally often. Then \(N\) is any positive multiple of \(m+1\). The panel is balanced and its \(m\) sign columns are orthogonal with norm squared \(N\). A pair of distinct profiles has distance \((m+1)/2\) and equal profiles have distance zero. There exists a perfect matching with no equal-profile pair (pair the distinct profiles in pairs and copy that pairing through the repeats). Its cost is \(N(m+1)/4\), which is also an upper bound even for fractional cut prices because no pair is heavier. Thus the width-dependent ratio \((m+1)/(2m)\) is **sharp at arbitrarily large dyadic cycle lengths with the width held fixed**, by taking a dyadic multiple of \(m+1\) in the Lucas incidence cycle. More generally a normalized Hadamard matrix of order \(m+1\) gives this same equal-repeat construction whenever the desired cycle length is a multiple of \(m+1\).

If the observed panel is not balanced, let \(B=\sum_j(N/2-k_j)\), with \(k_j\) the minority count in each active bit. Balance it by \(B\) individual majority flips. A fixed perfect matching's score changes by at most one per flip, since a flipped bit belongs to one matched pair. The balanced price is \(M+B=mN/2\). With \(\alpha=\frac12+\frac1{2\min(m,N-1)}\), this gives
\[
 C_{\mathrm{dis}}\ge \alpha(M+B)-B.
\]
Take the maximum with the previous uniform-matching bound when the imbalance term is large. This perturbative statement claims no unconditional width-only bound without balance, and neither statement assumes any independence of real prime signs.

Archive routes: [Ramanujan's finite trace read](../05-knowledge/results/ramanujan_gl_n_spherical_toeplitz_inertia_trace_budget_20261212.md) motivates measuring Gram energy rather than only pair counts; [the projective-square carousel deletion](../05-knowledge/results/nemenyi_even_carousel_projective_square_optimal_local_deletion_20261212.md) keeps the preserved balance while choosing an aligned move; [the 89-state Golay pants split](../05-knowledge/results/golay23_89_torsion_pants_minimal_gluing_erdos_20261212.md) distinguishes equal labels from distinct representatives when repeating a marked block. This is synthetic cut geometry at radius zero, not a prime wall theorem.
