# The complete Witt projective bank reads every Smith step

This refines the [top-digit Witt distance](https://github.com/eliottcassidy2000/absolute-shtuka/blob/cf22a28a648705e66bf9f4fe9630c38102025756/notes/witt-chart-exact-error-distance-and-robust-binary-veto.md). Let R=W_L(F_q), and read the difference map M:R^r→R^s on every primitive projective line of R^r, with representative generator fixed up to multiplication by a unit. The valuation of its output is independent of that choice. An output that vanishes to precision j is recorded as having valuation at least j.

Let a_i be the r Smith exponents of M, including a_i=L for null directions, and E_j=Σ_i max(0,j−a_i). If P_j is the number of projective lines whose output vanishes mod p^j, then, for 1≤j≤L,

    P_j = [q^(rL−E_j) − q^(r(L−1)−E_(j−1))] / [(q−1)q^(L−1)].

Indeed q^(rL−E_j) counts **all** solutions in R^r by Smith form. A nonprimitive solution is p times a unique vector at precision L−1, which must solve the problem at precision j−1, giving the second term. Every remaining projective line has exactly (q−1)q^(L−1) primitive representatives. This subtraction matters: the all-vector count alone is not the projective observer.

The complete histogram recovers the full Smith spectrum without picking a generator for each incidence. Put C₀=q^(rL); then successively

    C_j = (q−1)q^(L−1) P_j + q^(−r) C_(j−1).
    E_j = rL − log_q C_j.

The difference E_j−E_(j−1) counts exponents <j. Thus the histogram measures **integer multiplicities**, not just the set of bad primes or the first active rank. It still does not identify the named kernel subspace: different maps in the same Smith orbit have the same histogram.

## Distance by first differing digit

For fixed first nonzero digit c<L, the smallest full-word distance occurs for a rank-one difference p^c times a primitive scalar functional into one target coordinate. Indeed, in Smith coordinates any other nonzero constraints can only shrink the zero set of that first constraint. The fraction of all lines on which this minimum-weight difference vanishes is exactly

    q^(−(L−c)) · (1−q^(1−r))/(1−q^(−r)).

At c=L−1 this yields the usual minimum distance q^[L(r−1)]. Earlier differences are strictly farther apart for r≥2, but the gain disappears if we discard all higher lifts of a marked first-digit line. The complete bank has a genuine multiscale distribution; a single residue representative need not have it.

Archive draws: the [Tate torsion ramification blindness](https://github.com/eliottcassidy2000/math/blob/5ae902e1d0b10e9ce18d44e922a96f1fd498d7bb/05-knowledge/results/kaczynski_tate_torsion_functor_ramification_blindness_20261214.md) motivates measuring thickness and not just detection; the [Rule 90 odd-prime Smith conductor](https://github.com/eliottcassidy2000/math/blob/5ae902e1d0b10e9ce18d44e922a96f1fd498d7bb/research/rule90-all-odd-side-prime-smith-conductor-recursion.md) motivates separating successive depths; the [quarter-trace edge seam](https://github.com/eliottcassidy2000/math/blob/5ae902e1d0b10e9ce18d44e922a96f1fd498d7bb/05-knowledge/results/quarter_traces_94_tiling_edge_seams_20261209.md) suggests pricing the marked projection rather than treating an aggregate trace as reconstruction.
