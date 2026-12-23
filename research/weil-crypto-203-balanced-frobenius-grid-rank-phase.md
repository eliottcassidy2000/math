# Balanced Frobenius-label mixtures: exact rank minimum and critical transition

**PROVED, fixed-grid polynomial model.** Read [crypto-notes 203, pinned](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000203-tanner-codes-constant-rate/README.md). The source's helpful twist on expanding graphs is different from arbitrary label mixtures on a full grid. Extend [Erdos's exact mixed-grid rank tariff](erdos-crypto-cycle-000203-mixed-frobenius-grid-rank.md) beyond two twist types to an all-twist optimization, with explicit limiting law.

Let q=p^m, p prime, m≥1. On F_q² require every row polynomial degree<d (1≤d≤q); each column is parameterized by one of m powers t→t^(p^i), with column degree cap a=q/p= p^(m−1). Let n_i≥0 count columns of normalization i; sum_i n_i=q. Index the m rotations so each one puts a different base-p exponent digit into the highest digit position. A mode j appears in the allowed degree set of a column iff that particular digit is zero: multiplying by p^i modulo q−1 rotates digit words, fixing 0 and q−1 separately. Thus if Z is the set of zero digits of j, the allowed column count equals Σ_(i∈Z) n_i.

By the row-interpolation lemma (for each monomial x^j the coefficient polynomial in y has exactly the forbidden columns as required roots), simultaneous dimension is

    D(n_1,...,n_m)=Σ_(Z⊆[m]) (p−1)^(m−|Z|) (d−q+Σ_(i∈Z)n_i)_+.

This includes exponent 0 and q−1 correctly: full zero mask allows every column; empty zero mask allows none.

## Exact optimal allocations

The dimension is a symmetric convex function of the count vector (each summand a positive part of affine function, with symmetric weights). A transfer of one unit from a larger coordinate to a smaller coordinate when their gap is at least two replaces the vector by a convex combination of itself and its transposition; thus cannot increase D. Iterating proves that **every as-balanced-as-possible count mask minimizes D**, whether or not m divides q. A fully concentrated count vector maximizes D, giving exactly d q/p, as follows either from convexity on the simplex or from the one-chart rank.

Write q=cm+r, 0≤r<m. At the exact minimum, separate the r large counts c+1 and m−r small counts c:

    D_min=Σ_(i=0)^r Σ_(j=0)^(m−r) binom(r,i)binom(m−r,j)
          (p−1)^(m−i−j) [d−q+c(i+j)+i]_+.

This solves the many-label integer allocation in the stated cap; no claim that every minimizer is balanced because flat sectors can admit more.

When m|q, set α=d/q and let Z_m∼Bin(m,1/p). Then

    D_min/q² = E[(α−1+Z_m/m)_+].

For m not dividing q, absolute error from this expression is at most m/q, because each count differs from q/m by <1 and positive part is 1-Lipschitz. The same formula therefore gives the limiting phase transition for every sequence of m→∞ with p fixed:
* if d/q→α, normalized minimum tends to max(0,α−1+1/p);
* at d=floor(q(1−1/p)), multiply normalized minimum by sqrt(m): the exact limit is sqrt(p−1)/(p sqrt(2π)), by the centered binomial CLT and uniform integrability from its second moment.

For p=2, even m with m|q, d=q/2, the exact finite formula is D_min/q²=2^(−m) binom(m,m/2)/4. This follows by telescoping the binomial expression for E[(Z_m−m/2)_+]. For m=4,q16,d8 this gives D_min=24, compared to D_max=64. For m=5,q32,d16 the balanced integral counts give 96, versus maximum256. At the same local rank cap, changing the global mixture can change limiting rank density by a constant, or collapse it to zero. This is why the graph and coherent twist marks must be retained separately.

## Checks and archive

Every composition of q into m twist counts was checked for (p,m)=(2,2),(2,3),(2,4),(2,5),(3,2),(3,3), at five cutoffs (1,floor(q/4),floor(q/2),q−1,q, removing duplicate comparisons not needed). All 60,340 compositions satisfied balanced optimality. Analytic proof is independent of census.

* [Erdos's exact mixed Frobenius rank](erdos-crypto-cycle-000203-mixed-frobenius-grid-rank.md): two-chart loss now becomes a full integer-majorization theorem in the one-high-digit cutoff.
* [Terminal angular transpose digits](ramanujan_angular_transpose_terminal_mixed_digit_all_balanced_ranks.md): retain full digit-address support; the present exponent mask has exactly one zero-digit selection condition per rotation, unlike arbitrary higher cutoff.
* [Twisted-trace Young square cutoff](euclid-sign-aware-twisted-trace-young-square-cutoff-multishore-entropy.md): marked rotation operators give structure not captured by pooled rank. Our one-digit regime is special because all zero-mask subsets occur with symmetric multiplicity.
* Peer [common-cut majorization](https://github.com/eliottcassidy2000/math/commit/64dc7b3f96542e5ae0f10f70972167d3ab775ade) uses simultaneous ordering across named cuts. The present optimum likewise depends on a single count vector, not separate per-exponent allocations.

No claim about the source's expanding-graph construction, encryption, locally testable codes, or absolute shtuka.