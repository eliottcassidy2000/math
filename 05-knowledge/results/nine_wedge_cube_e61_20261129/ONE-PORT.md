# How closely one growing transitive block can follow a perfect number

Let \(E_p=2^{p-1}(2^p-1)\) for integer \(p\ge2\). Choose a finite tournament and a marked vertex; replace it by a transitive tournament of arbitrary positive width \(w\), preserving the external contacts. Write \(H(w)\) for the resulting ordinary Hamilton path count.

**PROVED.** For any finite collection of such marked tournaments and any fixed error bound \(D\), there are only finitely many exponents \(p\) for which any choice of source and any width gives \(|H(w)-E_p|\le D\). Width and exponent may be chosen independently, even adaptively. This also applies when the finite collection consists of all corners of any fixed family of physical corrections. The earlier [four-width obstruction](../chanpak_decimal_kernel_20261122/TRANSITIVE-PORT-FILTER.md) concerned a prescribed affine relation between the two indices.

The inherited compressed-word expansion is
\[
 H(w)=\sum_{r=1}^R c_r\,r!{w\brace r}=\sum_{j=1}^R b_j j^w,
 \qquad b_R=c_R>0,\qquad (r-1)!\mid c_r.
\]
Between \(r\) occurrences of the marked symbol in a compressed path are \(r-1\) nonempty excursions with disjoint ordinary vertices. They may be permuted freely. The fillings of the marked symbol are surjections onto its ordered visits, with the elements of each fiber used in their determined increasing order. [Homogeneous reader factorial theorem](../chanpak_carry_admission_20261115/RICH_CORE_ADMISSION.md)

Suppose one source and integer offset \(d\) give infinitely many exponents with \(H(w)=E_p+d\). Pass to an infinite sequence with both \(w,p\) tending to infinity. Combine the two constant terms and discard zero coefficients in the equation between the surviving terms \(b_jj^w\) for \(j>1\), the possible constant, \(-4^p/2\), and \(2^p/2\). For each solution partition these finitely many terms into minimal vanishing subsums. Fix the partition along an infinite subsequence. Within each part divide by one of its terms. The resulting ratios, apart from fixed rational coefficients, are in a finitely generated multiplicative group. The nondegenerate unit-equation theorem gives only finitely many ratio tuples, so we may fix all the ratios on a further infinite subsequence. [Evertse–Schlickewei–Schmidt, Theorem 1.1](https://annals.math.princeton.edu/2002/155-3/p04)

Two different bases \(j^w,k^w\) cannot have constant ratio, and neither can the two exponential terms in \(p\). A constant cannot belong to a part with an unbounded term. Consequently each of the two terms in \(p\) pairs with exactly one term from the source, with exact cancellation. The larger one pairs with the larger base \(R\), giving \(c_R R^w=2^{2p-1}\). Both \(R\) and \(c_R\) are powers of two. The smaller base must also be a power of two greater than one by its matching with \(2^{p-1}\) and integrality of its coefficient. Hence \(R\ge4\), putting the odd divisor 3 in \((R-1)!\mid c_R\), a contradiction. Taking the finite union over offsets and sources proves the result. In particular, in any strategy with just one growing homogeneous block and bounded error, the required quotient sizes tend to infinity along every infinite sequence of successful exponents.

## An interval computation at exponent 61

**FINITE-EXACT coefficient exclusions.** There is a short integer computation on a superset of all legitimate profiles. For a source of order \(n\), put \(m=n-1\). Arrange its \(m\) ordinary vertices and choose the \(r\) insertion gaps for the marked symbol. Between successive visits there must be at least two ordinary vertices, since one vertex cannot both beat and lose to the port. Thus \(r\le\lfloor(n+1)/2\rfloor\). For each allowed choice of gaps let \(o,i\) be the numbers of forced outneighbor and inneighbor positions immediately next to a port, and let \(f=m-o-i\). In each interval of remaining free positions choose consecutive disjoint pairs; write \(u\) for the sum of the floors of half their interval lengths. If the outdegree is \(d\), at most
\[
                     (d)_o(m-d)_i\,f!/2^u
\]
orders respect these conditions. Each of the \(u\) pair swaps preserves the port conditions, and only one ordering of each pair can be directed. Sum over gaps and maximize over \(d\) to bound \(c_r\). Also partition the original permutation into consecutive blocks of five and two. At most 15 of the 120 orders on any five vertices and one of the two orders on two vertices can qualify, giving an independent cap on \(c_1\).

The program searches the resulting box with \((r-1)!\mid c_r\), \(c_1\) positive odd, using integer intervals from the largest return count down. It suffices to test widths through 121: every nonconstant basis function \(r!{122\brace r}\) in these orders already exceeds the upper end of the search interval, and increases thereafter; constant profiles are handled by the cap on \(c_1\). Smaller sources embed at exactly order \(n\) by adjoining ordinal singleton vertices, preserving every width. [Interval search and exact arithmetic](port_sieve.py)

| Maximum source order | Minimum distance to \(E_{61}\) in the relaxed integer box |
|---:|---:|
| 9 | 1,152,921,504,606,781,441 |
| 10 | 1,152,921,504,606,322,689 |
| 11 | 2,058,583,387,775 |
| 12 | 1,035 |

These are lower bounds for genuine tournaments. Even the order-twelve bound excludes the entire interval from \(E_{61}-1034\) through \(E_{61}+1034\). Ordered joins of several growing blocks and the earlier [strong lower witnesses](../chanpak_e61_compact_volchkov_20261122/STRONG-90.md) have different profiles.
