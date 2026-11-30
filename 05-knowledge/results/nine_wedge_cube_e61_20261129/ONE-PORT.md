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
orders respect these conditions. Each of the \(u\) pair swaps preserves the port conditions, and only one ordering of each pair can be directed. Sum over gaps and maximize over \(d\) to bound \(c_r\). Also partition the original permutation into consecutive blocks of six, five and two. Respectively at most 45 of 720, 15 of 120, and one of two orders can qualify, giving an independent cap on \(c_1\).

The program searches the resulting box with \((r-1)!\mid c_r\), \(c_1\) positive odd, using integer intervals from the largest return count down. It suffices to test widths through 121: every nonconstant basis function \(r!{122\brace r}\) in these orders already exceeds the upper end of the search interval, and increases thereafter; constant profiles are handled by the cap on \(c_1\). Smaller sources embed at exactly order \(n\) by adjoining ordinal singleton vertices, preserving every width. [Interval search and exact arithmetic](port_sieve.py)

| Maximum source order | Minimum distance to \(E_{61}\) in the relaxed integer box |
|---:|---:|
| 9 | 1,152,921,504,606,781,441 |
| 10 | 1,152,921,504,606,322,689 |
| 11 | 2,058,583,387,775 |
| 12 | 567,073 |

These are lower bounds for genuine tournaments. Even the order-twelve bound excludes the entire interval from \(E_{61}-567072\) through \(E_{61}+567072\). Ordered joins of several growing blocks and the earlier [strong lower witnesses](../chanpak_e61_compact_volchkov_20261122/STRONG-90.md) have different profiles.

## The square-root error is asymptotically unavoidable

**PROVED.** Fix a marked source, or a finite catalogue of them, and any constant \(K>0\). At all sufficiently large exponents, every width satisfying \(|H(w)-E_p|\le K2^{p-1}\) has exactly two possible visit counts, with \(c_2=2^j\), and satisfies
\[
 w=2p-1-j,\qquad H(w)-E_p=2^{p-1}+c_1-2c_2.
\]
Conversely every source of this form gives this exact difference at the indicated width. The leading error lies above the target and is asymptotic to \(\sqrt{E_p/2}\). For a fixed chart, all other widths at large \(p\) have error at least \(cE_p/p^A\) for some positive constants \(c,A\) depending on the chart.

Indeed in a fixed small relative neighborhood of \(E_p\), \(R\ge2\) and \(w\asymp p\). The lower exponential terms relative to \(c_R R^w\) are \(O(((R-1)/R)^w)\). If \(c_RR^w\ne2^{2p-1}\), the linear form
\[
                    \log c_R+w\log R-(2p-1)\log2
\]
has absolute value at least \(c p^{-A}\) by the linear-forms-in-logarithms theorem for fixed positive rational bases (omit the first logarithm if its argument is one). The other exponential terms and the relative shift \(2^{-p}\) are too small to cancel this gap. When equality holds, \(R,c_R\) are powers of two; the factorial divisor rules out \(R\ge4\). Thus \(R=2\), where the height is exactly \(c_2 2^w+c_1-2c_2\). This proves the stronger quantitative version of the bounded-offset result. [Matveev, linear forms in logarithms](https://doi.org/10.1070/IM2000v064n06ABEH000314)

There is a **size consequence even when the source changes with the exponent**. There exists an effective absolute \(a>0\) such that an integer hit with \(|H(w)-E_p|\le 2^{p-2}\) requires
\[
                         n\ge a\,\sqrt p/(\log p)^2
\]
for all sufficiently large \(p\), where \(n\) is the source order before widening. This estimate is asymptotic. The exponent-61 claims use the finite computations instead.

Here are the uniform estimates. Assume \(3\le n\le a\sqrt p/(\log p)^2\) with small enough \(a\); bounded smaller orders are already covered. The ordinary permutations and choices of gaps give \(c_j\le(n-1)!2^n\). In the power basis, \(\sum |b_j|\le\exp(Cn\log(2n))\) with absolute \(C\), by the binomial expansion above. The height upper bound \(H(w)\le\exp(Cn\log(2n))R^w\) forces \(w\gg p/\log(2n)\). In particular \(w\ge R\), while fixing the first \(R\) positions of a surjection gives \(H(w)\ge R^{w-R}\) and hence \(w=O(p)\). Consequently the relative error from omitting all bases below \(R\) is at most \(\exp(Cn\log(2n)-w/R)\). The homogeneous case \(R=1\) is excluded by the same height upper bound.

In Matveev's bound the height factors of the three rationals \(c_R,R,2\) have product \(O(n(\log(2n))^2)\), and the logarithm of the largest exponent is \(O(\log p)\). A nonzero linear form thus has magnitude at least \(\exp(-C' n(\log(2n))^2\log p)\). Since \(w/R\gg p/(n\log(2n))\), choosing \(a\) sufficiently small puts both the omitted terms and \(O(2^{-p})\) below this lower bound, even after fixed constant factors. The linear form must vanish. In the remaining \(R=2\) case the exact error is \(2^{p-1}+c_1-2c_2\); the last two terms are \(o(2^{p-1})\) under the assumed bound on \(n\). This contradicts the prescribed error. All constants in the source bounds and the logarithmic estimate are effective.

## The closest actual chart and physical edge from nine

**FINITE-EXACT.** Among all sources of at most nine vertices with one transitive substitution of any width, the closest individual height to \(E_{61}\) is \(2^{121}-739\). Among those of at most ten it is \(2^{121}-3209\). Among single physical gain-two reversals **outside the growing block**, with source order at most nine and the same width on both sides, the closest midpoint is
\[
        2^{121}-68=E_{61}+2^{60}-68.
\]
Its actual endpoints are \(2^{121}-69\) and \(2^{121}-67\). These are exact optima for the specified models. Other extension grammars, including several growing blocks, remain open at this target.

For orders nine and ten the coefficient sieve, run on the entire interval \(|H-E_{61}|\le2^{60}+1\), leaves only profiles with \(r\le2\) and \(c_2 2^w=2^{121}\). The allowed widths in the relaxed box are respectively 106 through 121, and 103 through 121. In this interval it remains to minimize \(b=c_1-2c_2\) among actual sources with a power-of-two \(c_2\).

In a returning source of cap two, every arc from an outneighbor of the port to an inneighbor shares a fixed endpoint with every other such arc. Otherwise two disjoint returns concatenate and the usual path insertion adds the unused vertices, giving three visits. Conversely three visits require two disjoint returns. The return arcs form a bipartite graph, so a common vertex belongs to all of them. Up to reversing the whole tournament, it is an outneighbor \(a\). Deleting \(a\) leaves an ordinal sequence \(I\to W\to O\): the inneighbors of the port, its growing chain, and the other outneighbors. The apex \(a\) loses to the entire chain and has arbitrary contacts on \(I,O\). [Matching and retention theorem](../chanpak_reader_retention_20261115/MATCHING_AND_RETENTION.md)

For a side with apex let \((h,P,Q,S,K)\) denote the ordinary path count, the number of ordered two-slot covers whose second path starts at an apex outneighbor, the corresponding first-path endings at apex inneighbors, the number of full paths ending at apex outneighbors, and the path count including the apex. Empty slots are permitted, but cannot supply a starting or ending vertex. The [shared-apex product](../chanpak_shared29_midpoint_20261129/PORTS.md) applied twice gives
\[
 c_2=P_I(h_O+Q_O),\qquad b=h_O(K_I-P_I+S_I)+h_I(K_O-h_O).
\]
This gives a short complete enumeration by sorting the two sides independently. Both factors of \(c_2\) must be powers of two. For each side, enumerate its tournament up to isomorphism and every labeling of its apex contacts. Both extrema occur with \(O\) empty. With its convention of zero-indexed outgoing masks, [the generator](port_stars.py) returns these witnesses:

| Source order | Outgoing masks on \(I\) | Apex beats mask | \(c_2\) | \(b\) | Width |
|---:|---|---:|---:|---:|---:|
| 9 | 94,76,56,112,98,67,4 | 95 | 1024 | −739 | 111 |
| 10 | 102,220,248,209,225,138,160,1 | 254 | 4096 | −3209 | 109 |

For a gain-two pair in this window, equality of the width forces equality of the two dyadic slopes. Its unit-width seeds therefore already differ by two. From the complete nine-site census, retain the 23,661 upward physical arcs, mark each possible untouched port, and require a positive dyadic common two-visit coefficient on both orientations. The return-star test determines the cap. Counting Hamilton paths after doubling the port gives the coefficient as \((H(2)-H(1))/2\). There are exactly 24 incidences in this representative-weighted calculation, with minimum lower offset \(-69\). One witness has rowwise strict upper triangle `111111011111111111000111111111111111`, seed height 443, port 8 and ordinary arc at zero-based upper-triangle index 24. The common slope is 256, so width 113 gives the claimed pair. Padding smaller sources by singleton vertices preserves all counts. Since there is a witness inside the window with room for both endpoints, an improvement would also have both endpoints inside the search.

Run `python3 -B port_sieve.py`, then `python3 -B port_stars.py 9` and `python3 -B port_stars.py 10` with nauty's `gentourng` installed. To reproduce the physical search use the census executable in [CUBE.md](CUBE.md) and the [unit-pair filter](port_units.cpp):

```sh
c++ -std=c++17 -O3 port_units.cpp -o /tmp/nine-port-units
gentourng -q 9 | /tmp/nine-wedge-census 9 --edges | /tmp/nine-port-units
```
The same individual and midpoint optima have the form \(2^{2p-1}+b\) for all sufficiently large \(p\), by the logarithmic dichotomy on the finite source catalogues.
