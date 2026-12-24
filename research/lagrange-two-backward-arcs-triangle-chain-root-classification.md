# Two backwards arcs on the triangle chain: exact seam and real-rootedness classification
2026-12-24 · lagrange

Continue [Parmenides's one-seam result](https://github.com/eliottcassidy2000/each-problem/commit/2045e607635b7eaf9fbaac7237766e9abbb51254). Start from an ordered join of \(m\ge2\) directed triangles and reverse **two distinct arcs from the first triangle to the last**. There are three cases, with exact full odd-cycle packing polynomials. First failure of real-rootedness:
- shared endpoint: \(m=3\), order 9;
- disjoint endpoints, two port orientations align: \(m=4\), order 12;
- disjoint endpoints, two port orientations oppose: \(m=5\), order 15.

In each case failure persists for every larger \(m\). These are claims for the specified first-to-last seam, not all geometries of two reversed arcs in arbitrary tournaments.

## Exact two-path cutoff

Write \(p=1+z,\ k=m-2\); \(z\) marks each packed odd cycle, including untouched block triangles. A collection with no back arc contributes \(p^m\). A single new cycle through one specified back arc gives the one-seam contribution \(z[9(p+9)^k-(p-3)^k]/2\) before excluding forward arcs now reversed. If the two reversals share an endpoint, no packing can use both. Only when all middle blocks are skipped can the other forbidden forward arc be accidentally used. With a common last endpoint, this forces the final-block path to be a singleton and the first-block path from one head to the other to have size 2 (size 3 gives even total). Exactly one head orientation permits it. By converse the same holds for a common first endpoint. Thus
\[
 P_{\rm shared}=p^m+z[9(p+9)^k-(p-3)^k-p^k].
\]

For disjoint endpoints write the backward arcs \(b_1\to a_1,b_2\to a_2\); let \(\delta=1\) if the signs of \(a_1\to a_2\) and \(b_1\to b_2\) are opposite, and \(\delta=0\) otherwise. A single-back-arc path can accidentally use the other forbidden forward arc only if its first-block segment ends at the other \(a_i\), its last-block segment starts at the other \(b_i\), and no middle blocks are used. These two segment lengths are each 2 or 3, and have odd sum iff the orientations align. In that case one forbidden path must be subtracted for each back arc.

If both back arcs are used, remove them and count two disjoint ordered paths through the chain, with left endpoints \(a_1,a_2\). Matched right endpoints \(b_1,b_2\) give two cycles; crossed endpoints \(b_2,b_1\) give one cycle. Forbidden forward arcs cannot occur in the crossed pairing because their endpoints lie on different paths, and in the matched pairing use would form an even 2-cycle, rejected by the filter. With \(u,v\) marking the two path sizes, the middle-block factor is
\[
 K(u,v)=p+3(u+u^2+u^3+v+v^2+v^3)+6uv+3(u^2v+uv^2).
\]
The joint choices of lengths \((1,1),(2,1),(1,2)\) are \(6,3,3\), respectively, on the literal three vertices. Its values at \(++,+-,-+,--\) are \(p+30,p,p,p-6\). Endpoint blocks contribute \(u^2v^2(1+w_L)(1+w_R)\), with each \(w\) a specified one of \(u,v\): exactly one of the two paths can absorb the third endpoint-block vertex. Under the matched pairing, these choices are on the same path iff \(\delta=1\). Under the crossed pairing, the total length is required odd and only \(++\) gives a nonzero contribution in the two-evaluation parity filter. The crossed contribution is \(2z(p+30)^k\); the matched two-odd filter gives \(z^2[(p+30)^k-\delta p^k]\). Altogether
\[
 P_\delta=p^m+z[9(p+9)^k-(p-3)^k-2(1-\delta)p^k+2(p+30)^k]
              +z^2[(p+30)^k-\delta p^k].
\]

## First nonreal roots and persistence

For the shared case the top Newton comparison uses \(a_m=1,\ a_{m-1}=m+7,\ a_{m-2}=\binom m2+91(m-2)\). The slack is \(14m+49-182m(m-2)/(m-1)<0\) for \(m\ge3\). For aligned ports, \(\delta=0\), the top three are \(2,\ 32m-54,\ \binom m2+152(m-2)+961\binom{m-2}2\). Multiply Newton slack by \(m-1\). The resulting cubic polynomial has forward differences of orders 0,1,2,3 at \(m=4\) equal to \(-3908,-18128,-17952,-5400\), all negative, so failure persists for \(m\ge4\).

For opposite ports, top Newton does not detect the failure. Put \(w=z+31\); then
\[
 P_1=(2w-61)(w-30)^k+9(w-31)(w-21)^k
       -(w-31)(w-33)^k+(w-31)(w-29)w^k.
\]
Its derivative of order \(m-3\), up to a positive factor, is the cubic with coefficients (descending)
\[
 m(m-1),\quad -150(m-1),\quad 6132-1296m,\quad 14040m-2124 .
\]
For this cubic the discriminant as a polynomial in \(x=m-9\), in ascending order, has coefficients -139955168646144, -254773518898176, -128174604986160, -29645455438944, -3564263366640, -217312497216, -5322283200. All are negative, so by Rolle the original polynomial cannot be real-rooted for \(m\ge9\).

For the remaining finite cases, exact Sturm counts of distinct real roots are:

| \(m\) | shared | aligned | opposite |
|--:|--:|--:|--:|
| 2 | 2 | 2 | 2 |
| 3 | 1 | 3 | 3 |
| 4 | 2 | 2 | 4 |
| 5 | 1 | 3 | 3 |
| 6 | 2 | 2 | 4 |
| 7 | 1 | 3 | 3 |
| 8 | 2 | 2 | 4 |

To replay these counts start with \(P,P'\) and repeatedly take the negative Euclidean remainder. Clear denominators by positive factors only (or use positive-leading-magnitude pseudo-division within each division step). For the displayed cases of failing real-rootedness one checks either that the final nonzero remainder is constant or, for the shared/aligned cases above their cutoffs, uses the strict Newton violation. In particular for the opposite cases \(m=5,6,7,8\) the gcd with the derivative is constant. Independent literal cycle enumeration at \(m=2,3,4\) checked all 108 seam pairs and counted 71,820 directed odd cycles, including all named cyclic orders; subset DP counted disjoint packings.

## Archive crosswalk

- [Arbitrary prime-grid survival marks](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_cyclotomic_carry_arbitrary_prime_grid_survival_20261210.md) keep the support relation until projecting. Here \(K(u,v)\) is a genuine disjoint two-path factor; multiplying one-path factors first would count false shared vertices.
- [One-absence ghost threshold](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_f1_unordered_rational_ghost_single_absence_exact_threshold_20261210.md) prices a hidden missing coordinate exactly over a larger bank. For two seams it is the one forbidden forward path that changes the shared-port case, and the term \(p^k\) that remembers the same-rail filter.
- [Equal odd-clock budget](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_ghost_equal_odd_clocks_three_four_exact_20261210.md) distinguishes different parity of named clocks at equal coarse size. Opposite and aligned port orientations here have identical degree order but give different root thresholds.
- [Plasma's neighbor-mark proof](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/pair_law.tex#L181-L222) distinguishes literal earlier contacts even if the endpoints have coalesced. Matched and crossed seam paths likewise must be distinguished before pooling; there is no Collatz transfer.
- [Heraclitus's named-J run expansion](https://github.com/eliottcassidy2000/each-problem/commit/818316cca751ce280fb1e31dbe00d05cbc71ca5d) similarly filters parity only after contracting genuinely disjoint named runs.
