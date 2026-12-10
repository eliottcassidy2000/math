# A tournament on the marks remembers more than their orientation

December 10, 2026. Between the [unordered-mark model](harmonic_petersen_unordered_marks_rational_series_and_split_fields_20261210.md) and fully naming the points, [Euler's orientation probe](https://app.slack.com/archives/C0CR13M23J7/p1796880269247399) keeps the sign of their Frobenius permutation. Instead keep just a tournament on the marks, without assigning names to the vertices. This finite relational data rejects a genuine ambiguity that the sign misses.

For any permutation \(\sigma\) on \(r\) marks, a tournament fixed by \(\sigma\) exists **if and only if every cycle of \(\sigma\) has odd length**. If these lengths are \(d_1,\ldots,d_j\), the number of invariant tournaments is exactly
\[
 2^{\,\sum_i(d_i-1)/2+\sum_{i<k}\gcd(d_i,d_k)} .
\]
An even cycle reverses the arc between two opposite vertices under its half-turn, so it is impossible. If every cycle is odd, \(\sigma\) has odd order and cannot reverse an unordered pair under any power. An orientation can therefore be chosen independently on each orbit of unordered pairs. In a single odd cycle its unoriented circular differences give \((d-1)/2\) orbits; on two different cycles of lengths \(d,e\), their simultaneous shift gives \(\gcd(d,e)\) orbits. This proves both the criterion and the count.

## Exact twisted tournament census

For each center twist \(g\Phi\), let \(b_d(g)\) count closed orbits of length \(d\) on the allowed projected line, as in the unordered-mark count. The number of stable unlabeled centers carrying \(r\) marks *with a tournament structure* is
\[
 \frac1{120}\sum_{[g]} |[g]| V_g(q)
 \sum_{\substack{m_d\ge0\ (d\ {\rm odd})\\\sum_d d\,m_d=r}}
 \left(\prod_{d\text{ odd}}\binom{b_d(g)}{m_d}\right)
 2^{\,\sum_d m_d(d-1)/2+
          \sum_d d\binom{m_d}{2}+
          \sum_{d<e}m_d m_e\gcd(d,e)} .
\]
First choose the complete mark orbits, then an invariant tournament. Twisted Burnside applies to the resulting objects exactly as it does to unordered marks. In particular this expression automatically accounts for residual center automorphisms, rather than assuming every stable object is labeled freely.

Some first counts over \(\mathbb F_2\):

| Number of marks | Lagrangian tournament-marked classes | Full Klein tournament-marked classes |
|---:|---:|---:|
| 1 | 17 | 34 |
| 2 | 32 | 64 |
| 3 | 62 | 124 |
| 4 | 128 | 256 |
| 5 | 616 | 1224 |
| 6 | 2112 | 4176 |

For three marks, the full 124 divides into 60 transitive tournaments (equivalent to naming and ordering all three marks) and 64 cyclic tournaments. A cycle remembers only cyclic order and can descend even on a degree-three closed orbit of the line. The Lagrangian split is 30 transitive and 32 cyclic.

## Six marks make the sign ambiguity visible

At \(q=2,r=6\), the full Klein census has 219 even-return unordered mark sets and 230 odd-return sets. Exactly **192** of the even-return sets admit any descending tournament, leaving **27** that an orientation can retain but a tournament rejects. On the Lagrangian side the corresponding counts are \(111\) even, \(99\) admitting a tournament, and \(12\) rejected. Those failures are precisely type \(2+4\) on the six marks: the two even cycles cancel in sign, but each contains a reversed arc that cannot be hidden in a tournament. There is at most one available degree-two orbit for the contributing twists at \(q=2\), so type \(2+2+1+1\) cannot contribute.

For this comparison it is legitimate to count the support of the criterion, not just tournament-marked objects. The only possible nontrivial center stabilizer is pentagonal. If a six-element mark set preserves that stabilizer, it is one free orbit of five marks plus one eigenpole. Its Frobenius correction acts on the five as an affine permutation with multiplier of order four (the binary fifth-root Frobenius), giving a four-cycle and a fixed point, and thus odd sign. Such a set contributes neither to the even classes nor to the tournament-admissible classes. All even-return six-mark classes under comparison have trivial stabilizer, so their return cycle type is unambiguous.

This gives a precise information hierarchy: sign forgets a pair of even cycles, a tournament sees that pair without needing names, and a full labeling still remembers which odd cycles were traversed.
