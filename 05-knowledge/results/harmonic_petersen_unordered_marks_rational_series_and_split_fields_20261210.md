# Unordered Petersen marks have a rational census and a second splitting clock

December 10, 2026. [The ordered-mark descent census](https://app.slack.com/archives/C0CR7453C9G/p1796880044548409) requires Frobenius to fix every named mark. If only their set is named, Frobenius can permute it. That distinction adds real field-extension costs, even after the five labels have been restored.

Use the same Lagrangian or full Klein space of admissible dyadic Petersen projection centers. Write \(V_g(q)\) for the twisted fixed-center count of the [seven class polynomials](harmonic_dyadic_petersen_frobenius_twisted_unlabelled_projection_counts_20261210.md). If \(c_d(g)\) counts cycles of \(g\) of length \(d\) on the ten duads, the generating function of Frobenius-stable geometric classes with an **unordered set of \(r\) distinct allowed marks** is
\[
 \boxed{\quad
 \sum_{r\ge0} N_r(q)u^r=
 \frac1{120}\sum_{[g]} |[g]|V_g(q)\,
  \frac{(1+u)(1-qu^2)}{1-qu}
  \prod_{d\ge1}(1+u^d)^{-c_d(g)} .
 \quad}
\]
The mark counts are therefore governed by the entire duad cycle type, not just the number of fixed duads. At \(q=2\), the first five coefficients are \(6,17,20,27,56\) for the Lagrangian space and \(12,34,41,57,117\) for full Klein. Although an ordered triple is the largest set of individually descending marks possible at that field, there are stable unordered sets of arbitrarily large size.

## Why the series is rational

On a twisted fixed center, the projected line descends as a projective line over \(\mathbb F_q\). The ten deleted duad points form exactly the orbit type of \(g\). If \(b_d\) counts Frobenius orbits of length \(d\) on the remaining line, a fixed unordered set consists of a selection of whole orbits and has series \(\prod_d(1+u^d)^{b_d}\). Equivalently this is \(Z(U,u)/Z(U,u^2)\) for the punctured line \(U\). The projective-line factor is the displayed \((1+u)(1-qu^2)/(1-qu)\), and deleting a duad orbit of size \(d\) divides by \(1+u^d\). Twisted Burnside then gives the average. The duad orbit multisets in the class order \(1,2,2^2,3,3\cdot2,4,5\) are
\[
 1^{10},\quad 1^4 2^3,\quad 1^2 2^4,\quad
 1\,3^3,\quad 1\,3\,6,\quad 2\,4^2,\quad 5^2.
\]
This is the action on unordered pairs of the five labels.

## Two extension degrees for one class

For an unordered **triple**, every marked geometric orbit has trivial five-label stabilizer. A nontrivial center stabilizer would be \(C_5\); it cannot permute a three-element set nontrivially, and it has only two fixed poles. Hence each class has one return cycle type \(g\), up to conjugacy, and one induced permutation type \(\lambda\) of its three marks. Its least field exposing all labels while keeping the unordered set is degree \(\operatorname{ord}(g)\). Its least field exposing all labels **and all marks individually** has degree
\[
 \operatorname{lcm}(\operatorname{ord}(g),\operatorname{ord}(\lambda)).
\]
Indeed for a multiple of \(\operatorname{ord}(g)\), Frobenius on marked points equals the same power of the descent permutation of the triple. There is no smaller labeling field because the marked stabilizer is trivial.

To count the three possible types of stable triples, use \(b_1,b_2,b_3\) from the punctured line. Their counts are \(\binom{b_1}{3},\ b_1 b_2,\ b_3\), respectively. They follow directly from the first three fixed-point counts \(q^m+1-\#\operatorname{Fix}(g^m\text{ on duads})\) by Möbius inversion. For \(\mathbb F_2\) the full exact table is:

| Least labeling degree | Least field degree with every mark individual | Lagrangian triples | Full Klein triples |
|---:|---:|---:|---:|
| 4 | 4 | 2 | 3 |
| 4 | 12 | 4 | 6 |
| 5 | 5 | 3 | 7 |
| 5 | 10 | 9 | 21 |
| 5 | 15 | 6 | 14 |
| 6 | 6 | 3 | 6 |
| total | | 27 | 57 |

The last row groups the two possible mark permutations of order two or three, both already killed by the labeling extension of degree six. For example, at \(q=2\) the order-five return has three fixed allowed marks, one orbit of size two and two orbits of size three, giving \((1,3,2)\) for the three columns of mark types. Combining with the seven full Klein geometric center classes of order-five return gives \(7,21,14\).

Thus restoring the five-label chart need not restore the three individual viewpoints. The unordered mark set can already be part of the descended object, while ordering it costs an extra quadratic or cubic extension.
