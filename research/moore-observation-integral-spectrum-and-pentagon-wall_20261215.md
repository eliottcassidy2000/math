# Integer spectral credit for observed Moore guards, and the pentagon wall

**PROVED for the finite guard model, conditional at degree 57.** This uses the [physical-pin model and exact six-move repair](https://github.com/eliottcassidy2000/math/blob/4395e030d2fc659c5190bf8a02b946d8abfb22e2/research/moore-seven-hoffman-singleton-ferrers-exact-six-pin-repair.md), the [short-path cap](https://github.com/eliottcassidy2000/math/blob/5ce0de0f94f7e17dadea089f062298c8c9513176/research/ramanujan_moore_57_ferrers_spectral_pin_lower_bound.md), and the atlas's [fixed-bank/observed-transversal distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/b385d82fbc25cd1611882584ccdb0fd57760d195/abstract-concepts/observed-guard-repair-weighted-transversal-moore-seven.md). An integer projection of the spectrum repays a loss hidden by a real-valued Rayleigh bound. The pentagon-wall calculation separately tests whether the 24-query Hoffman–Singleton construction can be enlarged on its original chart.

## A spectral credit that sees fractional marks

Let A be the adjacency matrix of a nontrivial degree-d diameter-two Moore graph, n=d²+1, with nonprincipal eigenvalues s>r. They follow from A²=(d−1)I+J−A. For a surviving m-set R with indicator x and e induced edges, put z=(A−rI)x and μ=(d−r)m/n. For d=7,57 the eigenvalues are integers, so z is an integer vector of average μ. The operator on the orthogonal space is (s−r) times projection onto the s-eigenspace. Therefore
```
||z−μ1||² = (s−r)(2e − m(μ+r)).
```
Write f=μ−floor(μ). Any integer vector of this mean has squared deviation at least n f(1−f): subtracting the mean, use the pointwise inequality (z_i−floor μ)(z_i−ceil μ)≥0 and sum (or level by balancing). This gives the improvement
```
2e ≥ m(μ+r) + n f(1−f)/(s−r).
```
Round up to an even integer. Equality requires every entry of z to lie at one of the two bounding integers. A nonzero fractional part is a genuine extra constraint on the marked neighbor-count vector, not a second estimate of the same real projection.

A hexagon-free remainder with average degree a>2 must satisfy a(a−1)²+a+1≤m by the cited short-path argument. For d=57 and m=915, μ=18.3, (s,r)=(7,−8), and the integer credit forces 2e≥9470. With a=9470/915 the left side minus m is 839477750/766060875>0. Hence no 915-set is C₆-free; the property is hereditary, so the cap is **914**. In the all-unchanged transcript, each observation deletes just its named vertex. Every strategy therefore needs at least **2,336 reads**, conditional on the degree-57 graph existing. This improves 2,333 and does not improve the separate imposed-move interval by itself. At d=7 and m=34 it gives 2e≥132, independently giving the existing lower bound of 17 observed reads.

## Why the 24-read pentagon construction cannot grow inside its wall

In the pentagon–pentagram chart with P_(a,b), Q_(c,d) as in the [exact pin census](https://github.com/eliottcassidy2000/math/blob/4395e030d2fc659c5190bf8a02b946d8abfb22e2/research/moore-seven-hoffman-singleton-ferrers-exact-six-pin-repair.md), all five P-pentagons plus any one Q-vertex make a legal remainder of size 26: its five Q-attachments are bridges. Conversely, keep at least 24 P-vertices and two Q-vertices. The remainder necessarily contains an induced C₆ or C₉:

- **Same c, Q pair nonadjacent.** The difference of their attachment positions is ±1 in every P-row. Any two whole rows give two internally disjoint induced length-three paths between the pair, and hence an induced C₆.
- **Same c, Q pair adjacent.** The attachment difference is ±2 in every P-row. Use the length-three arc within any whole P-pentagon between its two nonadjacent attachment sites. It is induced. The two attachment edges and the Q-edge make an induced C₆.
- **Distinct c.** The attachment difference is a nonconstant linear function of a, so it visits each residue mod 5 exactly once. The Q-pair is nonadjacent. Two rows with difference ±1 give a C₆. If the one missing P-site lies in one of those rows, the two rows with difference ±2 are intact; in one use the short two-edge arc and in the other the long three-edge arc. They give Q-to-Q paths of lengths four and five, hence an induced C₉. These arcs are induced, and the Q endpoints have no other contacts in the two rows.

Thus any remainder of size 27 or more that beats the upper bound must remove at least two from each of the two original 25-vertex banks (exchange P and Q, relabeling ±1 and ±2 in the argument). C₆-only search misses precisely the kind of obstruction used in the last branch. This is a structural stopping rule for the chart, not a proof that 24 reads is globally necessary. Nothing here assumes that the 50- or 3,250-slot guard embeds into the twelve-slot sextic.
