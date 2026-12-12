# Mixing optimal graphic cycle tiles: a three-arc compatibility rule

2026-12-12. [Shannon's optimal-shape classification](shannon_erdos40_graphic_bank_whitney_tile_classification_20261212.md)
and [signed triangle constraints](https://github.com/eliottcassidy2000/math/commit/b1b55197cf6515ffe7cc2c47240c92d827341503)
leave open which optimal shapes can be mixed. For an encoded single
cycle there is a direct permutation test.

Give the vertices distinct no-carry marks \(X_i=B^i\), \(B\ge10\).
Let \(g_i=X_{i+1}-X_i\) around the native \(m\)-cycle, retaining
the signs of the directed circuit, and use its positive absolute
gaps as the bank. The only relation among the \(g_i\) with
coefficients in \(\{-2,-1,0,1,2\}\) is a constant coefficient
vector: by separated digits the relation is formal, and the
vertex balances make successive coefficients equal.
An oriented cyclic word \(\sigma\) on the edge labels gives
the tile of its \(m\) consecutive partial sums, stopping before
the closing repeat. No nonempty proper subword sums to zero.
Reflected tiles correspond to reversing the word; rotations
translate the same set. The tile is Sidon: a directed gap is
the sum of the nonempty proper forward arc between its endpoints,
and equality of two such gaps forces equal arc supports. Each
nonempty proper interval support identifies its unique endpoints
in the oriented cycle. Thus these are cap-two tiles with exactly
one occurrence of each measured label.

**Compatibility criterion.** Two oriented words are cross-incompatible
at ordered cap 4 or 5 exactly when there is a partition of the
edge labels into three nonempty sets, each a contiguous cyclic arc
in **both** words, with opposite cyclic order of the three arcs.

Indeed cross-incompatibility is at least three equal cross-sums:
there are three distinct points \(x_i\) of the first tile and
their reflected translates \(y_i=s-x_i\) in the second. Read the
\(x_i\)'s in cyclic, not numerical, order. Their three consecutive
gaps in the oriented traversal give a partition by disjoint arcs
\(A_1,A_2,A_3\). In the second word the gap \(y_i-y_{i+1}\)
equals \(x_{i+1}-x_i\), so its forward arc from \(y_{i+1}\) to
\(y_i\) has exactly support \(A_i\) by the integer relation
test. Those arcs therefore occur in opposite cyclic order.
Conversely an oppositely ordered shared three-arc partition
identifies the endpoints with these negated gaps; after a
translation the three cross sums are equal.

For a pair of unoriented cycle types, zero shared partitions
allow either relative sign. Shared partitions all prescribing
the same order test allow exactly one sign. Partitions of both
relative orders make the pair incompatible under either sign.
Thus no numerical search over tile marks is needed.

## First occurrence and finite census

Fix the reference cyclic word \(0,1,\ldots,m-1\), quotient
candidate words by rotation and reflection, and classify each as
allowing both signs, one sign, or neither, including the
reference type. The exact counts are:

| m | both | one | neither |
|---|---:|---:|---:|
| 3 | 0 | 1 | 0 |
| 4 | 0 | 1 | 2 |
| 5 | 1 | 1 | 10 |
| 6 | 3 | 13 | 44 |
| 7 | 23 | 85 | 252 |
| 8 | 177 | 649 | 1694 |
| 9 | 1517 | 5635 | 13008 |

Replay: enumerate permutations with first label zero and second
label smaller than last. For every triple of distinct cuts in
the reference circle color its three arcs \(0,1,2\) in cycle
order. Read the colors around the candidate. Exactly three
color changes are necessary and sufficient for a shared
partition. Record whether a change is \(+1\) or \(-1\) modulo
three; when there are exactly three changes they all have the
same sign. Count the candidates with zero, one or two signs
recorded. Row totals are \((m-1)!/2\).

In particular the first pair admitting both signs is the
five-cycle with orders \(0,1,2,3,4\) and \(0,2,4,1,3\).
Every partition of five into three nonempty arcs has a
two-element arc or an arc with two-element complement.
The two cycles share no adjacency, so they share no partition.
Here the two optimal shapes genuinely can coexist with either
handedness in one sparse bounded-sum set. This contrasts with
the four-cycle, whose different optimal types never coexist.
