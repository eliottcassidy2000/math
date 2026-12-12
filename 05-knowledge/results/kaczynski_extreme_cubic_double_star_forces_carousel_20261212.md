# Both signs can attain the extreme cubic maximum at once; common-center double stars are rigid

[Hadamard's extremal-star theorem](https://github.com/eliottcassidy2000/math/commit/afef05952d794cf28cc28ae78a46c4cf4d73a974) counts maximum cyclic triples of one sign. For every admissible odd order \(n=4M+3\ge11\), both signs can attain the one-sign maximum \(m=(n-1)/2\) **in the same tournament and at the same marked center**, so the exact maximum total is \(n-1\). For \(n=7\), Paley attains 14. Moreover any tournament with two full stars at the same center comes from one specific carousel construction, up to rooted isomorphism.

## The positive star determines a regular quotient

Let \(v\) be the center of a full positive star. The \(m\) pairs of the other marks are disjoint by Hadamard's pair-intersection lemma, and hence pair all out-neighbors \(a_i\) with all in-neighbors \(b_i\) in cycles \(v\to a_i\to b_i\to v\). Let \(C\) be the tournament on the \(b_i\), with its adjacency indexed by \(i\). For \(i\ne j\), applying positive odd contact to the triple of \(j\) forces \(b_i\) to beat both \(a_j,b_j\) or neither, since \(b_i\to v\). The outside \(a_i\) loses to \(v\), so it beats exactly one of \(a_j,b_j\). In particular
\[
 a_i\to a_j\ \Longleftrightarrow\ C_{ij}=0,\qquad
 a_i\to b_j\ \Longleftrightarrow\ C_{ij}=1,\qquad
 b_i\to a_j\ \Longleftrightarrow\ C_{ij}=1.
\]
The outdegree of \(b_i\) is \(1+2d_C(i)\); hence \(C\) is regular. Conversely these rules starting from any regular \(C\) give the regular positive-star construction.

## Negative matching is weighted-score reversal on the quotient

A negative extreme cyclic triple through \(v\) must be \(v,a_i,b_j\), \(i\ne j\), with \(C_{ij}=1\). A negative extreme has every outside row even on the three marks, by the same equality-in-the-degree bound as for positive extremes (or reverse all arrows). For \(k\ne i,j\), the outside vertex \(a_k\) has contacts to \(a_i,b_j\) given by \(C_{ik},C_{kj}\); equality of those two bits is precisely \(C_{jk}=C_{ki}\). At \(k=i,j\) the latter row identity holds as well from \(C_{ij}=1\) and zero diagonals. Conversely the row identity \(C_{j,k}=C_{k,i}\) for every \(k\) forces all outside \(a\)-rows even (including \(a_j\)), and all outside \(b\)-rows even: outside \(b_k\) already beats \(v\), and its contacts \(C_{ki},C_{kj}\) to the other marks are complementary for \(k\ne j\), including \(k=i\). Thus
\[
 (v,a_i,b_j)\text{ is negative-extreme}
 \quad\Longleftrightarrow\quad
 \text{row }j\text{ of }C\text{ is column }i\text{ of }C .
\]
The negative full star is therefore exactly a row-to-column permutation of the quotient. By the [carousel rigidity theorem](./kaczynski_carousel_rigidity_universal_weighted_score_reversal_20261212.md), such a permutation exists precisely for the odd carousel, where it is the odd alternating cycle. This gives a full negative star in the positive-star construction with \(C\) the carousel, and proves rigidity with a common center. The one-sign upper bounds give optimality of the combined count, without claiming all simultaneous maximizers have a common center.
