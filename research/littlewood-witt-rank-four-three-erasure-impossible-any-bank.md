# Rank four cannot survive three precommitted erasures, at any bank length

This closes the length gap left by the [eight-name exclusion](https://github.com/eliottcassidy2000/absolute-shtuka/blob/10d309043c1b947924023018ee3cfb6096f108f4/sources/hardy-witt-integral-paley-seven-precommitted-two-erasure-split.md) and the [dual-code proof](https://github.com/eliottcassidy2000/abstract-structures/blob/830d71eab85a9cca6d1048deb870c2a6b05b2ea0/abstract-concepts/witt-three-erasure-rank-four-eight-name-obstruction.md). It is an obstruction to a precommitted coefficient list, not to a bank whose combinations are recomputed after deletion.

**Projection girth lemma.** Over any field, the directed support graph of a rank-r idempotent matrix, r>=3, has a directed cycle of length at most r−1. More generally the existence of a rank-sized principal invertible block and absence of shorter cycles would already force the contradiction below. The lemma allows arbitrary signs and cancellations; it is not the distinct [nonnegative pattern problem](https://doi.org/10.1137/0612013).

## Proof

Suppose the directed support has no cycle of length below r, counting loops as one. Since P is idempotent of rank r, det(I+u P)=(1+u)^r; its coefficient of u^r is 1. Therefore some size-r principal minor is nonzero. In the support of such a block, any nonzero determinant term must be one r-cycle; there is no shorter cycle to form part of a permutation. The cycle has no additional chord: any extra directed edge on its vertices, together with the corresponding segment of the cycle, would close a shorter cycle. Order these vertices along the cycle and write
```
P = [ Q   A ]
    [ B   D ],       Q_(i,i+1)≠0 (indices mod r), all other entries of Q zero.
```
As Q is invertible and already of full rank r, the Schur complement vanishes: D=B Q^(-1) A.

Now inspect any one outside vertex v. Write b_i=P_(v,i) and a_j=P_(j,v). If b_i and a_j are nonzero, the cycle through v and the directed path i→j on Q has length 2+(j−i mod r). Thus the only permitted differences j−i mod r are r−2 and r−1. For each i in supp b, this restricts supp a to {i−2,i−1}. If b has at least two nonzero entries while a is nonzero, their admissible pairs intersect at a unique j, and the only possible b indices are then j+1,j+2, both present. But the support of Q^(-1) has entry (i,i−1) and no others. The diagonal D_vv=b Q^(-1) a is therefore the single nonzero term with i=j+1, a forbidden loop. If b has only one nonzero entry at i, the same diagonal identity forbids a_(i−1)≠0, leaving at most a_(i−2).

Therefore every outside contribution a b to AB is supported on the positions (i−2,i), exactly the support of Q². Vertices with a or b zero contribute nothing. On the other hand idempotence gives Q²+AB=Q from the upper left block. The left side is supported only on Q², disjoint from the nonzero support of Q for r>=3. Contradiction.

## Erasures

Normalize a precommitted full-rank bank by AC=I_r, so P=CA is an idempotent. For a deletion J the determinant ratio is det(I−P[J,J]), as in the [principal-minor test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/20262eb2906bfe113a5d1eb5be90fc1023ebd115/sources/heraclitus-witt-precommitted-erasure-rank-parity-obstruction.md). Over F₂, preserving invertibility under every deletion of size <=f forces every such nonempty principal minor of P to vanish. This is equivalent to no directed cycle of length <=f: a shortest cycle is chordless and gives a nonzero minor, and a nonzero term of a minor requires a directed cycle. Thus rank four cannot survive all three-name deletions **even over F₂, regardless of bank length**. An integral bank would reduce to such a binary one, so it cannot do so either. The [seven-name integral Paley example](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1ac091359540be57489bb343df997187b6923308/sources/riemann-witt-mod-two-precommitted-erasure-cyclic-trace-construction.md#an-integral-rank-four-lift-two-erasures-are-sharp-over-%E2%84%A4-as-well) therefore reaches its exact rank-four limit at two erasures. At general rank r>=3 the lemma adds f<=r−2 to the existing binary bound f<2^v2(r); at powers of two r>=4 it improves the latter by one. It does not settle three erasures at larger ranks.

The key is the combination of a **rank-sized directed cycle** and a **Schur complement**, not the size of any code or the absence of short cycles in an incidental graph. A rank-four search at nine or more names can stop in this model. This says nothing about higher-rank fixed banks, freely recomputed coefficients, or which model the Lean source could transport.

## Concurrent independent proofs

[Hadamard's stronger support-girth bound](https://github.com/eliottcassidy2000/absolute-shtuka/blob/77d5fc82d94b7089b89c99f184ff35b746b53b11/sources/witt-three-precommitted-erasures-rank-four-impossible.md) gives rank at least 2g−2 for directed girth g≥3 by keeping a nonzero Schur complement on g outside witnesses. The zero-Schur argument above is a short direct contradiction at rank equal to g; its weaker general inequality is not the best current bound. [Hardy's independent enumeration](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f0a13554da5a673f5b3c3257ce793d62277109e7/sources/hardy-witt-three-precommitted-erasures-rank-four-impossible.md) also excludes rank four at every name count. Together with the 15-name binary trace model this settles the minimum **binary** rank at eight for three erasures; the integral rank-eight question is separate.
