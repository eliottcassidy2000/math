# Rank-one binary idempotents are the algebra behind the octad flag metric

Combine [projective nonincidence nearest graph](./paley8-nearest-switching-projective-nonincidence-line-graph.md) and [Euler's intrinsic metric and cut table](./euler-paley8-nearest-graph-intrinsic-switching-distance.md). The finite geometry has an exact matrix-action extension in every dimension, rather than just a numerical coincidence at 120 flags.

Let V=F₂^n, n≥3. A nonincident point–hyperplane flag is uniquely a pair (v,α) with α(v)=1: over F₂ there is no nontrivial scalar ambiguity. Send it to the rank-one idempotent P=vα∈End(V). Add the sheet bit s∈F₂. The resulting oriented register has 2^n(2^n−1) entries. For n=4 it is exactly the 240 oriented Paley octad classes under the previous flag identification.

## The full matrix difference dictionary

Given distinct P=vα and Q=wβ, put X=P+Q. In characteristic two the subtraction is the same operation. The complete flag relation is read by **rank and multiplication of the same X**:

| Flag relation | Matrix test |
|---|---|
| Identical | X=0 |
| Share point or hyperplane | rank X=1, X²=0 |
| Disjoint, no cross nonincidence | rank X=2, X²=X |
| Disjoint, exactly one cross nonincidence | rank X=2, X²≠X, X³=X |
| Disjoint, both cross nonincidences | rank X=2, X²≠0, X³=0 |

**Proof.** Rank one means v=w or α=β, since otherwise the map to the two independent evaluations is surjective and its image span(v,w) has rank two. In the rank-one case (P+Q)²=0 directly. In the disjoint case the restriction of X to the image span(v,w), in that basis, is the two-by-two binary matrix
[
 M=\begin{pmatrix}1&\alpha(w)\\\beta(v)&1\end{pmatrix}.
]
For zero, one and two nonzero off-diagonal entries, M is respectively identity, a nonidentity unipotent of order two, or a nonzero rank-one nilpotent. Since X is onto its image, higher powers satisfy X^{r+1}=M^rX. This gives all five cases, including the exact nonzero rank of X² in the last case.

In particular the nearest relation is simply opposite sheet and rank(P+Q)=1. The whole octad switching-distance table is a rank/power test plus one XOR. This is an algebraic replacement of the geometric flag decoder, not a general assertion that arbitrary tournament switch metrics have this form.

## An actual metric in all dimensions

Define the same table on the binary idempotent register in every dimension:

| Matrix case | same sheet | different sheet |
|---|---:|---:|
| zero |0|12|
| rank one |8|4|
| rank two, idempotent |6|6|
| rank two, X³=X but X²≠X |6|10|
| rank two, X³=0 |8|8|

This table is a metric for all n≥3. Symmetry, definiteness and nonnegativity are immediate. For the triangle inequality, every nonzero distance is at least 4 and every distance at most 12. Only a path with lengths 4+4 or 4+6 can potentially violate the bound. Two length-four moves return to the same sheet, where all distances are ≤8. A length-four and length-six path could violate only when its endpoints are opposite lifts of exactly the same idempotent (distance 12); but an intermediate rank-one neighbor of either would be at distance 8, not 6, from the opposite lift. This proves the claim. It agrees with the physical switching metric at n=4, while for other n it is an abstract marked-flag metric.

## All-order spectra and transition at the four-dimensional register

Put k=2^{n−1}. The projective nonincidence host is a symmetric design graph with k(2k−1) edges, 2(2k−1) vertices, degree k and same-side common-neighbor count k/2. For a fixed flag, counts of the other projected relation types in the table are exactly
[
 2(k-1),\quad k(k-1)/2,\quad k(k-1),\quad (k-1)(k/2-1),
]
in order share, zero-cross, one-cross, two-cross. For example choosing w with α(w)=0 forces β(w)=1, and imposing β(v)=0 or 1 leaves k/2 choices; when α(w)=1 and both crosses are one, exclude β=α. These counts sum with one identical flag to k(2k−1). At k=8 they are 14,28,56,21, exactly Euler's octad counts.

The rank-one opposite-sheet graph is the canonical double cover of the host line graph. The nonincidence design matrix has Gram (k/2)I+(k/2)J, so its host spectrum is ±k with multiplicity one and ±sqrt(k/2) with multiplicity 2k−2 each. The line graph eigenvalues are 2k−2, k−2±sqrt(k/2), and −2 (multiplicity k(2k−1)−(4k−3)), with the first multiplicity one and the middle two multiplicity 2k−2. The double cover includes both signs of each value. This gives the same 14,8,4,−2 quartet at n=4.

The opposite lift is identifiable from the graph without a sheet label. Write B for host incidence and Q for the quotient line adjacency. The identity
[
 Q^3=B^T((k²-6k+12)I+(2k-6)A_H+A_H²)B-8I
]
gives three-walk counts 2(k−1)(k−2) to the opposite lift, k²−k/2 for distinct flags sharing a projective endpoint, and k+(2k−6)c for disjoint flags with c cross nonincidences. At n=3 (k=4), the opposite lift has 12 walks, below the shared-endpoint 14 but still unique. At n=4 (k=8) the opposite lift is uniquely maximal (84 versus 60); it remains uniquely maximal thereafter. This is a genuine dimension transition in a common matrix geometry.

The full group for n≥3 follows as before: the maximal cliques of size k in the quotient recover the design host; a side-preserving automorphism respects all binary evaluations, hence is GL_n(F₂), and projective point–hyperplane duality adds C₂ acting by inverse transpose. A connected double cover adds the central sheet flip. In dimension four this becomes S₈×C₂.

This gives a fully algebraic expression of the two Fano shores, the abstract degree-two to higher-dimensional geometry, and the old binary-square-matrix/tournament dictionary: multiplication of X carries cross-relations that a linear rank alone erases. It is a theorem in the marked idempotent model and a transfer route to arithmetic comparison, not an absolute-shtuka construction.
