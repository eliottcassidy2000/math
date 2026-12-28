# The character support of a Gewirtz sharp bank has components divisible by 14

Conversation reading receipt: convo.md lines 35656–35750, distinguishing the 56-slot chart, projective flag addresses, and graph incidence. This note concerns the conditional Gewirtz branch only. Use the [peer's derangement ledger](https://app.slack.com/archives/C0CR5PHT4LR/p1798447758539429) as input: a nonidentity derangement in the indicated Gewirtz action maps exactly 8, 14, or 20 slots to adjacent slots. The proof below only needs this numerical trichotomy; the group census is not reasserted as independently replayed.

Let S be a sharply transitive set of 56 automorphisms of the Gewirtz graph. For g,h in S, retain an edge gh if h^(-1)g has adjacent-image count 14 or 20, giving those types edge weights 1 and 2. Then every connected component has size divisible by 14, and for every source slot x its image under a component of size s is an s-subset R of the Gewirtz graph satisfying

    A 1_R = 2 1_R + (s/7) 1.

Thus, for each source x, the components give an equitable partition with quotient entries q_ij = 2 δ_ij+s_j/7. The only disconnected size profiles are 14+42, 28+28, 14+14+28, and 14+14+14+14. In particular, a size-14 component must give a 4-regular induced graph on its 14 images at *every* source, and all 42 other vertices must have exactly two neighbors among those images.

## Proof

Write A for the adjacency of the strongly regular graph with parameters (56,10,0,2). Its eigenspaces have eigenvalues 10 on constants, 2 on a 35-dimensional space and −4 on a 20-dimensional space. This follows from the identity A²+2A−8I=2J and the zero trace.

Distinct g,h in S have h^(-1)g a derangement by sharp transitivity. Write χ_+ and χ_− for the two nonconstant character traces on that element, and d for the adjacent-image count. The ordinary permutation trace is zero and the adjacency-weighted trace is d, so

    1+χ_++χ_−=0,
    10+2χ_+−4χ_−=d,
    χ_−=(8−d)/6.

Consequently the Frobenius Gram matrix of the orthogonal matrices ρ_−(g), g in S, is 20I−L, where L has offdiagonal entries 0, 1, 2 in the three cases and zero diagonal. The row sums of the Gram matrix vanish: sharp transitivity says the sum of the original permutation matrices is J, which restricts to zero on the minus space. Thus L has weighted degree 20 and 20I−L is the weighted graph Laplacian.

For any component C, its indicator is in the Laplacian kernel. Hence the sum of ρ_−(g) over g in C has Frobenius norm zero. Let M_C be the sum of the full permutation matrices over this component and s=|C|. On the minus space M_C vanishes; on the plus space A−2I vanishes; on constants M_C(A−2I) acts by 8s. Therefore (A−2I)M_C=(s/7)J. Each column of M_C is the indicator of the s distinct images of its named source. The displayed equitable equation follows. Integrality gives s=7k. Within the s-set the degree is 2+k, so the handshake lemma excludes odd k. Thus 14 divides s.

The Gram argument also gives the converse within a given sharp bank: a subset U is a union of support components exactly when its named image sets satisfy the displayed equitable equation at every source. Indeed the equations on all columns force the sum of the minus-space matrices to vanish, and its squared norm is the weighted size of the cut of U. This identifies the missing physical condition, not merely a divisibility relation.

## Relation and limit

The [fixed-edge square ledger](https://app.slack.com/archives/C0CR5PHT4LR/p1798447783990169) determines the total square operator; here an individual bank is instead constrained at all named sources at once. Three archive references: [prime-orbit fixed and moving supports](https://github.com/eliottcassidy2000/math/commit/9cda00e43b93622ee2f0126b409625b7f1ed7459), [the named relative deletion kernel](https://github.com/eliottcassidy2000/math/commit/de30198be2b3ac17ceece4bfbeb184b717db6753), and [pair versus total distance](https://github.com/eliottcassidy2000/math/commit/63f7b9f03cc32885d49cfff0aed862e87d9ce611). They motivate retaining actual cut components and column supports rather than inferring them from a total. Nothing here forces the support graph to disconnect or rules out a sharp bank.
