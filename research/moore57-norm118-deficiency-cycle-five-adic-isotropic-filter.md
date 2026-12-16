# A five-adic obstruction to norm-118 deficiency cycles

Conditional on a degree-57 Moore graph, a norm-118 integer −8 eigenvector would expose an 8-regular bipartite incidence chart with 59 vertices on either shore. Its missing-collinearity graphs are unions of an odd number of cycles, by [Neményi's determinant test](https://github.com/eliottcassidy2000/math/blob/157a28fb667afc2447937d5f3553da7fb3d2754b/research/moore57-minus-eight-second-support-determinant-gap.md). The cycle lists on the two shores must be **identical**. If none of the cycle lengths is divisible by five, their product must be a nonzero **square modulo five**. The latter rules out 2,108 of the 4,209 odd-cycle-count lists in that coprime stratum. It does not rule out norm 118.

## Two shores have the same list

Let D be the square incidence matrix and R,R' the two deficiency adjacencies. Then DDᵀ=7I+J−R and DᵀD=7I+J−R'. Because D has all row and column sums eight, R D=D R'. The Gram matrix is positive definite, so D is invertible over Q and R,R' are similar. A cycle union is determined by its spectrum: first recover the number of components from eigenvalue 2; then the largest cycle length is determined by the largest eigenvalue below 2. Its multiplicity below 2 is twice the number of cycles of that length. Remove those spectra and iterate.

## Why the cycle lengths matter even after the determinant is square

Let G=DDᵀ=5I+(2I−R)+J, and let the c cycle lengths be l₁,…,l_c, all prime to five. On a cycle the Laplacian 2I−R has only constants in its kernel over F₅: a homogeneous kernel word has constant first difference, and that difference must vanish after a period of length prime to five. The constant line and zero-sum space split over the 5-adic integers. The cycle-zero-sum part of G is therefore a 5-adic unit. On cycle constants, decompose again into global constants and the space with weighted sum zero, since Σ l_i=59 is a unit. The two eigenvalues there are 64 and 5, respectively. Hence v₅(det G)=c−1, and the radical U of G modulo five consists of cycle constants (u_i) with Σ l_i u_i=0.

On U retain the divided form f(u,v)=ũᵀGṽ/5 modulo five, with any integral lifts. It is independent of the lifts, because both arguments are in the radical. Choosing cycle-constant lifts, J contributes a product divisible by 25, and the Laplacian vanishes. Consequently f(u,v)=Σ l_i u_i v_i. This form is nondegenerate on U and its determinant squareclass is (∏ l_i)/59, by splitting the global constant line of norm 59.

Now let k be the nullity of Dᵀ over F₅. The determinant of D has valuation (c−1)/2, so k≤(c−1)/2 by the elementary Smith bound. The rank of DDᵀ is at least 59−2k over F₅, giving the reverse inequality and equality. The kernel of Dᵀ lies in U and is totally isotropic for f: both lifted Dᵀ-images are divisible by five, so their scalar product divided by five still vanishes. Thus f on its even-dimensional space has a half-dimensional totally isotropic subspace. In a basis beginning with it, the determinant has squareclass (−1)^k, which is a square in F₅. As 59≡4, ∏ l_i must be a square. For example the determinant test alone does not reject (3,3,53), but this residue form does.

## Count and scope

Enumerate nondecreasing lists of integers ≥3 summing to 59, retaining odd length. There are 14,647 lists. Exactly 4,209 contain no multiple of five; 2,101 of these have product 1 or 4 modulo five. No assertion is made here about the five-divisible strata or actual embeddings.

The mechanism is a one-digit gluing test: the ordinary Gram loses a radical, while dividing its pairing by five on exactly that radical reveals the residual integral obstruction.
