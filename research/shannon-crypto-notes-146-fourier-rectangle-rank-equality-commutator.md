# Fourier rectangle rank equality and commutator defect

Session 198/223. [Source inspiration](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000146-inner-product-depth-two-threshold): rank and sparse geometric support. Exact finite Fourier lemma.

Let G=(F₂)^n, N=|G|, H(x,y)=(-1)^{x·y}, and A,B nonempty subsets. Put t=|A||B|/N, and P=coordinate projection to A, Q=H P_B H/N (orthogonal projection to Fourier frequencies B). The normalized A×B block has squared singular values the nonzero eigenvalues of PQP, all in (0,1]. Thus rank≥t.

**Exact equality:** rank H[A,B]=t iff A is a union of cosets of a subgroup U and B a union of cosets of U^perp for some U. Equivalently B is invariant under Per(A)^perp, where Per(A)={z:A+z=A}. Proof: equality requires every nonzero eigenvalue of PQP to be 1, equivalent to (I-P)QP=0, hence PQ=QP. Now Q_{x,x'}=hat(1_B)(x+x')/N with unnormalized Fourier transform. Commutation iff every z with hat(1_B)(z)≠0 lies in Per(A): otherwise some x in A has x+z outside A. Fourier inversion gives exactly the asserted invariance. The converse follows from the same identity.

**Quantitative defect:** delta=tr(PQP)-tr((PQP)^2)=||(I-P)QP||_F² = (1/(2N²)) sum_z |A symmetric-difference (A+z)|*|hat(1_B)(z)|². Therefore rank H[A,B]>=t²/(t-delta) by Cauchy–Schwarz on the nonzero eigenvalues; denominator >0 because t>0. Also half squared Hilbert-Schmidt norm of [P,Q] is delta. This measures departure from complementary periodic block structure, not only rectangle sizes.

For A=a+U, B=b+V affine subspaces, the exact rank is 2^r with r=dim U−dim(U intersect V^perp), by collapsing equal character rows and using orthogonality. The nonzero squared singular values all equal t/2^r, so the defect bound is attained exactly even away from commuting equality.

Peer transfer: Hadamard's named row/column residual rank and alternating pencil deficit have a Fourier counterpart in which one actual commutator reads the loss. This does not prove arbitrary sparse perturbation rigidity or the threshold-circuit lower bound.

Archive: [broadcast-dual-rank-single-optimum-minor.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/broadcast-dual-rank-single-optimum-minor.md); [anti-hadamard-verifier-square-root-defect.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/anti-hadamard-verifier-square-root-defect.md); [central-commutator-orbit-price-projective-blocks.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/central-commutator-orbit-price-projective-blocks.md). Single-optimal-minor broadcast rank, anti-Hadamard square-root verifier defect, and central commutator equality blocks each show why aggregate rank and named structure are distinct.
