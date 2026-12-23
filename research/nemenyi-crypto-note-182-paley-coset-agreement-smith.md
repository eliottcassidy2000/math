# Paley agreement counts: exact covariance and coset Smith law

2026-12-23. Circular traversal start 000182, pass 1/223. Source: [note 182](https://github.com/anthropics/crypto-notes/tree/main/notes/000182-polynomial-factoring-under-grh), README and detailed `squaring.tex`, `rank.tex`, `shifts.tex`. The source uses agreement-count ranks, hidden additive groups and squaring of density or scalar field size in an argument conditional on GRH. This independent result concerns only finite-field graph matrices; it does not establish the source's general rank step, factoring claim, or rerun Lean.

## Exact full-field Gram theorem
Let q be odd, chi the quadratic character of F_q extended by chi(0)=0. Partition F_q* into D nonempty cells C_j of sizes n_j and character imbalances b_j=sum_{x in C_j} chi(x). For y nonzero define M_yj=sum_{x in C_j} chi(x)chi(x-y). Then

M^T M = q diag(n_j) - nn^T - bb^T.

Indeed the full-field inner product of the columns chi(x-y), chi(z-y) equals q-1 for x=z and -1 otherwise: in the distinct case the ratio (y-x)/(y-z) runs through all field values other than 1, and the exceptional y=z contributes zero. Multiplying by chi(x)chi(z) gives qI-ss^T where s_x=chi(x). Removing y=0 subtracts the all-ones outer product. Summing columns by cells proves the formula.

Normalize the columns by sqrt(n_j). The Gram matrix is qI-uu^T-vv^T, where u_j=sqrt(n_j), v_j=b_j/sqrt(n_j). The vectors are orthogonal since sum b_j=0; ||u||²=q-1, ||v||²<=q-1. Therefore the normalized squared singular values are 1, q-sum b_j²/n_j and q on the complement (when v=0 just omit its special direction). In particular full column rank D is unconditional and the determinant of the unnormalized Gram is
q^(D-2) product(n_j) (q-sum b_j²/n_j),
also valid for D=1. Balanced cells maximize the final factor; pure-character cells minimize it. Every row signature indicates its own original cell, since M_yj=n_j-[y in C_j] mod 2. Thus there are at least D different signatures, but this does not imply D signatures *inside each* cell (the distinction needed in the source).

## Exact multiplicative coset equality and Smith factors
Let C_j be the D cosets of H<=F_q*, order m=(q-1)/D. Since chi(x)chi(x-y)=chi(1-y/x), the signature depends only on yH, with different cosets distinguished by parity. Thus exactly D signatures occur. Let B be the D by D integer matrix of those signatures, with representative y of each coset. M repeats every B row m times, and
B^T B=qI-mJ if H contains a nonsquare, or qI-mJ-mss^T if H consists of squares, where s is the alternating character vector on the cosets. In the first case D is odd, in the second D is even. With eps=0 or 1 respectively, eigenvalues are 1 with multiplicity 1+eps and q with multiplicity D-1-eps. Hence
|det B|=q^((D-1-eps)/2).
Moreover q B^{-1}=(I+mJ+eps*m ss^T) B^T is integral, using orthogonality and mD=q-1. All Smith factors consequently divide q. For prime q=p the complete Smith form is exactly (D+1+eps)/2 copies of 1 and (D-1-eps)/2 copies of p. For prime powers the bound and determinant still hold but do not determine individual valuations.

Example p=31, D=6, m=5: det magnitude 31², Smith 1,1,1,1,31,31. This is an exact degeneracy of agreement-count splitting even on the full Paley tournament: the multiplicative coset model is already closed. The statement concerns the graph quotient, not a computational factoring procedure.

## Independent replay
For odd primes 3 through 101, all 168 divisor-index quotients were checked by direct sums of quadratic characters. 101,619 Gram entries and 168 ranks modulo p agreed with the formulas. Reproduce: take a primitive generator g, form B_ij=sum_{k=j mod D} chi(1-g^(i-k)) with k=0,...,p-2; compute B^T B and rank mod p. The proof is independent of this finite census.

## Archive vocabulary bridges
- March [Paley T11 cycle/subtournament analysis](https://github.com/eliottcassidy2000/math/commit/b2a2592b968bc39ed74364a5065092a2147f06f6): full tournament symmetry versus marked row statistics. Here a pair of global low-energy directions comes from exact character orthogonality.
- [Divisor zero-board minimum marked columns](https://github.com/eliottcassidy2000/math/commit/6f13d1fb9b890e3cdd1a7ca277d3f675f0461591): a full rank board whose unit Smith factors contrast with the explicit prime loss in the coset board.
- [Deck Kirchhoff Smith absorption law](https://github.com/eliottcassidy2000/math/commit/15208844b5c5d1d5aa149959232a154443bb6f1e): the determinant does not by itself identify cyclic Smith factors; the integral scaled inverse supplies the missing bound here.
- The previous pair-window Gram syndrome and finite-field hyperplane bank results give the information interpretation: counting produces real rank without necessarily separating members of each named cell.
