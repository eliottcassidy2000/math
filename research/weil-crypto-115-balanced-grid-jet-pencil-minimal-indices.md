# Balanced nested-grid shelves: exact pencil indices and eventual affine growth

Ordered session 115. [Pinned source heading only](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000115-reversible-circuits-spectral-gap/README.md). Independent algebra.

Session 114 gave a finite jet compiler for arbitrary nested two-deficit masks and fixed-slack stabilization on unequal grids. The balanced case a=b instead has exact piecewise-affine growth governed by polynomial matrix minimal indices. This gives a sharp abstract bound on how late any new cancellation channel can appear.

Let S₂⊂S₁ be arbitrary marked subsets of the grid, base multiplicity r, raised orders r+1/r+2 respectively. Fix degree D=ra+s. Then all coefficients of the generators A^jB^(r−j) have the same degree s. Keep the earlier notation h₁(s), and W=W_s⊂E⊕E for the derivative pair space, w=dim W. Write U,V:W→E for its two projections. The jet child convolution is multiplication by the polynomial matrix
P(z)=V+zU
on W-valued polynomials of degree ≤r.

Let q=dim_{C(z)}ker P(z). The polynomial solution module ker P(z) ∩ W[z] is free over C[z], rank q (submodule of a free module over a PID). Choose a polynomial basis g₁,…,g_q with independent leading coefficient vectors and write ε_i=deg g_i.

Then the exact additional rank is
**rank M_r=(r+1)w−Σ_i max(0,r−ε_i+1).**
Including leading jets, the complete penalty is (r+1)h₁(s)+rank M_r. The original complete-intersection section dimension is (r+1)B(s)−r B(s−a), with B(t)=binom(t+2,2) for t≥0 else0. Subtracting gives every balanced nested-mask shelf.

## Proof and finite bound

A reduced polynomial basis as above exists by elementary column reduction: start with any polynomial module basis, take a linear dependence among leading coefficient vectors, replace a member of maximal degree in that dependence by the combination with other members shifted by powers of z to match degrees and cancel the leading vector. The basis operation is unimodular and decreases total degree; iterate. With independent leading vectors, no leading terms can cancel when combining the basis with polynomial coefficients. Thus a combination has degree ≤r exactly when each coefficient multiplying g_i has degree ≤r−ε_i. This gives the kernel dimension sum and rank formula.

Moreover every ε_i≤rank_{C(z)} P. Choose an invertible minor of size R=rank P, solve for pivot columns in terms of each free variable, and clear denominators by its determinant. Cramer's rule supplies q polynomial kernel vectors of degree ≤R (entries of P are degree≤1). They span the kernel over C(z). If any reduced basis member had degree>R, predictable degree would exclude it from every one of these vectors, contradiction. Hence **all breakpoints occur by r≤min(dim W,|S₂|)**. Afterwards rank M_r=(r+1)(w−q)+Σ ε_i and the shelf dimension is affine in r.

Equivalently across the multiplicity variable z, the additional-rank generating function is [w−Σ z^ε_i]/(1−z)^2.

## Sharpness in the abstract child system

Take W dimension k+1 and E dimension k, U=[I_k 0], V=[0 I_k]. The pair map W→E⊕E is injective. P(z) has one primitive kernel vector (1,−z,z²,…,(−z)^k), so the only minimal index is exactly k=rank P. Thus even nearest-neighbor child couplings can hide a zero direction until an arbitrarily long chain closes. This is sharp as an abstract derivative relation; no assertion every such relation is realized by a particular geometric mask.

Two simple limits: W=E⊕E gives |E| minimal indices all one and rank (r+2)|E|; W=graph(T) has no polynomial kernel at all and rank (r+1)|E|. Balanced geometry therefore need not have one universal slope selected by rank of the separate derivative projections.

## Connections

This is an exact bridge between the user's Rule90 overlapping triangle and Frobenius/Smith layer ideas: the polynomial minimal index is a named length of invisible carry, not just a kernel dimension. The Zeckendorf staircase becomes a list of activation degrees; the paired tournament-clifford axes become a matrix pencil; the earlier first-hit Gilbreath delayed failure is the same distinction between a finite prefix and eventual closure. The peer's nested-Ferrers returns and latest ordinary Aut primary transport motivate retaining the entire pencil. No general Gilbreath or arithmetic shtuka claim.
