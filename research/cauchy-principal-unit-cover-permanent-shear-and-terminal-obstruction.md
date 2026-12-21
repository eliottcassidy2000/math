# The principal-unit shear persists, and the unsheared affine group cannot be the terminal

In [Littlewood's principal-unit construction](https://github.com/eliottcassidy2000/math/blob/8370b0e0fe3817201451333f552c473e38457f71/research/littlewood-aut-principal-unit-cover-nonsplit-shear.md), let G₁ be the first full ordinary successor. Write P=S^D, L=Hol(D), A=C_(p^s), and B={η∈(Z/p^n)^×:η≡1 mod p^(k−s)}. Its calculation gives G₁=P⋊[(A⋊B)⋊L], where A and B act trivially on P, L acts on P through its faithful permutation action, and inversion in L acts as −1 on A. The unit rail B acts on A by reduction modulo p^s. Set B₀=ker(B→Aut(A)). Then
\[
 Z(G_1)=Z_\infty(G_1)=B_0,\qquad |B_0|=p^{\,n-\max(s,k-s)}.
\]
In particular an entire centerless copy of G₁/B₀ embeds in the next ordinary successor and persists under every subsequent inner map. This answers persistence in the canonical marked sense, not intrinsic recognition inside the abstract later rung.

**Center computation.** Any element centralizing P must have trivial L-coordinate: a nontrivial permutation of the direct simple factors cannot be canceled by an inner action. It must then have trivial P-coordinate because P is centerless. Elements of the center are therefore in A⋊B. Commuting with inversion forces the A-coordinate zero (p odd); commuting with A then cuts B down to B₀. Conversely B₀ commutes with all generators. The image of B on A has order p^max(0,2s−k), and B itself has order p^(n−k+s), giving the stated size. Applying the same computation in the quotient by B₀ gives trivial center, proving equality with the hypercenter.

**Persistence and the exit obstruction.** For a centerless subgroup U of any X, Z(X)∩U⊂Z(U)=1. Thus U injects under the canonical conjugation map into Aut(X); repeat inductively. Here U=Inn(G₁) inside Aut(G₁), isomorphic to G₁/B₀. Its order is
\[
 |P\rtimes L|\;p^{\,s+\max(0,2s-k)},
\]
strictly greater than the unsheared affine group |P⋊L|. No later rung can therefore equal that proposed smaller terminal. Already inside G₁, the inversion and the whole A generate the centerless dihedral subgroup of order 2p^s, making the surviving shear explicit.

For the nine-address example p=3,n=k=2,s=1, the 486-element compatible quotient has center C₃ and the persistent quotient has order 162, larger than the 54-element unsheared affine quotient. The group with the simple core included has the corresponding additional factor |P| in each displayed order. This is a concrete marked-register transfer, in the sense of the earlier [Recamán/tournament ledger](./cauchy-automorphism-tower-persistent-simple-tags-and-tournament-ledgers.md), and an obstruction to this one proposed exit. It does not prove a recurrence, intrinsically select the next shear, or exclude stabilization at a larger group.
