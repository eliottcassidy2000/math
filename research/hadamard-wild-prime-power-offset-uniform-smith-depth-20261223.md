# Pass211 — wild prime-power clock lifts elementary moments to uniform depth
Roots: cyclotomic leading-unit overlap, primitive tap precision staircase, cyclic blind digits. Pure math.

Let n=p^a, p odd, connected offset graph with k distinct offsets, p∤k. Define m as first nonzero coefficient of α(1+t)=k²−A(1+t)A((1+t)^−1) mod p, and assume m<=p−1. Then
K(G_D)[p^∞] ≅ (Z/p^a)^(m−1).
Thus the moment rank does not change and *every* missing direction acquires exactly the physical depth a, with no extra carry skew.

Proof. Schur complement by k gives cokernel of multiplication by α on Z_p[X]/(X^(p^a)−1), which is equivalently Z_p[[t]]/((1+t)^(p^a)−1) since t topologically nilpotent there. The series α has a double zero at t=0 exactly, by symmetry. Its quotient by t² is, by p-adic Weierstrass preparation, a unit times distinguished monic degree m−2 polynomial with all lower coefficients divisible by p. Thus R=Z_p[[t]]/(α) is finite free rank m, with t^m∈p t² R. Since m<=p−1, t^(p−1)/p∈t²R, well-defined by freeness. Consequently
(1+t)^p−1 = p t U(t)
in R, with U a unit: its constant is 1, and the divided last term lies in t²R, the other intermediate terms in tR. Iterating the binomial identity for an element divisible by p gives (1+t)^(p^a)−1=p^a t times a unit (odd p; in fact the next-stage factor is 1 modulo p). The quotient is R/(p^a tR). Evaluation at 0 splits off one free Z_p, and tR is free rank m−1, yielding the claimed group.

The leading coefficient condition through m<p depends only on offset differences mod p, and the even m is the first nonzero moment of those multiplicities. Example any lifted triple with distinct reduced residues {0,1,t} and primitive-sixth t at p>=7 gives m6 and p-primary (Z/p^a)^5; ordinary triples m2 give one cyclic p^a. The theorem also applies to multiplicity charts when reduced offsets repeat and the marked m remains <=p−1.

Together with tame pairing pass210, for every n=p^a in this regime the complete group still splits abstractly as C_(kn)⊕B⊕B. This is an actual ramified lattice comparison: the product-clock determinant alone would not have proved uniform valuation a on every direction. Cases p|k or higher initial m need genuinely different local structures.
