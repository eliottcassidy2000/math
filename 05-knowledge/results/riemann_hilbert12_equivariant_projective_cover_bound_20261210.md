# The exact equivariant cyclotomic cost is a projective cover

Let K/Q be Galois with group G of order d, let L/Q be a fixed finite field containing K, and fix a prime power m=ℓ^a. Set R=Z/ℓ^a and A=R[G]. Using [single-prime ray fields](https://github.com/eliottcassidy2000/math/commit/b86cefaf43dfe36e10f479efb9ba3640b9e65a8b), construct N regular inertia blocks at distinct rational primes all split in the normal closure of L. Write E/K for their compositum. Its relative Galois group is A^N, and E/Q is split with group A^N⋊G, by [Shapiro's lemma](https://math.ucla.edu/~sharifi/notes/groupcoh-ch01.html) for the coinduced regular module. Here each block is built from its own separate cyclic ray field and the G-conjugates, so each relative basis vector is detected by inertia at one marked prime.

Among Galois-over-Q descendants of E containing K that are disjoint over K from L·Q^ab, the exact largest possible relative degree is

    m^(N(d−t)),

where t is the R-rank of the indecomposable projective summand P of R[G] visible to the trivial residue module F_ℓ. Equivalently it is the dimension of the projective cover of the trivial module over F_ℓ[G]. The estimate applies even to quotients not free as R-modules. It refines simply deleting a constant diagonal, which can leave ℓ-primary coinvariants when ℓ divides d.

## The overlap is exactly the coinvariants

Every Galois-over-Q descendant containing K has group M⋊G for an A-module quotient M of A^N. Over K, its intersection with L·Q^ab has Galois group exactly the coinvariants M_G. In one direction the projection to M_G⋊G=M_G×G gives an abelian-over-Q subfield of relative degree |M_G| after adjoining K, so it is in K·Q^ab. For the other direction first suppose L is Galois over Q. On the intersection, inertia at the rational split primes is central elementwise by the diagonal inertia lemma: in any finite LC with C/Q abelian it fixes L and injects into Gal(C/Q). Because these marked inertia images generate the entire relative quotient of M, the action of G on that quotient is trivial. Hence it is a quotient of M_G. For general L the same upper bound follows by taking its normal closure, and the lower bound already holds in K·Q^ab.

The problem is thus to maximize |M| subject to M_G=0.

## The sharp loss in the regular module

Decompose the regular left module A as P⊕Q by splitting it into indecomposable summands. Since Hom_A(A,F_ℓ) has dimension one, exactly one of the summands is visible to the trivial residue module; call it P and denote its nonzero map by f:P→F_ℓ. Both summands are projective, and direct summands of the R-free module A are free over the local ring R. This describes P and t without the need to choose a particular model of the projective cover. Reduction modulo ℓ identifies P with the projective cover of the trivial module in the modular group algebra, using idempotent lifting through a nilpotent ideal.

Let U be the kernel of a candidate quotient A^N→M. If M_G=0, the componentwise residue augmentation A^N→F_ℓ^N maps U onto all of F_ℓ^N: otherwise its nonzero quotient would be a trivial quotient of M. By projectivity lift f^N:P^N→F_ℓ^N to a map P^N→U. Compose the lift with inclusion in A^N and projection to P^N to get T satisfying f^N T=f^N.

The endomorphism T is invertible. By Fitting's lemma a noninvertible T has a nonzero nilpotent direct summand of P^N, contained in ker(f^N) since f^N T^j=f^N. By Krull–Schmidt every nonzero direct summand of P^N contains a copy of P and hence admits a nonzero map to F_ℓ. Extending this map by zero on a complement contradicts the fact that every map P^N→F_ℓ factors through f^N (the latter follows coordinatewise from dim Hom_A(P,F_ℓ)=1). Therefore the lift embeds a copy of P^N in U, so |U|≥m^(Nt).

Equality is attained by killing just P^N. The surviving quotient Q^N has no map to F_ℓ and so has no nonzero coinvariants: any nonzero finite R-module has a nonzero residue quotient. This proves the order bound, with an actual maximizing quotient that is R-free. If ℓ∤d then t=1 by the averaging idempotent; if G is an ℓ-group then t=d since the modular group algebra is local. The intermediate cases are governed by the projective-cover dimension rather than by gcd(d,m) alone.

This result concerns equivariant descendants of the explicit split-prime construction. It does not bound nonequivariant ray classes or general Λ-scheme constructions.
