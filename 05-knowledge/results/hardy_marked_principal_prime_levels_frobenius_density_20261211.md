# Principal prime levels already detect marked transport unboundedness

[Hadamard's principal gluing theorem](https://github.com/eliottcassidy2000/math/commit/06c1d0b971d278f6ba43f1aff0420077ffa23243) shows that cancelling ideal classes does not fix the height obstruction. One need not batch levels: if the geometric full-support eigenline criterion holds, **principal prime ideals alone give unbounded admissible levels**. There is an exact Frobenius density formula for them and for each other ideal class.

## Which prime ideals work?

Let A₁,...,A_s be the fixed transports in GL_r(O_K). In a finite Galois extension F/K split their characteristic polynomials. Make the finite list T of eigenvalue tuples λ=(λ₁,...,λ_s) whose joint eigenspace

    E_λ = ⋂_j ker(A_j−λ_j I)

is contained in none of the r coordinate hyperplanes. This is equivalent to having a vector of full support because F is infinite. The spaces need not be one-dimensional; T includes tuples, not a choice of geometric eigenline.

Outside finitely many primes, a prime 𝔭 admits the marked level iff its Frobenius on F fixes some tuple in T. To prove this, first exclude the finite primes where distinct roots of any squarefree characteristic factor become equal upon reduction. Every modular eigenvalue tuple then lifts uniquely as a tuple of roots. Exclude also the finitely many primes where the rank of a joint stacked matrix, or the rank after adding any one coordinate row, changes. This is possible by choosing a nonzero maximal minor of each relevant matrix and clearing denominators. These rank tests preserve exactly membership in T. A residue-field line necessarily has residue-field eigenvalues, hence a fixed tuple. Conversely, if a tuple is fixed, its joint kernel is defined over the residue field. It is not contained in any coordinate hyperplane. For absolute residue size greater than r, the union of the r proper hyperplane sections cannot cover that kernel; choose a vector outside them and normalize its last coordinate. This gives an admissible phase modulo 𝔭.

## Add principality without erasing the transport test

Let H/K be the Hilbert class field, E=FH and G=Gal(E/K). Let c be an ideal class, identified with Artin(c) in Gal(H/K) using arithmetic Frobenius. The marked admissible prime ideals of class c thus have natural density among prime ideals of K

    #{g∈G : g|H=Artin(c) and g|F fixes a tuple in T} / |G|.

This uses [the class-field principal-prime correspondence](https://kskedlaya.org/cft/sec_principal.html) and Chebotarev, or equivalently the identity case of the [principal Chebotarev framework](https://arxiv.org/abs/2109.01217). If T is nonempty, the identity contributes at least 1/[E:K] in the principal class. This gives pairwise coprime principal prime levels with unbounded norms, still after excluding any finite set. If T is empty, the fixed tuple test fails outside finitely many primes, consistently with the original uniform bound. Principality and transport are generally not independent; the intersection F∩H is accounted for by using G, not by multiplying marginal densities. These are densities of prime ideals, not a probability law for chosen generators.

The phase is kept when passing to the free lattice. Its index is Norm(𝔭)^(r−1), so the original determinant lower bound still makes the top marked minimum diverge. This is a number-ring transport model, not a construction of an absolute shtuka.

## Exact check over Q(√−5)

Use Hadamard's A with line polynomial u²−(1+s)u+1, with s=√−5. For the single principal prime ideal 𝔭=(6−s) of norm 41, take u=23. The exact identity is

    23²−(1+s)23+1 = (6−s)(77+9s).

The phase is a unit, and no nonprincipal factors need to be glued. The discriminant −8+2s has norm 84. An odd valuation above 7 implies that the quadratic eigenvalue extension is ramified, hence distinct from the Hilbert class field (quadratic here: the Minkowski bound leaves only the nonprincipal norm-2 prime generator, whose square is principal). The two quadratic fields are therefore linearly disjoint over K. The principal admissible prime-ideal density in this example is exactly **1/4**.
