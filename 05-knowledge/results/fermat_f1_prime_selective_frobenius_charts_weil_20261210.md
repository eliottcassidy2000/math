# One torsion-free monoid with independently prescribed prime Frobenius charts

**Status:** PROVED, with a finite mask check of the example. This is about affine semigroup rings and the normalization quotient's transverse local cohomology; no Artin or Habiro identification is asserted.

Extend the [single-prime face-filtration construction](fermat_f1_frobenius_face_filtration_cohomology_20261210.md). Given finitely many primes p_i and at each prime a finite decreasing simplicial filtration on a common set of r vertices, one torsion-free affine monoid realizes each filtration's restriction maps as successive Frobenius maps in that characteristic, on an explicitly selected degree ray. Moreover, the monoid ring is Frobenius split at every other prime. If every selected filtration starts nonvoid, it fails F-purity at exactly the selected primes.

## Construction over the integers

Write the i-th filtration as Δ_i,0 ⊇ … ⊇ Δ_i,a_i=void, all proper (none contains the full r-vertex face). Let M=∏ p_i^a_i, ν_i(n)=min(v_(p_i)(n),a_i), with ν_i(0)=a_i. Put
```
K(n)=⋃_i Δ_i,ν_i(n)
S={(b,n)∈N^r × N : supp(b) is not a face of K(n)}.
```
For any n,n′ the capped valuation of n+n′ in coordinate i is at least the lesser starting valuation. The support of b+b′ contains the support of the operand at that lesser valuation, so it is not a face of the corresponding starting complex or any subsequent subcomplex. Thus S is an additive monoid. The coordinate steps (e_j,0) and (0,M) are in S. In each residue j mod M take the finitely many minimal support masks missing from K(j), which together with the steps generate S. The list is nonempty because the full vertex support is missing from each proper K(j). A generator in residue 1, after subtracting transverse steps in the group, gives (0,1). Consequently the group is Z^(r+1), the cone is the full orthant, and the saturation is N^(r+1).

In characteristic p_i, take n_i=M/p_i^a_i. At n_i p_i^v the j≠i valuations are already capped, so K(n_i p_i^v)=Δ_i,v until the terminal void stage. Let D=k[N^(r+1)]/k[S] (the additive normalization quotient). Its slice at n is k[K(n)] as a transverse module. By the [multigraded Stanley–Reisner Čech description](https://sites.math.duke.edu/~ezra/CMmonomialIdeals/cmMonomialIdeals.pdf), the map on transverse-degree-zero cohomology is exactly the reduced-cohomology restriction from Δ_i,v to Δ_i,v+1, with cohomological shift by one, coefficient Frobenius included. More directly, the Čech summand for inverting a set J of variables is one copy of k exactly when J is a face of the source; it maps by coefficient Frobenius to the same summand if that face remains, and to zero otherwise. In negative transverse multidegrees the same argument restricts the links, with the shift appropriate to the negative support. The rays for different primes have no compatibility condition on their input filtrations, since every other coordinate is terminal on each chosen ray.

## Exact exceptional set for F-purity

Work over F_q for a prime q. If q∤M, then ν_i(qn)=ν_i(n) for every i. Since multiplication by q preserves transverse support, whenever q(b,n)∈S, also (b,n)∈S. Project onto monomials whose entire exponent vector lies in qZ^(r+1), divide their exponents by q, and send the other monomials to zero. This gives a retraction of Frobenius as a module map (multiplication on the Frobenius pushforward adds q times an exponent), so the ring is Frobenius split, hence F-pure. On the normalization quotient's transverse local cohomology the terms go to identical face/link complexes in reindexed multidegrees, so Frobenius there is injective as well.

If the p_i filtration starts nonvoid, there is a face lost at some transition v→v+1. On the isolated p_i ray take its squarefree exponent b and n=n_i p_i^v. Then u=(b,n) is a hole with p_i u∈S. Choose s∈S with full transverse support, for instance ((1,…,1),0), so s+u∈S. The monomial t^(s+u) does not belong to the principal ideal (t^s), but its p_i-th power belongs to (t^(p_i s)). Thus this principal ideal is not Frobenius closed, which rules out purity (purity would make R/I→F_*R/I F_*R injective for every ideal I).

## A 3-versus-5 rank probe

Use six vertices, with X the union of a filled triangle on {1,2,3} and the boundary of a disjoint triangle on {4,5,6}. At 3 take X→the first boundary→void; at 5 take X→the second boundary→void. Then M=225 and the exposed degree rays are 25→75→225 and 9→45→225. Their counts of missing support masks are the same, 14→7→0, yet restriction on reduced H¹ has rank 0 at 3 and rank 1 at 5. The rank test follows because the first circle bounds a two-simplex in X and the second generates H¹. Finite bit-mask calculation checked these support counts and monoid closure on more than six million support/residue pairs; the valuation proof is uniform. The resemblance to simultaneous CRT tags and to separating kernel loss from local lattice cost in the Slack discussion is structural, not an identification of the objects.
