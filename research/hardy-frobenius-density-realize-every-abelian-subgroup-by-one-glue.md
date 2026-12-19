# One congruence glue realizes any abelian Frobenius-density subgroup

The [one-prime glue on Q(i)×Q](https://github.com/eliottcassidy2000/math/blob/51cdb0fe1ce3b3a5b21f22302649e15912615277/research/heraclitus-frobenius-lift-prime-density-center.md) cuts the lift density in half. The same mechanism realizes an arbitrary subgroup, not just a single distinguished prime.

Let K/Q be a nontrivial finite abelian Galois extension, G its Galois group, and H any subgroup. Choose a rational prime q completely split in K and label its primes by G, using one fixed prime as the origin. Define the order
```
R_H = {(x,z) in O_K × Z : x mod P_h = z mod q for every h in H}.
```
The residue fields at q are canonically F_q, and the equalities are ring equalities. This is a full-rank subring containing q(O_K×Z). It is finite free over Z.

**Stabilizer.** On the normalization a generic automorphism is (g,id) with g in G: the two field factors have distinct degrees. It preserves the order exactly when gH=H, hence iff g is in H. If gH differs from H, the residue CRT at q supplies an x zero on all marked factors and 1 on a factor belonging to precisely one of the two sets, explicitly witnessing failure of preservation. Thus the integral constraint selects exactly the desired translations.

**Lift criterion away from finitely many primes.** For p unramified in K and p≠q, reduction of the order agrees with reduction of O_K×Z, since its index has only q as a prime factor. On K, a Frobenius lift then acts by the unique common abelian Frobenius g_p. To see uniqueness, any automorphism inducing the p-power map on the product of residue fields must fix each prime over p and act as residue Frobenius there; at an unramified prime the decomposition-group map to the residue Galois group is an isomorphism. An endomorphism of the generic product inducing that map cannot collapse a field factor, because reduction is an automorphism; alternatively the only potential non-permutation endomorphism replaces K by Q in the K slot and cannot match the residue power map on a product of total dimension [K:Q]. The Frobenius lift exists precisely when g_p belongs to H. The allowed lifts commute because G is abelian.

By the abelian Frobenius density theorem the density is |H|/|G|. In particular one can get 1/m for any integer m>=2: choose a prime l≡1 mod m and the degree-m cyclic subfield of the l-th cyclotomic field, then use H={1}. The generic algebra before gluing admits lifts at all unramified primes. The order, rather than the field, supplies the density change.

This is an exact density construction for orders, not a cycle-charge repair with all prime lifts: the integer factor remains, and its projection still obstructs the three units u,v,u+v.
