# The smallest all-prime permutation-lattice aliases at each joint arity

Take a finite abelian group (G=\prod P_i), with distinct primary primes (p_i) and primary generator ranks (r_i=\dim_{\mathbf F_{p_i}}P_i/p_iP_i). A named depth-(t) bank measures the joint fixed-point counts of every tuple of at most (t) group elements. We consider finite (G)-sets, not necessarily transitive or faithful.

**Exact minimum.** Put (d=\max(2,t+1)) and
$$
f(p,r)=p\prod_{j=1}^{r-1}(1+p^j).
$$
Among distinct finite (G)-sets whose permutation lattices are isomorphic at every prime and whose named depth-(t) banks agree, the least common size is
$$
\boxed{\min_{i\ne j:\,r_i\ge d,\,r_j\ge2} 2 f(p_i,d) f(p_j,2).}
$$
If there is no such pair, no alias exists. In particular, on (C_2^3\times C_3^3) the unrestricted local minimum is **144**, and the minimum when even all pair tests agree is **720**, not the 2,160-point size required when *all proper subgroup marks* agree. The latter stronger comparison and its 2,160-point value come from [the top-mark construction](https://github.com/eliottcassidy2000/math/blob/e78e143f8e7275ec4990db2a284eb7049a4a6fde/research/artin_all_prime_local_aliases_arbitrary_arity_sharp_proper_marks_20261214.md).

### Restrict first; then pay for the first nonzero mark

Write (z=[X]-[Y]) and choose an inclusion-minimal subgroup (H\le G) with nonzero mark. Restriction keeps the underlying cardinalities, and (z|_H) has exactly one nonzero mark, at (H). By [the all-prime local classification](https://github.com/eliottcassidy2000/math/blob/72bf5706e0e19d94d68e8291f8c5d89fd38beadc/research/artin_all_prime_local_permutation_kernel_exact_pair_ideal_20261214.md), (H) has at least two noncyclic primary factors. Also (H) needs more than (t) generators: generating a subgroup and taking the intersection of the corresponding fixed sets are the same test. For finite abelian groups the number of generators is the maximum of the primary ranks, by CRT. Thus some factor of (H) has rank at least (d), and another has rank at least two.

For clarity, compute the cost of a single nonzero top mark. If the ranks of the nontrivial primary factors of (H) are (h_a), the Frattini quotient is (E=\prod_a C_{p_a}^{h_a}). Every proper subgroup of (H) has a proper image in (E): any subgroup surjecting onto (H/\Phi(H)) generates (H), since every maximal subgroup contains (\Phi(H)). Inflation carries the top-only rational mark line of (E) onto that of (H); furthermore it preserves primitive integral vectors there, since it maps each transitive orbit basis vector to a distinct transitive orbit basis vector. It also preserves sizes.

For one elementary factor (V=C_p^h) the rational top idempotent has orbit-basis coefficient (mu(U,V)/[V:U]) at ([V/U]), directly by mark inversion (also [Gluck, 1981](https://projecteuclid.org/journals/illinois-journal-of-mathematics/volume-25/issue-1/Idempotent-formula-for-the-Burnside-algebra-with-applications-to-the/10.1215/ijm/1256047365.full)). At codimension (j) the numerator is ((-1)^j p^{j(j-1)/2}), from the Gaussian-binomial recurrence for the subspace lattice. Multiplying by (p) gives integral coefficients and codimension one has coefficient (-1), proving primitivity. The weighted absolute mass is (p\sum_j {h\brack j}_p p^{j(j-1)/2}=2f(p,h)) by the Gaussian binomial theorem. These primitive relations tensor over distinct primes: a coefficient of absolute value one is obtained by selecting a hyperplane in every factor. Absolute mass multiplies; the positive and negative masses agree since the trivial mark vanishes. With (s) nontrivial factors the least per-side mass on the top-only line is therefore (2^{s-1}\prod_a f(p_a,h_a)).

Restricting a pair of positive sets can only leave that mass unchanged or introduce cancelling orbit copies. Hence its common size is at least the displayed top-only mass of (H). Drop unneeded primary factors and decrease the remaining ranks to (d,2) for a lower bound. The primary subgroup ranks are bounded by the ranks of (G) (compare their elementary (p)-torsion subgroups), so the witness indices are among those in the minimum.

### Achieve it by the smallest appropriate quotient

For any eligible ordered pair, take a quotient of (G) onto (C_{p_i}^d\times C_{p_j}^2). Use the two sides of the primitive tensor relation on that quotient, inflated to (G). A subgroup has nonzero mark difference only if it surjects onto that quotient. It then needs at least (d) generators, and at least two of its primary components are noncyclic. Thus all the named depth-(t) tests and all the local lattice comparisons agree, but a lifted generating (d)-tuple distinguishes the sets. This attains the minimum and makes the first detecting arity exactly (d). The construction does not require direct summands of (G) and works for prime-power cyclic factors of arbitrary exponents.

More generally, if an abstract bank sees all marks with at most (b-1) noncyclic primary components, with (b\ge2), the same proof replaces the two factors by (b): the least size is (2^{b-1}) times the minimum product of (f)'s at ranks ((d,2,\ldots,2)) on distinct eligible primes. This is a statement about the specified mark bank.

### Archive transfer and limits

The [atlas entry on ternary radical erasures](https://github.com/eliottcassidy2000/abstract-structures/blob/081db02bc523e2f09189ab97f5288b6898d136c6/abstract-concepts/ternary-radical-erasure-interval-linkage.md) keeps the actual positions of surviving tests, not just their number. Here their analogous positions are primary subgroup ranks; in particular the extra hidden coordinates counted by the local-kernel rank cannot be used to cancel the first support witness without eliminating its mark. The cost here is an exact minimum for positive finite sets, not an assertion that their action is faithful, that histogram equality suffices, or that this furnishes an arithmetic Frobenius or an absolute shtuka.
