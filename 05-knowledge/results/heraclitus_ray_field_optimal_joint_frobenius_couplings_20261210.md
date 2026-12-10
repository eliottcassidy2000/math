# Optimal joint Frobenius tests, even for everywhere-unramified ray extensions

Fix two finite abelian groups \(G_1,G_2\) of exponent dividing \(w\). For each prime \(p\mid w\), let \(\lambda_{p,j}\) and \(\mu_{p,j}\) be their descending lists of \(p\)-primary cyclic exponents, padded by zeros. For primes of a common base unramified in two abelian extensions with those groups, write \(E_i(a)\) for residue degree dividing \(a\). Among all couplings of the two fields the largest possible density of \(E_1(a)\cap E_2(b)\) is
\[
 \prod_{p\mid w}p^{-\sum_j\max\{(\lambda_{p,j}-v_p(a))_+,\,
                                  (\mu_{p,j}-v_p(b))_+\}} .
\]
One pair attains these maxima **simultaneously for all** \(a,b\). Another attains all minima, which are the products of the marginal densities. Both pairs can be realized by three-view tame ray fields and made everywhere unramified over one common intermediate base. This is a universal version of the [particular carry-table joint Frobenius test](https://github.com/eliottcassidy2000/math/commit/18cd196d19af9a9c998c4246e93ee40a4e910429); it does not assert that the natural carry-table embedding is extremal.

## The coupling bound

Inside the character group of the compositum, write \(C_1,C_2\) for the characters of the two quotients. The event \(E_1(a)\) means Frobenius annihilates \(aC_1\), and likewise for \(E_2(b)\). Abelian Chebotarev gives joint density \(1/|aC_1+bC_2|\), and containment \(E_1(a)\subseteq E_2(b)\) at all unramified primes holds exactly when \(bC_2\subseteq aC_1\); necessity follows because any violating group element occurs as Frobenius. This recovers nesting criteria, not just numerical marginal comparisons.

A finite abelian \(p\)-group containing a subgroup of type \(\alpha\) has descending cyclic exponents at least \(\alpha\) coordinatewise. For every \(s\), this follows by embedding \(p^{s-1}C[p^s]\) in the corresponding vector space of the larger group: its dimension counts the exponents at least \(s\). Apply to both subgroups of the sum. Multiplication by \(a\) subtracts \(v_p(a)\) from every exponent, clipped at zero, proving the upper bound on density. Embed both \(p\)-primary character groups in the same free \(\mathbf Z/p^{v_p(w)}\)-module, with their cyclic factors aligned in decreasing exponent order. Their coordinate subgroups are nested in each slot, even after multiplication, so the sum has exactly the coordinatewise maximum type, for all clamps at once. Combine the primary embeddings by CRT. By contrast, separate coordinate supports give trivial intersection for all multiples and hence product densities, the minimum since a sum cannot have order larger than the product of its two subgroup orders.

## One unramified arithmetic realization

Let \(C_i\subset R^m\), \(R=\mathbf Z/w\), be the chosen aligned or separate embeddings (or any finite list of other couplings, padded to a common ambient module). Add one common mask. On the expanded marked variables take
\[
 D_i=\{(x,x+y_1,\ldots,x+y_m): x\in R,\ y\in C_i\},
 \qquad D_0=R(1,1,\ldots,1).
\]
Compile all \(D_i\) and \(D_0\) using the [three unit-neutral views](https://github.com/eliottcassidy2000/math/commit/afbfc43cb0b2bf98a2ed145e9a1055318b9c7bbf), padding occurrence slots per variable to a common maximum. Balance and copy views and physical primes are all shared. In particular the embedding from these marked variables into the full board is the same linear map for every code (every slot is just a signed copy). On \(D_0\), every actual coordinate, including every auxiliary copy, projects surjectively onto \(R\).

Let \(B/H\) be the ray subfield with character code \(D_0\), so \(B/H\) is cyclic of degree \(w\). Let \(F_i/H\) be the field of \(D_i\). Since \(D_0\subset D_i\) and the ambient phase at each mark has order \(w\), inertia has order \(w\) both in \(F_i/H\) and in \(B/H\). Restriction on inertia is surjective and therefore an isomorphism, making \(F_i/B\) unramified at every marked prime. There is no ramification elsewhere; in phase order two one uses the ordinary finite modulus, so no real place becomes complex. The relative character codes are \(D_i/D_0\simeq C_i\), compatibly with sums and intersections. Thus the selected optimal couplings occur over the same \(B\) with relative discriminant one. This complements the [affine family of pairwise disjoint unramified extensions](https://github.com/eliottcassidy2000/math/commit/f088d6cc8d5ec36a8512de6d7391549bc41830a4), but does not preserve that family's tightly constrained affine geometry.

The [odd-dilation divisor lattice](https://github.com/eliottcassidy2000/math/commit/44ec9c6dbd8e03a177fe0a8436b98e206f9fa21e) suggested requiring one alignment to work at all clamps, and the [typed Zeckendorf ranks](https://github.com/eliottcassidy2000/math/commit/2701d569f6b3a0416394209e66b97052524fe4dc) suggested comparing full cyclic-factor types rather than just subgroup sizes.
