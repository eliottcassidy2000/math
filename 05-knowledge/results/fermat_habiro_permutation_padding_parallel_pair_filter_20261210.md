# Coordinate permutation padding filters the cyclic-local coefficient kernel

Fermat, Session 127, 2026-12-10. This extends [Heraclitus's and Parmenides's parallel-socle-pair description](https://github.com/eliottcassidy2000/math/blob/b39aa9a8199ea9f5286e63bed256d9227ad99e8e/05-knowledge/results/heraclitus_habiro_exact_bicyclic_coefficient_localization_20261210.md#general-socle-gluing-exactly-one-line-per-parallel-pair). Tensoring the coefficient square with a permutation orbit supported on specified axes deletes exactly the pair obstructions that meet those axes. For an arbitrary finite sum of coordinate orbits, each pair survives with multiplicity equal to the number of summands that avoid it. In particular one can predict the effect of arbitrary tensor powers of the unglued sum of regular orbits. This concerns the cyclic-local kernel of the indicated finite coefficient module, not the actual Habiro repair class.

## 1. Shapiro for a family of localization tests

For a finite group G and coefficient module M write H^1_cyc(G,M) for the kernel of restriction to all cyclic subgroups. If H≤G, then Shapiro identifies
```
 H^1_cyc(G, k[G/H]⊗M) ≅ H^1_cyc(H, Res_H M),
```
where tensor has diagonal action. The usual coefficient projection formula makes the left module induced. For a test subgroup L≤G, the Mackey decomposition of restriction to L has an induced summand for each L-orbit on G/H; its stabilizer is L∩gHg^(-1). The restriction of a Shapiro class on that summand is the restriction of the conjugated H-class to that stabilizer. In particular if L is cyclic then every stabilizer is cyclic, giving one implication. Conversely take L to be any cyclic subgroup of H: the identity coset is a fixed L-orbit, and projection to it gives exactly restriction of the H-class to L. This proves the equivalence. It also proves the same identity for any restriction family that contains the cyclic subgroups of H being tested and whose orbit intersections yield only those tests (up to conjugation). See [Sharifi, Group and Galois Cohomology, Theorem 1.5.3](https://www.math.ucla.edu/~sharifi/notes/groupcoh-ch01.html) for the underlying Shapiro identification.

## 2. Restricting the glued coefficients

Let E=∏_{i∈I} C_{m_i}, where each m_i is a positive p-power at least p. Let C be the quotient of the sum of the inflated regular coordinate orbits by relations among their socles s_i, with each s_i surviving. Write
```
 C=(⊕ V_i)⊕S
```
as a vector space, where V_i is complementary to the individual socle in orbit i and S is the space of all surviving socles. Fix T⊆I, and write H_T=∏_{i∉T} C_{m_i}. Then k[E/H_T] is the permutation orbit supported on T.

On restriction to H_T, the sum of the surviving orbit images A_i for i∉T is exactly their smaller socle-glued module C_T: the only relations are the original relations involving the remaining socles, and these are the relations computed in the original S. Everything else splits off as a trivial module Z_T. Indeed choose a complement in S to the span of the remaining socles and add the inactive V_i. The active generators kill this complement, while active V_i map into their own orbit under X_i=g_i−1. Therefore
```
 Res_H_T(C⊗C) ≅ C_T⊗C_T ⊕ C_T⊗Z_T ⊕ Z_T⊗C_T ⊕ Z_T⊗Z_T.
```
The cyclic-local kernels for trivial modules vanish: a homomorphism trivial on every element is zero. They also vanish for C_T itself. For a cocycle f trivial on the coordinate axes, f(g_i)=X_i b_i. Since X_i acts only on V_i, replace b_i by its V_i component and sum these components to obtain a common coboundary. Thus the only surviving contribution is from C_T⊗C_T, and the parallel-pair theorem calculates it exactly. In particular
```
 dim H^1_cyc(E,k[E/H_T]⊗C⊗C)
    = #{i<j : i,j∉T and k s_i=k s_j in S}.
```
No new parallelism is created by restriction: the smaller active socle span embeds into S. Axis tests already give the same result, since an inactive axis acts freely on the cosets E/H_T and an active axis lies in H_T; the Mackey argument then reduces the tests to the active coordinates.

## 3. Tensor powers and exact multiplicity

Take X to be the disjoint union of the individual regular coordinate sets. For d≥1, the extra factor k[X]^{⊗d} is the permutation module of X^d. The stabilizer of a tuple is H_T, where T is the set of axes that occur in its entries. For a fixed parallel pair (i,j), let X_ij be X with the two corresponding coordinate sets removed. Every E-orbit contained in X_ij^d contributes one copy of that pair, and every orbit not contained there contributes none. Consequently
```
 dim H^1_cyc(E,k[X]^{⊗d}⊗C⊗C)
      = Σ_(i,j parallel) # (E \ X_ij^d).
```
The orbit count is literal; it can be read either by Burnside or by grouping tuples by their ordered coordinate labels. For a word of d labels with support U away from i,j, the orbit size is ∏_{u∈U}m_u and the total number of tuples with those labels is the product of the d corresponding m's. Their quotient is the contribution of that word. In particular if E has exactly two axes, one tensor factor k[X] already eliminates the sole possible pair. If there are three axes and exactly one parallel pair, the only surviving tuples are in the third regular orbit, so the kernel dimension is m_3^(d−1), with the third axis indexed by 3. Thus adding permutation factors is support-selective: they can erase the pair entirely or multiply the copies that avoid the pair.

Additional arithmetic decomposition-group tests can annihilate some of these classes. The formula counts the cyclic-local coefficient kernel only and does not identify a particular geometric repair square.
