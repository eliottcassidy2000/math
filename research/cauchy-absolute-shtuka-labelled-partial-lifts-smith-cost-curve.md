# Exact integral cost curve for labelled partial lifts

The [field-level no-borrowing test](https://github.com/eliottcassidy2000/math/blob/fdc636d3da3650e1732117071fcadc0f9a65aeeb/research/absolute-shtuka-partial-lifts-without-borrowing-membership-rank.md) counts how many independently eligible vectors can occupy their own named slots. Over a DVR or the integers one can trade index for more named lifts. The full budget curve is obtained by sorting the Smith factors of the *own-slot images*, not the raw joint-step ranks.

Let R be a DVR with finite residue field or Z. Let G be the lattice on a priority quotient, whose induced rational flags split jointly. For each occupied membership type a, let V_a be the rational joint step, W_a the sum of its strictly deeper steps, and
```
Q_a = (G ∩ V_a)/(G ∩ W_a).
```
An eligible lift for a means a vector in a specified R-submodule X_a of G∩V_a, for example the actual image of the original lattice with all named memberships imposed before projection. Record its image J_a in Q_a. Write rank(J_a)=h_a and let s_(a,1)|...|s_(a,h_a) be the nonzero Smith factors of the inclusion. A basis column must project to its own Q_a slot: it cannot satisfy the quota by landing in a deeper type. Unconstrained columns need not belong to X_a.

Let D_0 be the ordinary minimal index to split the induced flags on G. To choose a full adapted sublattice with at least K eligible basis columns, one must have K<=sum h_a. The minimum possible index is
```
D_0 · product of the K smallest norms of s_(a,j), pooled across all a.
```
For a DVR the norm of π^v is q^v. If the quotas k_a are specified, rather than just K, take the product of the first k_a norms in each named slot. In particular for the saturated lattice with zero extra budget the number of eligible columns in an optimum is the count of unit factors, which may be strictly smaller than the field-level rank count.

## Lower bound and construction

Fix a type of rank r and suppose k own-slot columns project into J⊂Q. In Smith coordinates, every k-row minor of those columns is divisible by s_1···s_k: expand in the Smith generators, noting that any product of k distinct factors is divisible by the product of the smallest k. Laplace expansion by these columns gives the same divisibility for the whole r-column determinant. If k exceeds rank J, the determinant vanishes. Each type contributes its determinant factor independently to the ordinary adapted repair determinant by the [graded index factorization](https://github.com/eliottcassidy2000/math/blob/86d24c918e8a1517df113113f99018bf3fe98e3f/research/erdos-absolute-shtuka-priority-flag-integral-repair-chain-rule.md).

Choose a Smith basis for each free Q_a. In the first k_a coordinates use the columns s_(a,j)e_j and lift them through X_a, which is possible by the definition of J_a. In all other coordinates use the unit basis column and lift it through G∩V_a. The full triangular matrix is adapted and realizes equality. Minimizing over allocations of K columns is just sorting: factors in each slot are already nondecreasing in norm and ties can be taken in prefix order.

For example if the nonunit own-slot valuations available after all unit lifts are (1,4) and (2,2) at two types, the successive extra costs are q, q³, q⁵ and q⁹. No change in the individual field-level ranks detects this curve. This is an ordinary integral lifting problem; named transport or Frobenius-equivariance would further restrict the eligible modules and is not supplied by the argument.
