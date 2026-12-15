# Exact index and annihilator of the abelian character defect

For a finite abelian G, let L be the rational virtual-character lattice evaluated on the set of cyclic subgroups (one generator per subgroup). Let M be the maximal scalar integral order for the prime Adams maps. The [cyclicity test and lower index bound](https://github.com/eliottcassidy2000/math/blob/f127df9db3a94e31543c52ce0ed891558b833598/research/scalar-abelian-character-order-cyclicity-criterion.md) distinguish cyclic and noncyclic groups. In fact both the exact index and the exponent of M/L are determined by the primary group types.

For a p-primary factor P of order p^n, let N_P be the number of its cyclic subgroups, including the trivial group. Let e_min be the smallest exponent of a nontrivial cyclic direct factor in the invariant-factor list of P; thus its order is p^e_min. Set
`S_P = Σ_(k≥0) (number of cyclic subgroups of p^k P − 1)`.
Write N_{p'} for the cyclic-subgroup count of the prime-to-p part of G. Then
$$
v_p([M:L])=N_{p'}\bigl(nN_P/2-S_P\bigr),
\qquad
v_p(\exp(M/L))=n-e_{\min}.
$$
The trivial-primary case is omitted. Unlike the existing identity-supported lower bound, the exponent depends on the *shortest* cyclic factor, not the longest. For P=C_(p²)×C_p, the index is p⁴ and the defect exponent is p².

## Index: orthogonality versus incoming depths

Use the rational character basis consisting of Galois orbit sums of the linear characters. These orbits correspond to cyclic subgroups in the dual of G. In the ordinary complex-character inner product, such a row has squared norm φ(|D|) for its dual cyclic subgroup D; different rows are orthogonal. On the rational class side, each cyclic subgroup C indexes φ(|C|) elements attaining the same row value. Thus for the integer evaluation matrix U,
`U diag(φ(|C|)/|G|) Uᵀ = diag(φ(|D|))`.
The cyclic-subgroup counts by order agree in G and its dual. Taking determinants gives `|det U|=|G|^(N_G/2)`.

For a nontrivial cyclic subgroup C of P write h(C)=max{k:C⊆p^kP}. This equals the maximum incoming chain length under the p-power map: lift a generator through p^k to see the converse direction. Apply the [incoming-depth maximal-order theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/eb182053261532784e83239247e9d287ce6e8177/notes/project-zeros-scalar-frobenius-incoming-depth-maximal-order.md): each cyclic-to-parent edge difference must be divisible by p^(h(C)+1). The edge differences and the root value are unimodular integral coordinates on the rooted p-tree. Consequently `[Z^(N_P):M_P]=p^(Σ_(C≠1)(h(C)+1))=p^S_P`. Counting descendants with h≥k gives the stated expression for S_P. This proves the primary index formula on comparing determinants.

For general G, cyclic subgroups and rational character orbit sums both factor over the primary decomposition. In p-adic coefficients the other primary evaluation determinants are units by orthogonality, and the only remaining congruences are the p-tree conditions in each fixed prime-to-p fiber. Thus the p-primary lattice quotient is a direct sum of N_{p'} copies of the P quotient, giving the displayed index and reducing the exponent to P.

## Exponent: isolate the shallowest cyclic factor

A basis of M_P is the constant function and, for each C≠1, p^(h(C)+1) times the indicator of its descendants including C: this follows by integrating one nonzero edge difference in the rooted tree. Write |C|=p^j. In the element set of P these descendants are the disjoint union, over k=0,…,h(C), of the fibers
`{g : p^k g is a generator of C}`.
To compute the coefficient against a linear character χ, sum its conjugate over these fibers and divide by p^n. At fixed k, the sum is zero if χ is nontrivial on P[p^k]. Otherwise it is |P[p^k]| times a Ramanujan sum at order p^j: lift one generator, lift all unit multiples using that element, and note that in this case the lifted value has order dividing p^j. A nonzero such sum is divisible by p^(j−1). Including the basis weight, every coefficient numerator is divisible by p^(h(C)+j).

There is no larger common divisibility for this basis vector. Choose χ taking a primitive p^j-th root on a generator of C, which is possible by extension of characters of finite abelian subgroups. The k=0 term is then −p^(j−1), and each k≥1 term is zero or divisible by p^j, since P[p^k] has at least p elements. This makes the numerator valuation exactly h(C)+j. The constant function is an honest character. Thus the annihilator exponent is determined by the minimum of h(C)+j over nontrivial C. For a generator written in cyclic coordinates, choose a nonzero coordinate of smallest p-valuation h(C): its coordinate order has logarithm at least e_min−h(C). Conversely a generator of a shortest direct factor has h=0 and j=e_min. The minimum is exactly e_min.

The formula gives the order and largest Smith factor, not the full invariant-factor list. As examples, C_p² has both index and exponent p, while C_(p³)×C_p has defect exponent p³ although the identity-supported obstruction gives only p. All statements concern the scalar character lattice, not the released projective interpolation or a global height comparison.
