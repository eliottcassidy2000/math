# Six-symbol signed receiver: exact asymptotic 29/50 efficiency and a forced 100-read resonance

Continue the [four-symbol exact period](hadamard-four-symbol-signed-subset-query-sharp-noise-budget-20261223.md) and [five-symbol pair-only exact period](hadamard-five-symbol-signed-subset-receiver-exact-period-20261223.md). The sixth symbol changes the efficiency and the roles of cuts. Reads are repeated scalar subset sums of six signed masses of known total. Up to complements the 31 read directions are six singletons, fifteen pairs, ten triple partitions.

**Theorem.** For any bank of m reads, its minimum distance D satisfies
 D <= (29/50)m − (9/50)S,
where S is the number of singleton reads. Efficiency 29/50 is attained by the integer bank of 100 reads: every pair twice and every triple partition seven times. Furthermore an integer bank attains D=(29/50)m iff it is a positive integer multiple of this exact uniform 100-read bank. Thus the fractional fifty-read optimum cannot be attained integrally; the first exact equality is D=58,m=100. Arbitrary D has lower cost ceil(50D/29), and the constructive upper bound 100 ceil(D/58), i.e. exact asymptotic efficiency. This does NOT claim a complete finite-residue table for every D.

## 1. Two signed obstructions give the optimal fractional bound

Consider uniformly permuted directions of two types: A=(1,−1,0,0,0,0), I=(2,2,−1,−1,−1,−1). The probabilities that a given read of sizes 1,2,3 differs are
 A: 1/3, 8/15, 3/5;
 I: 1, 1, 2/5.
For I, a triple cut vanishes exactly when it separates the two +2 positions, whereas all one/pair cuts are nonzero. For A, separation of its two positions is the only condition.
Mix A and I with probabilities 9/10 and 1/10. Every pair and triple read then has expected contribution 29/50, and every singleton 2/5. The minimum distance is at most this mixed expected distance, yielding the bound. This uses actual signed directions, not just pairwise separation counting.

## 2. Attainment for ALL signed directions

On the five-dimensional real or rational difference space (six masses sum zero), identify each subset read with its 0/1 incidence row in coordinates 1,...,5 after eliminating coordinate6 (use the representative not containing coordinate6). There are 31 nonzero rows. For any nonzero difference vector, its set of vanishing rows spans a subspace of rank at most4. Extend that subspace using remaining read rows to rank4; hence a vector on the perpendicular line of a rank4 tuple of rows has at least all previous zero queries. Consequently checking all such one-dimensional directions suffices for the minimum of ANY nonnegative repeated bank. They are given by signed 4-square minors, then extend with last coordinate minus the sum. Divide by gcd and canonicalize under permutation and sign reversal for a symmetric bank.

Exactly nine primitive orbits occur on this rank4 enumeration (31 choose4=31,465 tuples, ignoring dependent ones). Here is the full direction table, with counts of nonvanishing one-, two-, and three-cut partitions:
[{"w":[-1,0,0,0,0,1],"cnt":[2,8,6],"total":[6,15,10]},{"w":[-1,-1,0,0,1,1],"cnt":[4,10,6],"total":[6,15,10]},{"w":[-1,-1,-1,0,1,2],"cnt":[5,12,7],"total":[6,15,10]},{"w":[-1,-1,-1,-1,1,3],"cnt":[6,11,10],"total":[6,15,10]},{"w":[-1,-1,-1,1,1,1],"cnt":[6,6,10],"total":[6,15,10]},{"w":[-2,-1,-1,1,1,2],"cnt":[6,10,9],"total":[6,15,10]},{"w":[-2,-2,-1,1,1,3],"cnt":[6,13,8],"total":[6,15,10]},{"w":[-2,-1,-1,-1,2,3],"cnt":[6,14,7],"total":[6,15,10]},{"w":[-1,-1,-1,-1,2,2],"cnt":[6,15,4],"total":[6,15,10]}]
All entries computed by exact integer cofactors and subset-sums. With pair multiplicity2 and triple multiplicity7, each row gives distance >=58; types A and I both give exact58. Thus the 100-read bank is optimal, even for rational/real signed masses. Every essential direction is an integer vector, so the same bound applies for signed integer masses of known total. No numerical LP extrapolation is used.

## 3. Rigidity of equality and the half-package obstruction

Equality forces S=0, and every labeled instance of both direction orbits must attain the same minimum D (the average is equal to the minimum with strictly positive weights for all these directions). Since D integer, m=50t and D=29t, t positive integer. If P,T are total pair/triple multiplicities, averaging the A and I rows imposes P=15t,T=35t.

Let s_ij be the total triple multiplicity separating symbols i,j. For direction I with its +2 positions at i,j, the distance is P+T−s_ij, hence s_ij=21t for every pair. Direction A then forces the pair-query cut distance to be 8t for every pair. If p_ij denotes pair read multiplicity and d_i=sum_j p_ij, this means d_i+d_j−2p_ij=8t. Sum over j≠i and use sum d_i=30t to get 2d_i+30t=40t, hence d_i=5t and all p_ij=t.

For each of the ten triple partitions choose a sign vector v_T∈{±1}^6, three of each sign. The weighted Gram sum Σ w_T v_T v_T^T is determined by the pair separation counts: diagonal 35t, offdiagonal 35t−42t=−7t. The ten rank-one matrices are linearly independent: under Frobenius inner product each squared norm is36 and cross inner products are4, because two different balanced partitions have scalar product ±2. Their Gram is 32I+4J, positive definite. The unique solution to the specified weighted Gram is therefore uniform w_T=7t/2 (the uniform solution has exactly those diagonal and offdiagonal entries). It is integral iff t is EVEN. Conversely even t gives exactly copies of the exhibited package.

Thus the fifty-read fractional optimum would require half a read on every balanced triple partition. The obstruction is rank-one independence in the ten-partition tetrahedral extension, not an adversarial search failure. Equality only at multiples of 100. In particular D=29 cannot be reached with 50 reads.

## Connections

- [Four-symbol seven cuts](hadamard-four-symbol-signed-subset-query-sharp-noise-budget-20261223.md) and [five-symbol pair-only periodic bound](hadamard-five-symbol-signed-subset-receiver-exact-period-20261223.md): the first new optimal fraction comes at six. In five symbols the ten pair cuts suffice; in six symbols the complementary hexad triple partitions carry indispensable independent reads.
- [Binary 64-tiling weighted gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/64-tiling-sudoku-shadow-weighted-gluing.md), [Fano named projection gluing](https://github.com/eliottcassidy2000/abstract-structures/commit/ebe586b1673e91fb3c247b83e354f51267a9dfc3), [rank-seven association spectrum](hadamard-five-modular-shell-rank-seven-association-eigenmatrix-20261223.md): the Gram of the ten sign cuts is a full, exact joint register and forces a divisibility obstruction much like a spectral frame read.
- [Root positivity arity](hadamard-pairwise-forest-arbitrary-alphabet-root-positivity-mixture-20261223.md): on sharp forests independent zero-total unary registers make these per-symbol receiver costs additive for the subset-scalar oracle, distinct from the full-table oracle.

This is ordinary finite linear mathematics, not an unrestricted complexity or cryptographic claim.
