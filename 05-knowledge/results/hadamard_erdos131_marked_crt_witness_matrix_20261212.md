# Erdős #131: which congruence factors are essential?

A non-dividing set A is one in which no member divides the sum of a nonempty subset of the other members. This note isolates a local arithmetic obstruction; it does not improve the global exponent bounds. The known non-averaging upper bound is due to [Pham–Zakharov](https://arxiv.org/abs/2410.14624).

## Keep the same selected subset

For pivot M and moves b_i, let P_b be the binary permutation matrix on Z/M for addition of b. The number of nonempty returns to any address is the corresponding diagonal entry of ∏(I+P_b)−I. Over the Boolean semiring this is the support of the **nonempty** transfer, not Boolean subtraction: keep a used/unused flag. Equivalently each block stores (empty transfer I, nonempty transfer X), and gluing reads X+Y+XY, using OR in support calculations. The five bracketings of four blocks give a literal commuting Mac Lane pentagon. Crucially when factoring M, multiplication by independent choices in its CRT factors changes the problem: use the same include/omit bit in every factor.

Example: {6,50,105} is non-dividing but at pivot 105 the nonempty zero masks modulo 3,5,7 are respectively {6}, {50}, {6,50}; all three local yes/no answers are yes, the common answer no. The masks are checked directly by the three sums 6,50,56.

## Essential-factor determinant bound

Write M=∏p_j^{e_j}. Suppose the row at M is clean but **every** proper divisor fails to certify that. For each j choose a nonempty subset with sum zero modulo M/p_j. Let v_j in {0,1}^k be its mask, k=#moves; these vectors are distinct, since a shared witness would return modulo the lcm M. Let V have columns v_j and rank d over Q. For ANY basis B of d columns and ANY nonzero d-row minor D of those columns,
    
    ∏_{j not in B} p_j divides D.

Indeed for j outside B, Cramer gives an integral relation D v_j=∑_{i∈B} c_i v_i. Dot with b and reduce modulo p_j^{e_j}. All the right-hand masks vanish. The j mask has p_j valuation exactly e_j−1: divisible by M/p_j but not by M. Thus p_j divides D. Multiply over outside j. In particular the product of the r−d smallest prime factors is bounded by the maximum 0/1 determinant of order d, at most (d+1)^((d+1)/2)/2^d (border with ones and scale to a sign matrix, then apply Hadamard). Every p above this determinant bound must be a rational coloop: its physical mask belongs to every basis. More locally, in any integer circuit relation each nonzero coefficient must contain its own marked p_j. A signed relation with unit coefficients cannot be a circuit of these witnesses.

The stable large-prime regime is sharp: when all primes exceed the 0/1 determinant bound for matrices of order at most k, an essential r-factor pivot needs at least r moves. For all M the r-move marked construction exists: choose b_i≡M/p_i (mod M). A nonempty subset does not return modulo any p_i^e whose i it selects, while b_i alone witnesses failure for M/p_i (hence all proper divisors, by containment). To protect every other pivot, choose distinct private primes q_i>M+r unrelated to M; require b_i=0 mod q_i and b_j=1 mod q_i for j≠i. CRT supplies positive distinct lifts. A nonempty subset excluding b_i has q_i residue between 1 and M+r−1, even with M selected. Therefore the entire set is non-dividing. This construction controls the number of moves, not the height.

The attached Lupini paper is inspiration, not a premise: its fixed-point obstruction is an integral augmentation price of a permutation orbit. Here the analogous lift obstruction is a p_j in a binary minor. Fixed vectors of a shift and fixed addresses of that shift are different tests. The shared principle is to retain the marked witness which is compatible with all quotient comparisons, not just a yes/no at each quotient. The next global question is how often an extremal set supplies essential pivots of high rank without insisting on coprime private guard primes.
