# Exact Zeckendorf addresses for Ferrers minors and the dyadic sandwich wheel

This builds on the [named divisor board](https://github.com/eliottcassidy2000/math/blob/bed016da9dab709e02aa0f1d4858beb520e764ca/research/cubic-floor-divisor-polarity-weighted-smith.md), the [archived Zeckendorf–Ferrers stripe convention](https://github.com/eliottcassidy2000/math/blob/8038a74e4e85f31fdb57dfd71ae78df2f31290d7/05-knowledge/results/ferrers_zeckendorf_stripe_lanes_20261203/README.md), and the [2,4,6,8 sandwich marks](https://github.com/eliottcassidy2000/math/blob/8038a74e4e85f31fdb57dfd71ae78df2f31290d7/05-knowledge/results/twin_sandwich_2468_tetrahedral_gate_20261209.md). We use ordinary nonconsecutive indices starting at F₂=1, not the archive's alternative colored seed units. The addresses below encode actual row and column selections, not just an equality of counts.

## 1. A Fibonacci address for each nonzero minor

For a prime power p^e and positive a,b, group equal rows and columns of [p^e divides x^a y^b], retaining one of each distinct profile and keeping both zero and unit residues. With row valuation i, the first live column valuation is max(0,ceil((e−ai)/b)). If a≤b this list cannot skip a threshold; if a≥b each step strictly falls until reaching zero. Thus the compressed size on either side is N=1+ceil(e/max(a,b)). Ordering the rows in decreasing valuation and columns in increasing valuation identifies this Ferrers staircase with T_(i,j)=[i≤j] of size N.

For a k-minor with row and column selections r₁<⋯<r_k, c₁<⋯<c_k, its determinant is 1 precisely when
    r₁≤c₁<r₂≤c₂<⋯<r_k≤c_k,
and otherwise is zero. Indeed each column is an initial segment in the selected rows, and k such vectors are independent exactly when the successive segment sizes are 1,2,…,k. Shift the interleaving to the 2k strictly increasing positions
    r₁,c₁+1,r₂+1,c₂+2,…,r_k+k−1,c_k+k   in [1,N+k].
Take its complement u₁<⋯<u_(N−k), and stretch it to v_j=u_j+j−1. These are nonadjacent positions in [1,2N−1]. Conversely compress by subtracting j−1, complement, then undo the displayed offsets. This is a bijection, and the address ∑ F_(v_j+1) records both lists without loss. The number of marks is exactly N−k. For fixed k there are binom(N+k,2k) minors with determinant 1; across all k there are F_(2N+1), the number of binary strings in 2N−1 places with no adjacent ones. The numerical addresses are precisely 0 through F_(2N+1)−1, by the ordinary Fibonacci interval induction.

For N=3, addresses 2,4,8 give:
    address   selected rows   selected columns   order
       2          1,3              2,3             2
       4           3                3              1
       8          1,2              1,2             2
So 2 and 8 have identical minor order but are different named cuts. This assertion applies to a single prime-power Ferrers factor; arbitrary minors of a tensor of such factors are not asserted to be Ferrers minors.

## 2. Restoring population weights is a different test

When each equal-row group is summed, its weight U_i is its actual number of residues; likewise V_j for columns. The grouped integer matrix is diag(U)·T·diag(V). Each live minor above has determinant ∏U_(r_i)∏V_(c_i). Hence the λ-adic valuation of its kth determinantal divisor is the minimum of these additive costs over the interlacing. It can be computed in O(Nk): scan j, maintaining the minimum C_k(j) of an open kth pair and A_k(j) of k closed pairs. Update
    C_k(j)=min(C_k(j−1), A_(k−1)(j−1)+v_λ(U_j)),
    A_k(j)=min(A_k(j−1), C_k(j)+v_λ(V_j)).
Initialize A₀=0 and other unavailable states at infinity. Differences of successive determinantal-divisor valuations are the Smith valuations. This is a weighted decoder, not a claim that the weighted board still has unit invariant factors.

For n=p³, a=b=2, the three groups before reversing the rows have weights p²(p−1), p(p−1), p on both axes. The three addresses above have weighted determinants p⁵(p−1)², p³(p−1), p⁵(p−1)³. Thus even reading only the determinant can fail to distinguish the order-two addresses at p=2. The full weighted Smith diagonal is (p²,p³(p−1)²,p³(p−1)²): divide by p², pivot at the last unit in the unreversed square matrix, and the residual two-by-two has entry gcd p(p−1)² and determinant of absolute value its square. At (a,b)=(3,2), the normalized two-by-two unreversed matrix is [[0,p−1],[p²−1,1]] after division by p³. This gives diagonal (p³,p³(p−1)(p²−1)). At p²qr with a,b≥2 all three factors stay at two steps even with weights; for the p² factor the diagonal is (p²,p²(p−1)²). These examples use all residues, not the separate proper-divisor truncations.

## 3. Fix the minor order and still prescribe any wheel residue

The Fibonacci addresses do more than produce many minor patterns. Fix any modulus Q≥2 (for a prime wheel take the product of its prescribed prime powers), and let π be the period of the Fibonacci pair modulo Q. It exists since (F_j,F_(j+1)) evolves by an invertible two-by-two matrix modulo Q. Choose L with F_(L+2)≥Q. Reserve L disjoint blocks of four digit positions, for the weights F₂,…,F_(L+1), padding by zero between blocks as needed. A block starting at position s permits 0100 or 0010. Those choices keep one mark and change the address by F_(s+1). By placing starts in their prescribed congruence classes modulo π, the L differences are exactly the wanted residues. The last block ends by some W≤L(π+4)+4. The options in all blocks have the same L marks. Every residue mod Q is realized by their summed differences: the Zeckendorf codes of the integers 0,…,Q−1 only use those L weights.

For any desired order k with
    L ≤ N−k ≤ L+ceil((2N−1−W)/2),
assuming 2N−1≥W, fill the remaining N−k−L marks in the suffix. There is no adjacency conflict with a block because its final bit is zero. This gives every residue of the address while keeping the **same minor order**. If at least one suffix mark is used, place the suffix marks starting at its right edge to obtain arbitrarily large selected addresses as N grows. The construction pays only O(log Q) switches, since F_(L+2) grows exponentially; the spacing uses the fixed period π. It is compatible with a fixed finite wheel, not a distribution theorem for unbounded prime sieves.

For the twin-sandwich forms x+2^j−1 and x+2^j+1, the [same-parity local criterion](https://github.com/eliottcassidy2000/math/commit/f91c6bc4d7758b6527116026ae60fbdc26bbed72) is essential. Mixed exponent parities already fill the mod-3 wheel. With one exponent parity, at any odd prime the offsets 2^j belong to one square coset, so the forbidden translations lie in two shifted copies of a set of size at most (p−1)/2. An even x handles 2. CRT and the block lemma therefore realize every admissible residue of any fixed wheel on *any minor order in the displayed interior range*. Keeping minor order does not impose an additional finite-wheel obstruction. It does not follow that any of these translations yield simultaneous primes.

In particular the mixed family of offsets 2,4,8 has no translation with all three prime sandwiches, even allowing the small prime exceptions. Mod 3 would force a flank equal to 3; the only nonnegative even attempts are x=0 or x=2, which contain 1 or 9 respectively. The same-parity pair 2,8 works at x=4, and adding 32 works at x=10, giving (11,13),(17,19),(41,43). So the exact obstruction lives at the named wheel layer, not in Fibonacci counting.

The minor codec was exhaustively checked on every live minor through size eight (2,583 minors), and the displayed prime witnesses were checked by trial division. No unbounded prime claim is made.
