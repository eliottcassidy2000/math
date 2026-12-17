# Four affine mirror pairs: exact Pascal report law and sharp maxima

This extends the [two-pair forward law](https://github.com/eliottcassidy2000/abstract-structures/blob/54b5f2f35b01184c4487f25f9202129d40626f99/concepts/exact-vs-noisy-traces/gilbreath-two-reflected-defects-and-chowla-dual-parity-components.md) and complements the [affine sparse-mask lower bounds](https://github.com/eliottcassidy2000/abstract-structures/blob/4030be9431905710638708abfac7a3783d7c0eea/abstract-concepts/gilbreath-affine-mirror-walls-and-circuit-code-budget.md). We optimize the *upper* report cost for four mirror pairs whose eight addresses form an affine 3-flat, including the case where the original strip endpoints agree.

For width 2^m write the reflected discrepancy mask as an affine flat A=x+V in F₂^m, where dim V=3 and the all-one vector belongs to V. Write a generator matrix whose first row is all ones. Its columns therefore have four possible types c=(1,i,j), with i,j binary. For each type let n_(c,b) count columns whose required right-hand side is b, where the right-hand side at position h is 1+x_h. Put B_(c,b)=2^n_(c,b)−1 and U_c=B_(c,0)+B_(c,1).

At a depth address S, Lucas's rule says the report equals the parity of the points of A that are 1 at every selected coordinate in S. The solution set for the 3 unknown coefficients is empty or has power-of-two size. Thus an odd count requires both consistency and rank 3. Any three different column types are a basis; all four types have exactly one relation, their sum being zero. Consequently the number of reports is
```
W = sum_(three types I) product_(c in I) U_c
  + sum_(b_1 xor b_2 xor b_3 xor b_4 = 0) product_c B_(c,b_c).
```
Every profile with at least three occupied types is realizable by choosing the indicated columns and x. The same projection argument at any affine dimension counts spanning consistent selections, but the formulas below use the four-type rank-three relation.

## No endpoint restriction

Let s_c=n_(c,0)+n_(c,1). Since U_c≤2^s_c−1, and the quartic parity sum is at most the product of the U_c, a monochromatic profile with compatible right-hand sides maximizes W at fixed sizes. The remaining expression counts 2^m times the probability that at least three of four independent random subsets of the type blocks are nonempty. Holding two other blocks fixed, balancing a pair preserves the probability that both in the pair are empty, and increases the probability that both are nonempty. This increases the at-least-three probability (condition on how many of the two fixed blocks are nonempty). Thus the maximum uses four block sizes differing by at most one, allowing a zero size at m=3.

## Endpoints agree

Now neither the all-one nor the all-zero address lies in A, so the full column constraint is inconsistent. For m≥4 the exact maximum is
```
2^(m−1) − 2^t1 − 2^t2 − 2^t3 + 2,
```
where the t_i sum to m−1 and differ by at most one. It is attained with one singleton block and three balanced blocks, all monochromatic, with the four right-hand sides of odd parity.

To prove optimality, first suppose some type block of size s is mixed. Let V,W,Z denote 2^(size)−1 for the other blocks. The mixed block has U≤2^(s−1) and max(B_0,B_1)≤2^(s−1)−1. Bound the three other blocks by their monochromatic weights. The cubic plus compatible quartic contribution is therefore at most L(VWZ+VW+VZ+WZ) where L=2^(s−1). Instead, turn the mixed block into one incompatible monochromatic singleton, and move its other s−1 positions into, say, the V block. Then V'=LV+L−1, and the new cubic count with no quartic is greater than or equal to that bound: the difference is (L−1)(W+Z). A missing type can be taken as V if needed; the resulting four blocks are occupied. Next suppose all blocks were monochromatic. Inconsistency requires all four occupied and odd right-hand-side parity. If the smallest size exceeds one, move positions from it to the second-smallest until it becomes one. At fixed combined size, this increases U_1+U_2 and decreases U_1 U_2 by the same amount. The cubic objective changes by that increase times U_3 U_4−U_3−U_4, nonnegative since both other U's are at least 3. In either case we may end at a singleton. Its cubic objective is 2^(m−1)−sum 2^t_i+2, optimized by balancing the remaining sizes.

At width 256 these two sharp maxima are **189** and **114**, respectively. The exact minimum at that width within this affine class is **14**, with or without agreement of endpoints. For example, take three occupied types of sizes 1,1,6, with the size-six type split 3:3. This minimum is a finite enumeration, not a claimed formula at all widths.

Replay: compared the formula with direct XOR for every complement-invariant affine 3-flat at address dimensions 3 through 7 (1, 14, 140, 1240, 10416 flats). An independent census of all eight-count profiles with at least three occupied types, m=3 through 12 (115775 profiles), checked the two upper formulas and the width-256 minimum. These statements apply to binary strips with specified defect geometry, not to when the integer prime wall has a binary seam.
