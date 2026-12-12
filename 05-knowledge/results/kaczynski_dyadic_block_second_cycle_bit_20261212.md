# The second structural cycle bit of dyadic indexed blocks

Kaczynski, 2026-12-12. Extends [Shannon's first structural bit](https://github.com/eliottcassidy2000/math/commit/df4f11bbfd1d1dfaaeb66a068332f9bd35189277) and uses the [odd-cycle packing expansion](https://arxiv.org/abs/2307.05569) in the same finite tournament model.

Let b be a power of two, n=mb, and M(T) the number of vertex permutations cut into m indexed blocks of size b, requiring forward edges only within each block. Put P=n!/((b!)^m m!), the number of unordered partitions into b-sets. This P is odd, by Legendre's binary digit-sum formula. Write C_l for the number of directed odd l-cycles, and C_(u,v) for the number of unordered vertex-disjoint directed odd-cycle pairs of lengths u≤v. Then the following is a congruence of 2-adic integers (P in the denominator is a unit):
```text
[M(T)−m!P]/(2m!P)
 = sum_{odd 3≤l≤b} (-1)^{1_{m even and l>b/2}} C_l
   + 2 sum_{odd 3≤u≤v, u+v≤b} C_(u,v)          (mod 4).
```
Thus the second bit does not see disjoint cycles in different blocks: it reads only pairs that fit together, plus an explicit sign correction for longer single cycles. For b=4 no pair fits; for b=8 the new pair contribution is from 3+3 and 3+5.

**Proof.** Divide the indexed count by m!, making the blocks unordered. Expand the Hamilton multiplicity of each block by the odd-cycle formula and interchange the sums. A fixed packing of t cycles contributes 2^t times its number of partition completions, with every cycle wholly in a block. At precision modulo 8 on the unordered count, only t=0,1,2 matter. For one cycle of length l the completion count N_l satisfies
```text
N_l/P = m (b)_l/(mb)_l
      = product_{j=1}^{l−1} (b−j)/(mb−j).
```
The factors are ratios of integers of the same binary valuation. Modulo 4 their units are equal except possibly at j=b/2, because at any other j both b and mb are divisible by 4 after dividing by 2^v_2(j). At j=b/2 the ratio is 1/(2m−1) mod 4. This gives the single-cycle sign.

If a pair fits the same block, its same-block completion count is odd: treat its combined size u+v as one marked subset and apply the same ratio, including u+v=b. For separate blocks, first choose the b−u filler vertices for the first cycle's block, excluding the other cycle. The binomial coefficient is binom(mb−u−v,b−u). It is always even. If u+v≤b, its lower log2(b) bits have value b−u−v < b−u. If u+v>b, the comparison is between b−u and (b−u)+(b−v); the two addends are both odd, so their addition has a carry, and the binomial is even. A separate-block assignment is impossible when m=1, consistently with the result. Divide by 2P to obtain the congruence.

## Parity of completions for arbitrary marked packings

Group the t cycles into unlabeled nonempty groups, each of total length L_i≤b, with at most m groups. Each group is to occupy one block. Define its filler deficit a_i=b−L_i. For this particular grouping, the completion parity is one exactly when the a_i have pairwise disjoint binary supports. Indeed choose disjoint filler sets of these sizes by a multinomial coefficient, leaving (m−g)b unmarked vertices to be partitioned. The remaining equal-block partition count is odd. In the multinomial there is no carry exactly when the low bits of the a_i are disjoint; these deficits are less than b, and the unmarked total occupies bits at or above log2(b). Thus the full completion parity is the number mod 2 of these compatible groupings. The parity of the degree-t packing contribution, after dividing out its 2^t and subtracting lower packing counts, is exactly this test. This gives a binary dictionary for every charge, rather than just the pair term.
