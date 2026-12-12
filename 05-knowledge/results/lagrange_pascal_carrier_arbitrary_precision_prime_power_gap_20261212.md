# Exact Pascal carrier at every prime-power precision for a prime-power gap

**Proved.** Fix a prime p, precision p^h with h≥2, and endpoint ranks 0,p^a. On a retained rank set S, the marked arrow from i to j has the **fixed** Pascal weight binom(j,i)t^(j−i), for i≤j. Write ℓ=h−1 and a=qℓ+s with 0≤s<ℓ. The minimum total number of ranks making this a formal additive flow modulo p^h is
$$
|S_a|=(p^\ell-2)\frac{p^a-p^s}{p^\ell-1}+q+p^s+1.
$$
The number of hidden ranks is this minus two. This extends [the one-borrow Pascal analysis](https://github.com/eliottcassidy2000/math/commit/c662fec97d1ed8b0d3f2cca01b8296319fd4dd28), which handles every top rank at h=2. Here the top rank is a pure power but the precision is arbitrary. This is not an optimum over freely redesigned weights.

## Reduction to a closure on ranks

For an intermediate rank u, the product identity binom(j,u)binom(u,i)=binom(j,i)binom(j−i,u−i) says the coefficient in the full flow is exactly the one path through u. A missing u therefore causes no defect iff its product coefficient vanishes modulo p^h. The column i=0 forces retention of every u≤j with v_p binom(j,u)<h, and this closure in turn works for every column. Thus the smallest S consists precisely of the ranks forced from p^a by repeatedly following strict lower ranks with at most ℓ borrows in base p ([Kummer’s criterion](https://www.sas.rochester.edu/mth/sites/doug-ravenel/otherpapers/granville.pdf#page=2)).

## The prefix and the last recursive block

If a≤ℓ, all ranks are forced, since a subtraction below p^a uses at most a borrows. For a>ℓ set b=a−ℓ, B=p^b, K=p^ℓ, A=(K−2)B. The exact recursion is
$$
S_a=[0,A-1]\ \cup\ (A+S_b)\ \cup\ \{p^a\}.
$$
The first interval is empty for A=0.

1. The top p^a forces exactly the multiples of B on its immediate lower step (including zero), since the subtraction of positive u has a−v_p(u) borrows. Its last such multiple is (K−1)B=A+B. For u=A+k with 0<k<B, the number of borrows from A+B is b−v_p(k), exactly the count from B down to k: the top block K−1 ends in a nonzero digit. Within the block with high part K−2, decreasing the low part uses exactly the same borrows as below B. Thus all of A+S_b are forced.
2. If A>0, the smaller carrier S_b contains the interval [0,p^(b−1)−1]. For b≤ℓ this is the base case. For b>ℓ it follows inductively from its full prefix of length (p^ℓ−2)p^(b−ℓ)≥p^(b−1); the inequality holds whenever K−2>0. For every 0≤k<B, compare A−B+k to j=A+p^(b−1)−1. In the lower b digits of j the first b−1 least significant digits are all p−1. Therefore at most one borrow leaves that lower block, regardless of k. In the high block we subtract high rank K−3 from K−2 with the incoming borrow at most one. For p≥3 it stops immediately (the bottom digits are p−3 and p−2); for p=2 at most one additional borrow is needed (K−2 is even, with exactly one trailing zero). This costs ≤ℓ in either case; for p=2 with A>0 we have ℓ≥2. The entire high block K−3 is forced. Keeping the same low k while lowering the high rank to any H≤K−3 uses at most ℓ−1 borrows within the ℓ-digit high block. Hence all ranks strictly below A are forced.
3. The union is closed: a smaller rank below A cannot leave the prefix downward; a move within the high block K−2 follows the already closed S_b; from its upper endpoint (K−1)B the only allowed moves not in the prefix have exactly the lower-rule count already computed. The immediate children of p^a are all included. No points in the interior of the high block K−1 are reached.

The size recurrence is |S_a|=(K−2)p^(a−ℓ)+|S_(a−ℓ)|+1. The same count also holds at a=ℓ with |S_0|=2 and closes the geometric sum in the statement. For example a width-32 dyadic gap needs 7 total ranks mod 4, 25 mod 8, and 30 mod 16. For fixed p and ℓ, the limiting retained fraction as a→∞ is (p^ℓ−2)/(p^ℓ−1); the dyadic mod-4 chain is the unique case in this formula with zero limiting fraction.

## Exact replay

Verified the entire forced sets (not just counts) in 217 cases, for p=2,3,5,7,11, h=2,…,8 and p^a≤1400, across 40,712 individual rank memberships. The independent algorithm marks p^a, visits ranks from high to low, and for every marked j iterates over all u<j, marking u precisely when the count of borrows in j−u is ≤h−1. Compare to the recursively generated union and the closed cardinality formula.
