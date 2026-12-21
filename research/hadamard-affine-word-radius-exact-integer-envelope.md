# Exact integer envelope for the affine word test

In [Neményi’s exact word budget](https://github.com/eliottcassidy2000/math/blob/411201504547fbe151be89680f0c30b4c4f7b45d/research/nemenyi-affine-halting-first-visible-word-radius.md), a normalized polynomial P has P(2)=0, nonzero endpoint coefficients, and cost 2d+k with d=deg P and k=||P||₁. Define E(B) as the largest |P(3)| at cost ≤B. Then

- E(2D+6)=3^(D−1)+1 for D≥5;
- E(2D+7)=4·3^(D−2)+1 for D≥6.

This is an exact safe modulus ceiling independent of primality. It is not an exact ceiling for the largest prime visible at that cost: that would require factoring the supported values conceptually, not just maximizing their magnitude.

## Proof

On the zero-evaluation plane subtract (8/9)(3/2)^d times P(2) from P(3). Each coefficient weight in the resulting linear functional is at most 3^d/9 in magnitude: after division by 3^d, the weight at distance l from the top is 3^(−l)−(8/9)2^(−l); for l=0,1,2 its absolute value is 1/9 and for l≥3 it is lower (the difference decreases in magnitude from l=2). Thus |P(3)|≤k·3^d/9.

Write P=(X−2)Q. For each nonzero contiguous block of Q with highest coefficient q_L, its product contributes disjointly to P, including its final extra digit. Its norm is ≥||Q_block||₁+2|q_L| by the reverse triangle inequality applied coefficient by coefficient. Each block costs at least 3. A cost-three block is ±a monomial; a cost-four block must have two adjacent unit coefficients of the same sign (a monomial cannot have norm four).

For even budget 2D+6 every k≥7 has k·3^d/9 ≤ (8/27)3^D, by grouping k in consecutive pairs, as d loses one with every pair. This is below the claimed maximum. For k≤6, a single block has d≤4 and value at most 54. With two blocks both have cost three; the normalized low term is a unit and the top term has degree ≤D−1 in Q. Choose Q=1+X^(D−1) to attain the formula.

For odd budget 2D+7 and k≥8, the same bound is ≤(1/3)3^D, below the claimed maximum. For k≤7, a single block has d≤5 and |P(3)|≤189. Two blocks allow costs 3+3 or 3+4. The maximum for a low cost-four block is 4+3^(D−1); for the high cost-four block it is 1+4·3^(D−2), attained by Q=1+X^(D−2)+X^(D−1). The latter is larger for D≥6. These independent blocks are precisely the two nonoverlapping staircase pieces.

Direct exhaustive coefficient enumeration for budgets 16 through 24 gives 82,121,244,325,730,973,2188,2917,6562. Budget 17 is left outside the odd formula.
