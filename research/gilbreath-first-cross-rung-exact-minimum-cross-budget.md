# First balanced cross rung: the exact optimum using the fewest cross reads

[Euler's distributed stars](https://github.com/eliottcassidy2000/math/blob/3a95fa6fc7ee2b9811b44e56bd8293c73d878a89/research/gilbreath-pair-xor-first-cross-rung-distributed-stars.md) improve the [first-jump bracket](https://github.com/eliottcassidy2000/math/blob/1ef7e14769d04dc2e81ca3121b6b1abf741d2e53/research/gilbreath-balanced-pair-xor-complete-low-band-and-cross-edge-jump.md) at cut demand 2s−1 for two equal even shores of size s≥4. They omit a whole clique on the star centers. Allowing an arbitrary deletion graph on the centers gives a sharper result and the complete optimum **among banks using the minimum number s of cross reads**.

For r centers, the maximal internal saving is
```
M_r = min( binom(r,2), s/2−r ),     1≤r≤s/2.
```
The conditional exact minimum bank size is s²−max_r M_r. This is also an unconditional **upper bound** on the unrestricted optimum. If R is the largest integer with R(R+1)≤s, only R and R+1 need to be tried (when eligible). The saving is max(binom(R,2), s/2−R−1). It is of size s/2−O(√s), and improves over Euler's whole-clique choice at some sizes: at s=10 the upper bound is 98 instead of 99, at s=18 it is 319 instead of 321.

## Every minimum-cross bank has the same kind of marked structure

The mixed two-vertex cuts already force the following.

1. There cannot be a cross-isolated vertex on each shore: their cut has size at most 2s−2. Thus there must be at least s cross reads. At equality, swap shores if needed so every vertex in B has cross degree one. If A also has no cross-isolated vertex the cross graph is a perfect matching, and a mixed cut on a matched pair crosses no cross edge, which fails. Hence A has a noncenter.
2. Use the mixed cut of a fixed noncenter a and each b in B. It crosses just one cross edge, so both must have full internal degree. Therefore B is internally complete and any omitted edges within A are among the r centers. Let u_i be omission degrees there, and c_i the star sizes.
3. For a center and one of its own leaves, the cross cut has c_i−1 edges. With the internal cut size 2s−2−u_i, this forces c_i≥u_i+2. Consequently r≤s/2, and the deletion graph with M edges must satisfy 2M≤s−2r and M≤binom(r,2).

Conversely choose any r-vertex omission graph satisfying those edge-count constraints and any star sizes c_i≥u_i+2 summing to s. Take the whole clique on B and all edges of A except the prescribed deletions. Then all relevant cuts pass.

For mixed singleton/cosingleton splits it suffices to check a singleton on A by global complementation. For a noncenter, the two cross costs are 1 and s−1. For a center, the mixed-singleton costs are c_i−1 or c_i+1. The opposite orientation needs at most the bound u_i+1 and crosses at least s−c_i−1 if r≥2: indeed s−c_i≥Σ_(j≠i)u_j+2(r−1)≥u_i+2 because every omitted edge incident to i also contributes to another u_j. If r=1, u_i=0, c_i=s, and the opposite cross orientation gives exactly one.

If either shore splits with smaller size at least three, its complete-clique cut would contribute at least 3(s−3), and the other at least s−1. At most M≤s/2−1 internal deletions can reduce their sum. For s≥6 the result remains at least 2s−1; for s=4 such a larger odd split does not exist. This completes the sufficiency, including all nonclique deletion graphs.

Choose any M_r edges of K_r as omissions and distribute the remaining star sizes; the two capacities prove exactness.

## Distinct archive comparisons

- [Harary's simple-probe archive](https://github.com/eliottcassidy2000/math/commit/9eada52cd193860630b4f183ba9a9bfd002965d0) also translates fault correction into edge budgets. The different cut family here forces specific star centers before counting allowable deletions.
- [Fixed square-sum stars](https://github.com/eliottcassidy2000/math/commit/7ea176bed8f0e102ab204816cfbf1f5ab4195f0a) distinguish feasible wheel ports from stars in the actual integer graph. Here every feasible allocation does give a literal simple bank, by the larger-cut check.
- [Egyptian and Bernoulli CRT charges](https://github.com/eliottcassidy2000/math/commit/a67c6e7a3ef4cdda78cfb1a039c38a434bc6bdf4) budget the same carrier by different local signed contributions. Here the two competing capacities are degree expenditure and the finite clique on centers.

This is a constrained graph read theorem, not a prime-run statement. The remaining first-rung optimization asks if a bank with more than s cross reads can beat this exact minimum-cross cost.
