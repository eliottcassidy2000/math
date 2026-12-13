# A complete saturation test for the fresh mixed fold charge

[Euler's sharp central-binomial estimate](https://github.com/eliottcassidy2000/abstract-structures/commit/4d7979552960612a68113352e79608a20d7f7a9b) gives an optimal universal bound. For specified step lengths one can decide exactly whether a given base point, or any base point at all, attains it. The test uses two sums at each central rank, not all subsets.

Normalize all steps positive (for a negative step reflect its difference by translating the base point and changing the overall sign). Write a>0 for the shortest step and v_1≤…≤v_n for the others, so n=k−1. Set M=binom(n−1,floor((n−1)/2)). For each central rank r with binom(n−1,r−1)=M, put
```
A_r = sum of the r smallest v_j,
B_r = sum of the r−1 largest v_j,
L_r(z) = length([0,a] ∩ [−z−A_r, −z−B_r]).
```
If the second interval is reversed its length is zero. Then
```
|Δ_a Δ_{v_1} … Δ_{v_n} |z|| ≤ 2((M−1)a + max_r L_r(z)).
```
In particular the original 2Ma bound is attained **iff** some central r has L_r(z)=a. Those base points are exactly the union of [−A_r,−B_r−a] over central ranks. For the given steps, saturation anywhere is therefore equivalent to A_r−B_r≥a at at least one central rank. If the steps and base are integers, any nonsaturating charge is at least 2 below the universal bound. For example with four marks of lengths (1,1,1,8), the central sums are 2 and 8. No base point can saturate the four-unit bound; this estimate gives at most two.

**Proof.** In Euler's integrated threshold test, at time t on the shortest step the upper set on the remaining marks is {S:z+t+sum_(j in S)v_j≥0}. The fraction of occupied sets at rank j is nondecreasing with j as a random maximal chain sees a threshold. The signed rank sum is a convex combination of signed alternating binomial tails. For either fixed sign there is at most one central rank achieving the corresponding signed extreme: when there are two central ranks, they are adjacent and have opposite signs. Equality of the signed rank sum with that extreme forces all the weight onto that rank, hence the upper set is exactly the full rank threshold (all subsets at ranks r and above, none below). That occurs precisely on the interval from −z−A_r to −z−B_r, up to endpoints. Outside it, the signed rank sum is an integer at most M−1. Integrating separately for the two possible signs proves the quantitative inequality and equality statement.

Direct alternating subset sums verified the inequality and its equality iff test in 6,000 finite step/base cases with k=2,…,7, of which 885 attained equality. This characterizes a fresh charge at one fold only; the inherited terms and chronological correlations still have to be controlled on consecutive prime triangles.
