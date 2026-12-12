# Exact near-saturation constants and a quartic tangent tetrahedron

[Littlewood's stability theorem](https://github.com/eliottcassidy2000/math/commit/b6a0c0a2176354a74618d3b1f35a9c956725576c) gives the sharp order of the opposite-pair mismatch at small quartic deficit. The sharp leading constant is **(9/2)^(1/3)** in the standard Walsh normalization. In fact the three mismatches have a joint limit shape: a scaled tetrahedron, not a box.

Use the same admissible bit bank, r common exterior sites, small-prime neutralization, and closure of the attainable Walsh coefficients of the change of log singular series. Keep the bank and its cutoff P fixed. Let r=2s>=4, R a set of r target bits, and choose either top saturation sign. Write a_p for the maximal absolute top coefficient at prime p, and delta for a budget on the deficit from the chosen saturation. The winning orientation product is rho=±1. For any split R=J disjoint-union K with |J|=|K|=s, take mismatch c_J−rho c_K. Then
\[
 \sup_{\text{deficit}\le\delta}|c_J-\rho c_K|
 \sim C_{r,s}\frac{\delta^\theta}{(\log(1/\delta))^{1-\theta}},
 \quad
 \theta=\frac{s-1}{r-1},\qquad
 C_{r,s}=\frac{2B(r-1)}{s-1}(2A)^{-\theta},
\]
where A=(r−1)!/2^r and B=(s−1)!/2^s.

## A sharp prime knapsack

For large p, a_p=(A+O(1/p))p^-r. Every nonzero local coefficient of degree s has absolute size (B+O(1/p))p^-s, uniformly over all legal local collision patterns. To see this, distinct original sites remain distinct at p>P. The occupied-class count is a constant minus the number of selected bits whose optional mark is hit; a bit with both options hit contributes only a constant. Thus the Walsh coefficient is 2^-s times an average of the s-th forward difference of log on arguments p+O(1), with the signs determined by the hit orientations. This yields the factorials and the uniform error.

A full winning top hit contributes zero mismatch. If the top hit is absent, the deficit is a_p and at most one of J,K can have a nonzero coefficient: together they would require r distinct hits on R. A losing full hit costs 2a_p and can give the sum of both magnitudes, with either sign by orienting the two halves. Therefore for every bad prime let u_p be 1 or 2 according to its deficit. Its mismatch is bounded by (B+o(1))u_p p^-s, and the total deficit cost is (A+o(1))sum_p u_p p^-r. The errors are uniform as delta goes to zero because every bad prime must then go to infinity.

Since the ratio p^(r-s) grows, the fractional knapsack fills the farthest tail first, with u_p=2. Explicitly for any T,
\[
 \sum_p u_pp^{-s}
 \le T^{r-s}\sum_p u_pp^{-r}
       +2\sum_{p>T}(p^{-s}-T^{r-s}p^{-r}).
\]
Choose T with 2A sum_(p>T) p^-r asymptotic to delta; the relative jump at a prime is o(1) by the prime number theorem. The two T^{r-s} terms cancel to leading order. Conversely make every p<=T win, and every p>T lose its top hit in the orientation maximizing the signed mismatch; this is attained in closure by finite CRT and uniformly summable tails. Choose T so the actual cost 2sum_(p>T)a_p does not exceed delta. Prime tail asymptotics give delta ~ 2A T^(1-r)/((r−1)log T) and mismatch ~ 2B T^(1-s)/((s−1)log T), proving the constant. For (r,s)=(4,2), this is (9/2)^(1/3).

## Joint quartic limit shape

At *positive* quartic saturation, let
\[
 M=-(c_{12}+c_{34},\ c_{13}+c_{24},\ c_{14}+c_{23}),\quad
 \mathcal T=\operatorname{conv}\{(+,+,+),(+,−,−),(−,+,−),(−,−,+)\},
\]
with each sign viewed as ±1. The sets of such three-vectors under deficit <=delta, after division by C_(4,2) delta^(1/3)/(log(1/delta))^(2/3), converge in Hausdorff distance to \(\mathcal T\).

For a losing full hit the orientation product is +1, so its vector is exactly 2b_p times one of these four vertices. For a missing top hit with exactly three target bits effectively hit, the three triangle pair products have product +1, and all three pair magnitudes agree at that prime, so its vector is (B+o(1))p^-2 times a vertex. Two target hits give a signed axis vector, which is the midpoint of two tetrahedron vertices, and fewer give zero. The local bound as a scaled convex set follows, and summing with the same knapsack gives the outer bound. For any barycentric weights, put all far-tail primes into losing full hits, assigning their four orientations in those proportions: each b_p is o(total far-tail weight), so a greedy allocation gives the prescribed proportions up to o(1). The cost does not depend on the chosen losing orientation. This attains the entire tetrahedron in the limit. The claims are about arithmetic interaction weights, not observed prime blocks.
