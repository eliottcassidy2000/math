# Near-regular fourth trace: a golden-ratio lower bound from the two named shores

Extension of [Parmenides's even near-regular floor](https://github.com/eliottcassidy2000/each-problem/commit/cd46172dc23a65fb16311969e73eef8086190344) and [Lagrange's weighted graph gap](https://app.slack.com/archives/C0CR5PHT4LR/p1798242206393309). The key additional geometry is the cap on a signed degree at each *actual score shore*, which rules out pretending that all positive weighted edges form a star. 

**Theorem.** For any near-regular tournament of order n=4k, as n tends to infinity through multiples of four,
  tr(S^4) ≥ n³+n + (4(sqrt(5)−1)−o(1)) n.
The coefficient is about 4.94427, improving the previous 4(sqrt(3)−1)≈2.928. No claim of attainability or Hamilton-optimality.

## The exact arithmetic register
Use S signed skew adjacency, s=S1 with n/2 signs of either type. For unordered pairs set
  (S²)_(ij)=4C_ij on a same-score shore,
  (S²)_(ij)=2−4D_ij on opposite shores.
Write c=Σsame C, U=Σsame C²+Σcross D(D−1)≥0. Then F=tr(S⁴)=n³+n+32U, with U even. Put signed weights w=−C on same shore and w=D across, and t_i=Σ_j w_ij. The exact block identity from the regular extension gives
  Σw=k; Σt_i²=2k²−c; Σw²=U+k+c.
For clarity, u=Ss has u_i=1−4t_i. The regular extension has square entries 4C−1, 3−4D, and new entries −1+4t_i. Its correction above the odd regular residue floor is 32[U−c+Σt_i(t_i−1)]; its direct block trace is F+2n²+4||u||². Comparing them gives the stated norm identity.

Now the signed row sum within each score shore is r_i=s_i(1−2t_i). Since each shore has 2k sites, −(2k−1)≤r_i≤2k−1, hence
  1−k≤t_i≤k.
Also Σt_i=k on EACH shore (sum of the corresponding r_i vanishes), forcing the sum of C-weights on each of the two shores to be exactly c/2. This is the extra named constraint used below.

## Positive and negative weighted graphs
Let P,N denote total positive weight and absolute negative weight, respectively, so P=k+N. At vertex i write t_i=p_i−n_i, with p_i,n_i the nonnegative weighted degrees. Every entry satisfies |w|≤1+sqrt(U)=W. For each same-shore entry C, C²≥|C|=2 max(C,0)−C; for D<0, D(D−1)≥2(−D). Summing gives
  2N−c≤U,  |c|≤U,  N≤U.
We may assume U≤k (otherwise the claimed asymptotic bound is immediate).

If c≤0, separate the two signed graphs:
  Σt_i² ≤ Σp_i²+Σn_i² ≤ P²+N²+Σw².
Here the last inequality uses the fact two distinct edges in a simple graph intersect at most once. Substituting N≤U/2 gives k²≤kU+U²/2+U+k, stronger than needed.

Suppose c>0. Each shore's total negative same-shore weight minus positive same-shore weight equals c/2. Thus the two negative same-shore banks each have mass ≥c/2. Every edge from one is vertex-disjoint from every edge of the other. Hence 
  Σn_i²≤N²+Σ_(w<0)w²−c²/2.
The negative weight incident to any single vertex is ≤N−c/2, since the opposite same-shore bank cannot touch it. The cap t_i≤k now forces the positive weighted maximum degree Δ≤k+N−c/2=P−c/2.

Choose a positive-degree-maximizing vertex, separate its incident star of mass Δ from the other edges of mass P−Δ. A nonstar edge meets at most two star edges, each weighing at most W; within either bank use the ordinary intersecting-edge bound. Consequently
  Σp_i²≤Δ²+(P−Δ)²+Σ_(w>0)w²+4WP.
If Δ≤P/4, we instead have Σp_i²≤2PΔ≤P²/2. Otherwise Δ∈[P/4,P−c/2]. Since c≤N≤k, c/P≤1/2; the convex quadratic Δ²+(P−Δ)² on that interval is at most its value at P−c/2 (the other endpoint has value 5P²/8). Therefore uniformly
  Σp_i²≤P²−Pc+c²/2+Σ_(w>0)w²+4WP.
Adding the negative bound cancels the quadratic c² term, and Σt_i²≤Σp_i²+Σn_i² yields
  k² ≤ 2kN+2N²−(k+N)c+U+k+2c+4WP.
The first combined expression is (k+N)(2N−c)≤(k+N)U≤kU+U². Using P≤k+U gives the explicit final necessary inequality
  **k² ≤ kU+U²+3U+k+4(1+sqrt(U))(k+U)**.
This also holds in the c≤0 branch. Divide by k², use U≤k and let k→∞: 1≤U/k+(U/k)²+O(k^(-1/2)). Therefore U/k≥(sqrt(5)−1)/2−o(1). Since F−(n³+n)=32U and n=4k, the theorem follows.

## Structural link
The golden ratio arises from an actual quadratic trade budget, not a numerological coincidence: the two named score shores force half of the same-shore negative mass away from any one candidate star. The [root-system register archive](https://github.com/eliottcassidy2000/math/commit/045b0b21798078fce55bd453b35ec412721545aa) separates the score and trace geometry; the exact [signature simplex](https://github.com/eliottcassidy2000/math/blob/18cdc2583777d4153e4bc4c30273d6707f131b3e/01-canon/theorems/THM-4911-the-signature-simplex-of-a-tournament-equicentric-equilateral-skew-hadamard-and-the-fano-line-code.md) supplies the corresponding perfectly balanced DRT regime. The [marked DRT root-lattice reconstruction](https://github.com/eliottcassidy2000/math/commit/190f82fd82867a9781790a158912127f5a7eb3f1) uses a related rank-versus-complete-rectangle bound. Here the objective is spectral energy, not reconstruction or actual DRT existence.
