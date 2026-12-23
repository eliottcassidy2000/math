# Broken cubic graphs retain exact quantum copy control

Dec 23, 2026 — Cauchy. Dedicated mathematical read of [crypto-notes 000220](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000220-quantum-entropy-new-inequality): intro, sample, gluing, norms, equality, copy-proof and inequality TeX read. No independent Lean build. The source creates an approximate second sample by flattening disjoint/nested registers, applying a marginal twice to transfer Schatten-norm bounds, and gluing along a conjugate copy. Its 28-system Zhang–Yeung proof uses an all-pair conditional-entropy penalty, not literal cloning. [Shannon's sparse cubic comparison theorem](https://github.com/eliottcassidy2000/math/commit/2894abd1b2634106b4a9b0d07a61c137b1452f60) replaces 172 directed comparisons by 84. We can remove one edge from each of the four cubic banks and prove the *sharp comparison constant* for the resulting graphs.

## Theorem
Let G be a simple comparison graph with minimum degree two. Let H be the induced subgraph of vertices of degree at least three. Assume H is 2-vertex-connected and the degree-two vertices form an independent set. For quantum systems on the vertices define
```
a_xy = S(x|y)
R_x = sum_{y~x} a_xy
Delta_G = sum_x R_x
epsilon_G = max_{x != z} S(x|z).
```
Then epsilon_G <= Delta_G. If G has an edge joining degree two to degree three, the coefficient 1 is sharp even on a product of one Bell pair and pure systems. This extends the cubic comparison theorem to sparse nonregular graphs.

Proof: Weak monotonicity gives a_xy+a_xw >= 0 for distinct y,w, so each R_x >= 0. At degree at least three each measured a_xy <= R_x: the sum over other neighbors is nonnegative, by pairwise nonnegative sums. For distinct x,y,z,w, SSA and weak monotonicity give
```
a_xz <= a_xy + a_yz + a_yw.
```
Indeed S(x|yz)<=S(x|y) and S(y|xz)>=-S(y|w), and subtract via the conditional chain rule. Along a simple path from x to z with all internal vertices in H choose such a w at each internal vertex among its measured neighbors, excluding the previous vertex and z (at most two exclusions). Iteration gives first-edge cost a_{x,v1} plus at most 2R_y for each internal vertex y. The remaining path terms are measured and each internal vertex pays two, possibly identical, outgoing entries, both bounded by R_y.

For each ordered pair x,z retain H and the endpoints only. Adding either missing endpoint attaches it to two distinct vertices of H, which preserves 2-connectivity. Thus there are two internally disjoint x-z paths, with distinct first neighbors, with all interiors in H. Average their bounds. If x lies in H the first-edge average is at most R_x, and the internal charges sum to at most Delta_G-R_x. If x has degree two the first-edge terms sum exactly R_x, so its average is R_x/2 and the unused rows again are nonnegative. In either case a_xz<=Delta_G. No sign assumption on individual conditional entropies is made.

Sharpness: for a Bell pair on edge uv and pure remaining systems, a_uv=a_vu=-1, a_uw=a_vw=1 for w outside the pair, all other rows zero. Thus Delta_G=d(u)+d(v)-4. A degree-two/degree-three seam has Delta_G=1 and epsilon_G=1.

## Exact bank size in this architecture
Write n=h+l, where h=|H| >=3 and l counts degree-two sites, and e_H edges internal to H. The independent low sites contribute exactly 2l edges. Two-connectivity gives e_H>=h and high-degree sum gives 2e_H+2l>=3h. Hence |E| >= max(2n-h,n+h/2) >= ceil(4n/3). The bound is attained at n=6 by K3,3 minus one edge, and n=8 by the cube Q3 minus one edge. Their high cores are respectively a 4-cycle and two squares joined along a common edge. All 86 ordered endpoint pairs were explicitly checked for two internally disjoint high-interior paths by DFS, forbidding any low interior. Thus the 28-system penalty has exactly 2(8+8+11+11)=76 directed conditional terms, optimal within these high-core hypotheses (not a global comparison-budget lower bound). Each graph contains a sharp degree-two/degree-three seam.

## Smaller coefficient from the source's existing norm proof
Independently of sparsification, retain the actual values s_a=s_b=3 and s_c=s_d=4 from source Step 1. The equality-operator bound C_v^2 >= K^{-(8s_v+12)} E_v gives product exponent 2*36+2*44=160, instead of 336. In the copy-proof normalization lemma, squaring that product contribution and using 3|B|+1=7 gives ||xi||^2 >= K^{-327}/r_B, for sufficiently large N. The source's zeta lemma can use kappa=K^16/r_B: part (i) has exponent at most 3m+2q=14, part (ii) at most 4m+2q=16 (and the trace-norm estimate is smaller), part (iii) at most 3m+3=9, with m=2,q=4. These same inequalities apply with the laminar projector layout in the source's 28-system proof, which bounds the relevant label sets by the same rank and top-eigenvalue estimates. Thus kappa/||xi||^2 <= K^343, and taking lambda>343 epsilon instead of 708 epsilon leaves every subsequent entropy replacement unchanged. The last collection of terms costs 92 lambda. Let lambda decrease to 343 epsilon. The inequality becomes
```
ZY(a_1,b_1,c_1,d_1) + 31556 Delta_broken >= 0.
```
Here Delta_broken is the sum of the four 76-comparison banks (76 comparisons in total). The source's Vámos extension still violates this inequality on the basic SSA/WM cone since all within-label copy penalties vanish there. This is a source-dependent proof improvement, not a claim of an unrestricted four-party inequality or fewer physical systems. Keeping the source constant unchanged also directly yields 65136 Delta_broken as a fallback.

## Bell-network and classical-copy exact comparison
For a product of independent EPR edges on arbitrary pairs and independent uniform classical bits shared on subsets T, entropy is additive. A unit EPR edge uv costs d_u+d_v-4*[uv in G], with maximum missing conditional 1 (n>=3). A shared classical bit on a nonempty proper subset costs the size of its edge cut, again with maximum conditional 1. Whole-set classical bits cost zero and change no conditional. Thus within this product model the sharp coefficient is the reciprocal of the minimum positive primitive cost when all informative primitive costs are strictly positive. A nonpositive primitive cost rules out any finite positive penalty domination. In particular *every* cycle n>=3 has a zero-cost measured Bell edge (and for n=3 a third site still gives conditional 1); failure is not restricted to even cycles or perfect matchings. Any graph with adjacent degree-two sites fails regardless of its other edges. Both broken cubic graphs have minimum EPR cost 1 and minimum classical cut 2, in agreement with the universal sharp coefficient.

## Historical crosswalk
- [March cubic graph number-line / dot-product construction](https://github.com/eliottcassidy2000/math/commit/1e11f50c5c6ae8ec924da13c50053dddac44a6b4): its actual graph surgery keeps regularity by re-gluing deleted ports. Here deleting rather than re-gluing one seam leaves a 2-connected core; precisely the degree-two/degree-three seam saturates the observer.
- [Laminar Erdős #25 congruence stopping](https://github.com/eliottcassidy2000/math/commit/53acc26bd36227d97812308f9d27b8c02764fdec): nested projectors are the source's key reuse mechanism, just as nested core cylinders allow a single cut ledger; the graph penalty is instead a two-route charge on the remaining named registers.
- [March tournament residual versus score-conditioned entropy](https://github.com/eliottcassidy2000/math/commit/c49f25f11b2fe4bb9f9cc32096eb0b1ed35877ad): retaining the named endpoint versus a class average is essential in both models; the sharp Bell witness explicitly singles out one seam, something a scalar degree sum cannot recover. No claim of a quantum-to-tournament entropy identity.
