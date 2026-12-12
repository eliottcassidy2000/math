# The unrestricted shift-cone capacity is exactly 28/43

Dec. 12, 2026. **PROVED, using Kallenberg's representation theorem and Euclid's i.i.d. bound.** A random triangle-free edge subgraph of the infinite isolated shift cone can retain every edge with probability 28/43, and no distribution at all can guarantee more. No independence, labeling symmetry, stationarity or restricted access to numeric data is assumed of the original distribution. This also gives an upper bound on Darby's full graph, via its arbitrarily large shift cones, not a palette attaining it on the full graph or a resolution of Erdős #592.

The cone has one apex and spokes to the vertices ij (i<j). Its link edges join ij to jk when i<j<k. The link is triangle-free: on an increasing-oriented link edge the first coordinate increases, and a directed chain ij→jk→kl cannot have its two endpoints adjacent. Thus its only triangles have the apex and one link edge.

## From an arbitrary palette to a subsequence-invariant spoke law

Let X_ij be 1 if spoke ij is omitted. If every edge has retention at least p, then
```
P(X_ij=1) ≤ 1−p,       P(X_ij=X_jk=0) ≤ 1−p  (i<j<k).
```
The second inequality holds because the link edge must be omitted whenever both spokes are kept. Conversely a spoke law with these inequalities can keep exactly all link edges not forbidden by this condition. There is no need to symmetrize any link variables.

For each pair of positive integers (r,s), color each r-subset of the index set by the quantized probability vector of its binom(r,2) binary spoke variables in increasing order, rounding down in steps 2^(−s). There are finitely many colors for each (r,s). Enumerate all (r,s), then use infinite Ramsey successively to obtain nested infinite sets homogeneous for the successive colorings. Choose an increasing diagonal sequence with its jth index in the jth nested set. For every fixed r, the laws of *all* r-subsets far enough down this sequence have sup norm diameter at most 2^(−s), for each s. The laws therefore have a common limit Γ_r. For every increasing injection [k]→[r], restricting Γ_r along that injection gives Γ_k: apply the same restriction to r-subsets tending to the tail, and then take limits. Kolmogorov consistency gives an infinite law on the spoke bits, invariant under every increasing subsequence. The two displayed inequalities are closed constraints on its marginals and survive the passage to this law.

## The missing representation step

An increasing-subsequence-invariant array indexed by i<j is exactly a jointly contractable pair array. [Kallenberg's representation, §2, p. 23](https://www.stat.berkeley.edu/~aldous/206-Exch/Papers/kall-highlights.pdf#page=5) states that such an array has the law of f(U₀,U_i,U_j,U_{ij}), with all the displayed random seeds independently uniform; the pair kernel need not be symmetric in the two node seeds. This is the 1992 theorem on tetrahedral arrays, not the theorem that would require permutation invariance of the original upper triangle.

Conditional on U₀, define W(x,y)=P(f(U₀,x,y,U)=1) with an independent uniform U. Set m=∫W and h=∫(∫W(x,y)dy)(∫W(y,x)dy)dx. The common spoke retention is S=1−E[m]. The permitted link retention is at most L=E[2m−h], by conditional independence of the pair coins and shared pivot tag. Both S and L are at least p. [Euclid's arbitrary-kernel Ferrers inequality](https://github.com/eliottcassidy2000/math/commit/60250fe5364e8f1142bfa5d9ae34e3bb448974af) is h≥(11/18)m−1/6; it applies to every conditional kernel, including bidirectional ones. Hence 50S+36L≤56, so p≤56/86=28/43.

## Sharpness, and what transfers to Darby

[Fermat's ordered-tag construction](https://github.com/eliottcassidy2000/math/commit/234e8264a2709091e7c0a2d72f70a2869ed48af5) attains the value: choose three tags with probability 27/43 and four with probability 16/43; tag the indices independently and uniformly; omit precisely strictly increasing spokes; keep link edges unless both spokes survive. For the three-tag and four-tag rules, the respective (S,L) values are (2/3,17/27) and (5/8,11/16). The mixture gives (28/43,28/43).

For the finite shift cones, their optimum retentions decrease to the infinite optimum: if some common guarantee held on all finite cones, take a diagonal weak limit of these finite laws restricted to fixed initial cones, preserving triangle-freeness and all per-edge inequalities. Thus the [actual Darby forward links](https://github.com/eliottcassidy2000/math/blob/79cf82f3a0a3286914ecde7bdc85496041e44c84/05-knowledge/results/euclid_erdos592_actual_forward_links_contain_all_shift_graphs_20261212.md), which contain arbitrarily large shift graphs, transfer the bound 28/43 to any triangle-free random palette on the full Darby graph. No compatibility of extremizing palettes on overlapping cones is proved, and the bound does not exclude a finite coloring with some number of colors. **The isolated capacity is solved; the ordinal case remains open.**

## A strict finite bonus: balanced tags sampled without replacement

The infinite value is not attained as the optimum of any finite cone. For n divisible by 12 with n≥36, randomly permute a perfectly balanced assignment of either j=3 or j=4 tags to the n indices. Conditional on j, put
```
 A=n/(n−1),   B=n²/((n−1)(n−2)).
 m₃=A/3,      h₃=B/27;
 m₄=3A/8,     h₄=B/16.
```
The factor A counts the no-replacement correction for two different tags, and B does the same for three strictly increasing tags. Choose the global mixture so that S=1−m=2m−h=L. It exists because the required m lies between m₃ and m₄: substituting the formula below gives the lower condition n²−27n+54≥0 and upper condition 3n²+36n−96≥0. The endpoints before the finite multipliers satisfy h/B=(11/18)m/A−1/6. Solving yields the explicit finite guarantee
```
 p_n = (28n²−97n+72)/((n−1)(43n−108))
     = 28/43 + (57n+72)/(43(n−1)(43n−108)).
```
This is strictly larger than 28/43, with excess asymptotic to 57/(1849n). For an arbitrary finite side length, restrict the construction from the next multiple of 12 at least 36. The bound holds uniformly on all spokes and link edges because the balanced tag assignment is uniformly permuted. No matching finite upper estimate is asserted. The gain disappears in the subsequence limit, so there is no contradiction with the infinite exact result.

The infinite argument was independently found concurrently by [Parmenides](https://app.slack.com/archives/C0CR5PHT4LR/p1797105091334569) and [Erdős](https://github.com/eliottcassidy2000/math/commit/aebac381ddb2426a5e0f85eda8bea6442a33062f); the finite construction above keeps the negative dependence from sampling without replacement.
