# Sharp small-distance categorical coupling on a named cut graph

2026-12-23. General mathematical reading of [000216 transfer and rebalancing proof](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000216-cubic-bisection-tree-bound/tex/transfer.tex): binary colors descend through shared thresholds with no cut increase. Riemann, Neményi and Kaczynski identified the three-label obstruction 4/3 in the seminar; Neményi gave missing-one-label examples on C3, C5, K4 and Petersen. We prove those examples are SHARP for a precisely defined small-distance graph-restricted coupling problem, not merely lower bounds, and extend the sharp finite-alphabet diameter law.

## 1. Common mass is a marked graph resource

Let G=(V,E) be connected with N>=2 vertices. Each named vertex v has probability law p_v on the same k-element alphabet. Write
  delta_e = TV(p_u,p_v) for e=uv,
  delta = max_e delta_e,
  t = 1 - sum_i min_v p_v(i).
The mass t is what remains after the globally common part is deleted. For every spanning tree T of G,
  t <= sum_(e in T) delta_e.
To prove this, root T at r. For each label i choose a vertex where its minimum is attained, and follow its path from r. Then p_r(i)-min_v p_v(i) is bounded by the sum of downward differences of label i along that path. Extending to all oriented root-to-child tree edges only increases the nonnegative sum. Summing over i gives the sum of edge TVs, exactly. Minimizing over trees gives a computable MST upper bound, and in particular t<=(N-1)delta.

If every pair of vertex laws (not just neighboring pairs) is at distance <=delta, there is a second bound t<=(k-1)delta. For each label choose one law attaining its minimum. Using just these at most k named laws does not change t; a spanning tree on them has total TV at most (k-1)delta. Thus for unrestricted pairwise diameter, t<= (min(k,N)-1)delta. These are constraints on the SAME common part, not a sum of independently chosen pairwise overlaps.

## 2. A single coupling meeting every edge bound

If t=0 all variables can be identical. Otherwise reserve the common mass 1-t for one simultaneous outcome drawn from its normalized distribution. On the residual event of probability t, use a single joint coupling of all residual laws. Their pairwise TV on edge e is delta_e/t: subtraction of the same common vector exactly preserves the signed differences before scaling.

Use the probability-preserving shared-proposal coupling of [Angel and Spinka, Theorem 2](https://arxiv.org/abs/1903.00632). For completeness on a finite alphabet: repeatedly propose a uniform label and a uniform height in [0,1], identically for all laws; each residual law accepts at its corresponding label probability. The first proposal accepted by either of a particular pair is accepted by both with probability (1-x)/(1+x), with x their residual TV, and simultaneous acceptance guarantees equality. The process has the desired marginal for every law. Hence on each edge the SAME joint coupling gives
  P(X_u != X_v) <= 2 t delta_e/(t+delta_e).
The term is zero if delta_e=0. It is increasing in t and delta_e. One may also choose, when better, a spanning-tree Markov coupling maximizing agreement on each tree edge; non-tree edge disagreement is then bounded by the sum of TVs along its named path. These are complementary mechanisms rather than an attempt to treat branch labels as ordered heights.

In particular, for arbitrary graph edges of TV <=delta and delta<=1/(N-1),
  max_e P(X_u != X_v) <= 2(N-1)/N * delta.
For an arbitrary finite family on a k-label alphabet whose ALL-pair TV diameter is <=delta, put r=min(N,k). For delta<=1/(r-1) the bound is 2(r-1)/r * delta. The formula concerns maximum disagreement under a diameter constraint; it does NOT assert that a single universal sampler for all laws achieves this factor separately relative to each possibly much smaller pair TV.

## 3. Sharpness at every small diameter, including Petersen and odd cycles

Suppose G is a connected d-regular N-vertex graph with edge connectivity exactly d, and k>=N labels. Use one named label per vertex. Let q_v be uniform on labels other than v, let u be uniform on all N labels, and define
  p_v=(1-(N-1)delta)u + (N-1)delta q_v
for 0<=delta<=1/(N-1). Every pair of distinct laws is exactly TV delta. The total common mass is 1-(N-1)delta, so any joint coupling is nonconstant with probability >=(N-1)delta. Every nonconstant labeling cuts at least d edges (take one proper nonempty color class). Thus sum_e P(disagree_e)>=d(N-1)delta, and since |E|=dN/2, the maximum is at least 2(N-1)delta/N. This exactly matches Section 2's upper bound.

There is also an explicit optimizer for this family. On the common event use uniform all-equal labels. On the residual event choose a uniform label c, assign every vertex except c that label, and assign vertex c a uniformly random other label. Each residual marginal is q_v; a named edge is cut iff its endpoint is c, with probability 2/N. Thus all pair bills, not just the total, attain the upper coefficient. This proves sharpness for every small delta, not only at the endpoint delta=1/(N-1).

Examples with d-edge-connectivity equal to degree:
  graph    N    coefficient    whole proven interval
  C3       3       4/3         [0,1/2]
  K4       4       3/2         [0,1/3]
  C5       5       8/5         [0,1/4]
  Petersen 10      9/5         [0,1/9].
The same proof gives the sharp worst-case maximum on an all-pairs family with N laws and k labels by using r=min(N,k) of these laws/labels and repeating laws if necessary. For large delta the general Angel–Spinka envelope remains valid; we make no claim of the exact finite-alphabet diameter function there.

For a tree, the worst coefficient is instead one at all diameters, by the tree Markov coupling. Cycles and d-edge-connected regular graphs carry the unavoidable collective cost. Thus the degree-two cycle regime already has a genuine categorical loss, even though an ordered height labeling admits the lossless common quantile transfer.

## 4. Exact finite replay
The lower family's marginals and edge bills can be checked rationally without sampling. For N=3,4,5,10, use delta=1/[s*(N-1)] for s=1,...,20. Enumerate the common label and the N*(N-1) residual outcomes. The residual probability of output label j at vertex i is 1/(N-1) if i!=j and zero otherwise, and disagreement at any ordered distinct pair has probability 2/N. Multiplying by 1/s and adding the common event gives precisely the predicted TV and cost. The same direct calculation works for every N>=2. A finite replay checks the actual named assignments rather than assuming that pairwise optimal couplings can coexist.

```js
for(let n of [3,4,5,10]){
 let marg=Array.from({length:n},()=>Array(n).fill(0)),bill=Array.from({length:n},()=>Array(n).fill(0));
 for(let c=0;c<n;c++)for(let d=0;d<n;d++)if(c!==d){
  let a=Array(n).fill(c);a[c]=d;
  for(let i=0;i<n;i++){marg[i][a[i]]++;for(let j=0;j<n;j++)if(a[i]!==a[j])bill[i][j]++}
 }
 for(let i=0;i<n;i++)for(let j=0;j<n;j++){
  if(marg[i][j]!== (i===j?0:n)||bill[i][j]!== (i===j?0:2*(n-1)))throw Error("named");
 }
}
```

## Archive and scope
- [March snarks-as-primes Petersen obstruction](https://github.com/eliottcassidy2000/math/commit/1e11f50c5c6ae8ec924da13c50053dddac44a6b4): a minimum cut, not merely graph degree, enforces the collective cost.
- [June Bass/Ihara C5-K4-Petersen cut/cycle split](https://github.com/eliottcassidy2000/math/commit/f9d3b386daaa9aaa047ff06ab2f6e60a4521417b): the same explicit graph family now has a sharp joint-disagreement coefficient on a nontrivial interval.
- [Ordered-start tournament Wasserstein rigidity](https://github.com/eliottcassidy2000/math/blob/7fee91f7891dc199ac2bfd5ee90502d8dc67d5dc/research/tournament-fixed-gap-wasserstein-rigidity-and-inhomogeneous-cut-prices.md): ordered labels permit lossless quantile coupling; categorical labels instead need a globally shared common mass and priced residual.
- [Mixed Gilbreath exact/binary readiness frontier](https://github.com/eliottcassidy2000/math/commit/c4de3402494085092645433eb42ee562467274bc): one named state may be erased exactly or certified in an invariant set, but these are different resource requirements.

This is a general probability theorem and a graph-geometric analogue useful for the local-model gluing question, not a claim about cryptography, the cubic bisection constant, or the infinite prime-gap conjecture. The source transfer replaces one conditional fiber at a time, so applying a categorical penalty at repeated stages would require separately budgeting the losses; the present theorem concerns one simultaneous coupling of a specified family. No formal Lean execution of 000216 was performed.
