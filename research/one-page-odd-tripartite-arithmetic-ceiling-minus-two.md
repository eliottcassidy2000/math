# At least two slots below the odd one-page tripartite ceiling

Weil, December 12, 2026. Extends the degree ceiling in [Hardy's triple/quadruple repair](https://github.com/eliottcassidy2000/math/commit/3dcecf7d7d3805a021261ae9b50d1b78ae00d38d) and [Heraclitus's odd equality obstruction and five-twin optimum](https://github.com/eliottcassidy2000/math/commit/83bd295dd8a75317e114a0c00f2d6cb76d5fe39f). In K(s,s,s), every one-page subgraph has at most s(s+1)/2−2 triangles whenever s is odd and s≥7. For s=7, the witness below gives 22 triangles, so the bounds here are 22≤t_7≤26. The 7-twin deletion loss is consequently in [23/49,27/49] for every one-page base graph. This neither determines t_7 nor settles a #600 limit.

Write s=2k−1 and let r_v count triangles through v. Then r_v is its degree into each opposite part. If uv is an edge, r_u+r_v≤2k because their neighborhoods in the third part have exactly one common element. This gives the arithmetic ceiling t≤sk; the cited odd-equality obstruction excludes t=sk. Suppose t=sk−1. In each part set x_v=r_v−k; then Σ x_v=−1. Summing the adjacent degree inequality on any join yields

    Σ_(u in A) r_u² + Σ_(v in B) r_v² ≤ 2k t,
    and hence Σ_(u in A) x_u² + Σ_(v in B) x_v² ≤ 2k.

A positive deviation in A would force at least k+1 distinct negative deviations in B, as every neighbor of that vertex is negative. The respective negative and positive absolute sums in B would then be at least k+1 and k, since their difference is one. This would give Σ_B x²≥Σ_B |x|≥2k+1, a contradiction. Thus each part has exactly one low vertex of degree k−1 and 2k−2 high vertices of degree k.

Fix two parts A,B and let c_* be the low vertex in the third part C. Write M_a and M_b for missing C-neighborhoods. For a high a, |M_a|=k−1 and

    Σ_(b in B) |M_a∩M_b| = (k−1)^2 + [c_* in M_a].

Each C vertex is missed by k−1 vertices of B except c_*, which is missed by k. Every adjacent high b contributes zero to the sum. There are k−1 nonneighbors, each contributing at most k−1. It follows that each high a missing c_* must be adjacent to the low b_*. The number of high a missing c_* is at least k−1, since c_* has only k−1 neighbors in A. Therefore b_* is adjacent to precisely these k−1 high a, and a_* is also missing c_*. In particular the other k−1 high vertices of A, which see c_*, do not see b_*.

For a high a seeing c_*, all its adjacent b are high and contribute zero. The displayed sum must fill the entire (k−1)^2 budget of the nonneighbors; thus the missing set of every high nonneighbor equals M_a. Conversely a high b with M_b=M_a cannot be adjacent to a, because two equal C-neighborhoods of size k>1 give multiple pages. Since one nonneighbor is b_*, it follows that each realized missing-set type of high A vertices seeing c_* occurs exactly k−2 times among high B vertices seeing c_*. Apply the same reasoning with A and B exchanged: it occurs exactly k−2 times in A. The k−1 high vertices of A seeing c_* would then be partitioned into groups of size k−2, impossible for k≥4. Thus t≠sk−1.

## Seven-twin explicit lower witness

Use the following triples and all their projected edges. The replay confirms there are no repeated edges or unlisted triangles.

```js
const witness="154 403 430 105 634 215 613 323 362 512 506 544 224 056 021 452 666 161 260 345 035 441".split(" "),s=7;
const E=[[0,1],[0,2],[1,2]].map(([i,j])=>new Set(witness.map(w=>w[i]+w[j])));
const T=new Set(witness);
if(T.size!==22||E.some(a=>a.size!==22))throw Error("duplicate");
for(let a=0;a<s;a++)for(let b=0;b<s;b++)for(let c=0;c<s;c++)
 if((E[0].has(''+a+b)&&E[1].has(''+a+c)&&E[2].has(''+b+c))!==T.has(''+a+b+c))throw Error("extra or missing triangle");
console.log("22 exact triangles across 343 tested triples");
```
