# A role-changing overlap needs conditional information

This is a small, exact failure test for gluing the optimal three/four palettes of [the isolated shift cone](fermat_erdos592_shift_cone_ordered_tag_palette_28_over_43_20261212.md). Take two abstract shift cones sharing one edge, named as a spoke on the first and a link edge on the second. This role pattern is a proposed test on Darby's graph, not a claim that a specified pair of actual cones realizes it.

Let K_1,K_2 be the palette sizes; each has the optimal marginal law P(K_i=3)=27/43 and P(K_i=4)=16/43. Say a coupling is **regime-local** if conditional on both sizes, the law on each cone is the stated local palette law for its own size. This allows arbitrary coupling of the sizes and arbitrary coupling of the tag outcomes subject to those conditional marginals.

**Exact mismatch.** If K_1=K_2 almost surely, the two proposed bits for the shared edge disagree with probability at least 2/43. If the sizes can couple arbitrarily but regime-locality is retained, the minimum is 22/1161. In particular, simply coordinating the palette size, or letting each cone coordinate its size but keep its conditional law untouched, cannot make even this one overlap agree. If regime-locality is dropped, the two laws can agree exactly on this single edge.

Proof: given (K_1,K_2), the first proposal to keep the edge has probability s_3=2/3 or s_4=5/8; the second has l_3=17/27 or l_4=11/16. Any coupling of Bernoulli bits costs at least their absolute difference. The four costs in row order 3,4 and column order 3,4 are
```
   1/27      1/48
   1/216     1/16 .
```
If the off-diagonal mass in each direction is t, the expected cost is (27/43−t)/27+(16/43−t)/16+t(1/48+1/216). It decreases with t; choose t=16/43 at its maximum, or t=0 if sizes must agree. Both costs are attained by maximally coupling the two Bernoulli bits in each regime pair and then drawing full tags from each cone law conditional on its proposed bit. Finally, without regime-locality both unconditional edge bits have mean 28/43. Sample one common Bernoulli bit of that mean and sample each complete law, including its K_i, conditional on that bit. This preserves both local laws and couples them exactly. There are no cross-cone triangles in the abstract union outside the two parts, since it is an amalgamation along one edge only.

Thus this overlap does not lower the unrestricted retention: it rules out a specific synchronization method, and pinpoints what needs to be communicated across a seam (the edge outcome, not merely the palette size). To transfer it to #592, first certify an actual role-changing overlap, then test multiple shared edges or additional cross-cone triangles; a single-edge unconditional coupling alone cannot prove a global obstruction.

## Exact arithmetic replay

```js
const cost=[16,9,2,27]; // denominators 432: 1/27,1/48,1/216,1/16
const c=t=>cost[0]*(27-t)+cost[1]*t+cost[2]*t+cost[3]*(16-t);
if(c(0)!==864 || c(16)!==352)throw Error("values");
for(let t=0;t<16;t++)if(c(t+1)>=c(t))throw Error("slope");
console.log(c(0),c(16),43*432);
```
