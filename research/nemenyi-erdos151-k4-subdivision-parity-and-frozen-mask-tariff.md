# Erdős #151: exact parity and frozen-mask tariff for a subdivided tetrahedral link

2026-12-23. This is a local extension theorem for triangle palettes, not a proof of the unrestricted problem. It complements the [incidence-seven palette proof](https://github.com/eliottcassidy2000/math/commit/e7c67c2a2d22536818c1bed12e5a130fca05eb70) and [eight-edge dumbbell repair](https://github.com/eliottcassidy2000/math/commit/a0ecd3ec8236abeb5793567c58ead53c06ffd3f8). It works for subdivisions of arbitrary lengths, not only eight-edge links.

## Exact theorem

Take a simple subdivision of K4, whose six internally disjoint paths have positive lengths l_e, total L. Fix arbitrary binary colors on the link's old edges. Extend to the apex spokes so that no designated triangle is monochromatic. Then:

- Every old coloring extends iff the vector p_e=(l_e−1) mod 2 has a nonzero cycle sum on K4. Equivalently, some core triangle has an even total path length.
- Otherwise exactly **six** of the 2^L old colorings fail to extend; the probability of failure for fair independent bits is 6/2^L.
- In the failing case deleting any single physical link edge restores universal extension. Hence these are inclusion-minimal local obstructions of unbounded size, with exact probability but not a global nonselector witness.

A path with endpoints a,b leaves all four endpoint spoke choices possible unless its old edge bits alternate. In the alternating case its only forbidden pair (a,b) has a XOR b=p_e. This is the two-terminal relation composition proved in the [earlier corridor theorem](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/nemenyi_erdos151_frozen_apex_bipartite_corridors_and_theta_20261212.md). The relation is full if a path is missing an edge: the separated pieces can be colored from their endpoints outward.

If one of the six paths has full relation, the core is K4 minus an edge. That is a three-path theta, with three internally disjoint paths between its degree-three vertices. A path can forbid at most one pair even when its individual constraints forbid arbitrary specific binary pairs. Hence three paths cannot forbid all four pairs. Every nonextendable coloring must therefore be alternating on all six paths, and is captured by six signs s_e, the forbidden value at its low-index end. The high-index forbidden value is s_e XOR p_e.

Switching the spoke variable x_v to x_v XOR t_v changes p_e by t_u XOR t_v, and relabels s_e bijectively. Normalize the three edges incident to 0 to p=0. The residual three bits are the cycle sums of the three fundamental triangles. If all are zero, direct enumeration of the six constraints on the four terminal bits gives six failures; for every other residual vector there are none. The complete executable certificate below checks each of the eight normalized vectors and each of the 64 sign assignments against all sixteen possible spoke choices. Together with the theta argument this proves the theorem, including arbitrary subdivisions. In the all-odd case the six failing patterns are exactly those with red edges a 4-cycle or its complementary pair matching: neither color has a triangle, but neither permits a valid apex extension. This also follows by reading the six masks below.

## Eight-edge refinement and exact collision law

The first genuinely new K4 subdivision at eight edges lengthens one edge by two, or lengthens two edges by one. The first has six forbidden frozen words, while the second is always extendable because the two changed parities are not a cut of K4 (every nonempty cut has size 3 or 4). Thus preserving the count of added vertices does not preserve the obstruction.

For comparison the four minimal newly obstructing eight-edge links and their bad-mask counts are:
- four-path theta, lengths 1,2,2,3: 4;
- K4 with one edge replaced by a 3-path: 6;
- triangle and pentagon meeting at a vertex: 2;
- two triangles connected by a 2-path: 2.
These counts follow from the exact theta and odd-cycle corridor formulas plus the theorem above. A direct edge-mask census on simple graphs of minimum degree at least two with eight edges agreed. For n=5,6,7,8, degree-sorted labelled representatives tested 4,100,730,3507 respectively; 4,51,210,0 failed. Quotienting by equal-degree vertex permutations gave 2,6,2,0 bad isomorphism types, respectively. Only the four listed are minimal under edge deletion. The global repair of the last type is compatible with its two locally failing frozen words.

For any two such frozen tests using functions F,G of uniformly independent named binary old edges, their joint failure covariance is exactly sum over nonempty S of the intersection of their edge sets of hat F(S)hat G(S), where hats denote normalized Walsh coefficients. Global complementation fixes each failure event, so odd-degree coefficients vanish. In particular one common physical edge never correlates the failures. Two common edges can correlate, with either sign depending on their named constraints. For the six-word K4 event, the complete graph of two-edge tests has coefficient −2/64 for adjacent core edges and +6/64 for disjoint core edges: a matching has exactly one red edge at every vertex, while its complement has two, so a given adjacent pair agrees in two of six failure words and disagrees in four; any opposite pair agrees in all six. Under subdivision, this basic correlation must use named physical colors, not just the degree pattern. Thus equal overlap cardinality need not imply equal covariance.

## Reproducible core certificate (JavaScript)

```js
const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
const expect=[12,18,30,33,45,51];
for(let q=0;q<8;q++){
  let bad=[];
  const p=q<<3;
  for(let s=0;s<64;s++){
    let solved=false;
    for(let x=0;x<16;x++){
      if(E.every(([u,v],i)=>((x>>u)&1)!==((s>>i)&1) ||
                            ((x>>v)&1)!==(((s^p)>>i)&1))){
        solved=true; break;
      }
    }
    if(!solved)bad.push(s);
  }
  if(JSON.stringify(bad)!==JSON.stringify(q?[]:expect))
    throw Error("core parity table "+q);
}
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++){
  let sum=expect.reduce((a,s)=>a+(((s>>i^s>>j)&1)?-1:1),0);
  let meet=E[i].some(v=>E[j].includes(v));
  if(sum!==(meet?-2:6))throw Error("Walsh pair");
}
```

Archive mechanisms: [two-terminal Hajós packets](https://github.com/eliottcassidy2000/math/blob/de5312d4f541737dfe4fcc5e6e29340e22437a3a/05-knowledge/results/hajos_two_terminal_packets_cactus_scaffold_20261211.md) show why named port choices matter; [October factorial graceful fibers](https://github.com/eliottcassidy2000/math/blob/de5312d4f541737dfe4fcc5e6e29340e22437a3a/05-knowledge/results/neglected_connections_session_20261019.md) distinguish orbit data from a marked move; [pairwise coprime bad-arc overlap THM-739](https://github.com/eliottcassidy2000/math/blob/de5312d4f541737dfe4fcc5e6e29340e22437a3a/01-canon/theorems/THM-739-pairwise-coprime-bad-overlap-exact-bernoulli-closed-form.md) motivates retaining the signed overlap correction rather than multiplying marginal failure probabilities. These are structural analogies; the frozen-link theorem uses only the explicit binary relation proof above.
