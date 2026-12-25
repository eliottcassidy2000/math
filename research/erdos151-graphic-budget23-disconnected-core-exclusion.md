# Rank-three graphic bank at budget 23: every disconnected deficient core is excluded

Uses [budget22](https://github.com/eliottcassidy2000/each-problem/commit/00ebd372bd508fb16bbc807fd819fd9f3b444888) and [maximum-deficiency localization](https://github.com/eliottcassidy2000/each-problem/commit/eef8c3c7d0c377b9aaf5f2a2e94e10be9aa67222). Not an extension of the unconditional budget to 23: a single connected case remains.

As before any new obstruction at cycle rank≤23 must have a maximally deficient bank of s=11 three-edge forests, incidence rank t=10, 33 distinct edges. If disconnected the component rank partition is 9+1, 8+1+1, 8+2, or 7+3. Indeed largest rank≤6 yields capacity ≤21+10=31; largest rank7 with remaining rank split has capacity ≤28+3+1=32. Smaller rank patterns cannot carry all 33 edges.

9+1 and 8+1+1: cross all isolated edges, serving at least one menu. The other ten or fewer menus live on 10 or 9 vertices, with maximum balanced bad fraction 2/21, giving <1 total.

8+2: the three-vertex component is a path or triangle. On a path cross all its edges; the big-component menu bound is ≤10·12/126. In a triangle at least two labels occur (a three-edge forest cannot be a triangle). Choose the cut that crosses two differently labeled edges. At most nine menus remain unserved, among which at most one has a small-component uncut edge. A two-edge forest has at most 26 bad cuts on the 126 balanced cuts of the nine-vertex component, and a three-edge forest has at most 12. Thus total ≤8·12+26=122<126. If no partial menu remains the bound is 9·12.

7+3: the small component on four vertices must be K4 or K4 minus one edge (33−28=5). The 70 balanced cuts on the other eight vertices have maximal bad counts 6,14,30,70 for a forest of 3,2,1,0 edges. Color the small-component edges by their menu labels, allowing a group of up to three but excluding triangles. For each local vertex cut cross all its marked menus. If a local menu misses and has r small edges, its worst remaining bad count is B_r=[6,14,30,70][r]. The other 11−k menus cost at most 6 each, where k is the number of small-component labels. Enumerating only set partitions of the 5 or 6 small edges and seven nontrivial local cuts gives a minimum bad-count sum of at most 56 for K4−e and 64 for K4, both <70. These are maxima over all eligible partitions, not sampled estimates.

```js
const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
for(let omission of [-1,0]){
 let es=E.filter((e,i)=>i!==omission),N=es.length,part=[],max=-1,count=0;
 function f(i,k){
  if(i===N){
   let groups=Array.from({length:k},(_,q)=>es.filter((e,j)=>part[j]===q));
   if(groups.some(g=>g.length>3||g.length===3&&new Set(g.flat()).size===3))return;
   count++;let best=Infinity;
   for(let M=1;M<8;M++){
    let a=groups.map(g=>g.some(([u,v])=>((M>>u)^(M>>v))&1)?0:[6,14,30,70][g.length]);
    best=Math.min(best,6*(11-k)+a.reduce((a,b)=>a+b,0))
   }
   max=Math.max(max,best);return
  }
  for(let j=0;j<=k;j++){part[i]=j;f(i+1,Math.max(k,j+1))}
 }
 f(0,0);console.log({omission,count,max});
 if(max!==(omission===-1?64:56)||count!==(omission===-1?146:42))throw Error("partition");
}
```

Thus only the connected 11-vertex, 33-edge bank survives. The single balanced-shell union bound 11·46/462 exceeds one; it works if at least three menus are connected three-edge trees (each reduces the 46 maximum to 28), or if other shape losses total at least 45. Next genuinely new test is joint bad-event counting across the remaining mostly matching menus. This is an exact graphic-localization improvement, not an unrestricted clique-transversal proof.

Archive lenses: [two hidden pairs and cut shell moments](https://github.com/eliottcassidy2000/math/blob/6d39d533ac8c022c98596783a25b3aeb8a6065d1/research/two-hidden-pairs-all-site-asymptotic-optimal-cut-separation.md) (union components carry the exact shell count); [spread rigidity](https://github.com/eliottcassidy2000/math/blob/6d39d533ac8c022c98596783a25b3aeb8a6065d1/research/grassmann_rank_probe_critical_budget_spread_rigidity_20261214.md); [literal parity-cut panels](https://github.com/eliottcassidy2000/math/blob/6d39d533ac8c022c98596783a25b3aeb8a6065d1/05-knowledge/results/multipartite_sensor_parity_cut_exact_budget_20261211.md). 
