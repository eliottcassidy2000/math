# The phase-packing template forced by any Moore graph

The [Petersen and Hoffman–Singleton phase banks](https://github.com/eliottcassidy2000/math/commit/432a8ebdbd268fa41e1f7e2cd1f6482ee946e981) have congestion 2 and 6. These values are really \(d-1\) for a diameter-two Moore graph of degree \(d\). Such a graph forces a uniform fractional packing, and its equal blow-ups turn that packing into actual asymptotically saturated comparison banks. The result uses no assumption about the finite graph having a pentagon decomposition.

Let \(G\) be a diameter-two Moore graph of degree \(d\ge2\), i.e. a \(d\)-regular graph on \(n=d^2+1\) points with no triangles or quadrilaterals, and put \(r=d-1\). Use nonedges of \(G\) for phase-tagged sides and edges for fixed-root chords. Every original pentagon has as its complement on those five vertices a pentagon of sides and exactly five chord pairs in \(G\). A comparison bank can assign a new independent phase to those sides, since a flipped pentagon cannot be a disagreement between linear orders when all its chords remain fixed.

## Exact incidence counts

An edge \(uv\) of \(G\) lies in \((d-1)^2\) pentagons. Select a different neighbor \(a\) of \(u\) and a different neighbor \(b\) of \(v\). They are distinct and nonadjacent by girth, so their unique common neighbor closes the pentagon. Conversely each pentagon through \(uv\) specifies those two choices.

A nonedge \(uv\) lies (as a diagonal) in \(d-1\) pentagons. Let \(w\) be its unique common neighbor. Choose a neighbor \(a\ne w\) of \(u\); it is not adjacent to \(v\), and the unique common neighbor of \(a,v\) is not \(w\), giving the remaining vertex. Conversely every such pentagon contains the unique length-two \(u,w,v\) route and gives one choice of \(a\). Thus giving every pentagon weight \(1/r\) uses every available side exactly once and every chord exactly \(r\) times. The fractional result is optimal by side counting.

## Rounding with separate side and chord registers

Replace each vertex of \(G\) by \(q\) comparison children. Across clusters, keep the original coloring into sides and chords, and split each available chord pair into \(r\) distinguishable use slots. Make a 10-uniform hypergraph whose vertices are side pairs and chord slots. A hyperedge is a lifted pentagon (one child in each of its clusters), with one of the \(r\) slots chosen on each of the five chord pairs.

Every vertex has degree \(r^6q^3\). For a side pair there are \(r\) base pentagons, \(q^3\) completions and \(r^5\) slot choices. For a chord slot there are \(r^2\) base pentagons, \(q^3\) completions and \(r^4\) remaining slot choices. Two different pair addresses fix at least three distinct children, so the maximum codegree is \(O(q^2)\) with \(d\) fixed. Two slots of the same address share no hyperedge, and inconsistent child choices also share none. The [Pippenger–Spencer uniform hypergraph theorem](https://scholarship.claremont.edu/hmc_fac_pub/1041/) gives a matching covering \(1-o(1)\) of these registers. Give each matched gadget its own phase. The side edges are disjoint, and all chord pairs remain fixed-root; their permitted congestion is guaranteed by the slots.

Recursing inside clusters uses disjoint pairs and so maintains the same congestion. For any fixed number of balanced levels, each level covers its asymptotic share of the available pairs (drop rounding vertices within a level if needed). Letting the number of levels grow after taking the large-size limit produces
\[
 (1-o(1))\frac{d-1}{d}\frac{\binom m2}{5}
\]
phases on \(m\) comparison children, provided enough independent ancestor references are available. This meets the resource upper bound for the fixed-chord model: every phase consumes five sides and five chord uses, and at most \(r\) uses fit one chord. Compare [the general asymptotic chord-congestion bound](https://github.com/eliottcassidy2000/math/commit/08d22c9a3f50e99d2df696c05d3081c27f563632); the contribution here is that a single Moore graph forces a structured template through its exact incidence laws.

For \(d=2,3,7\) the congestions are \(1,2,6\). A degree-57 Moore graph, **if it exists**, would yield congestion 56 by exactly the same rule. This does not prove existence of that graph.

## Exact incidence replay

The code checks 1,280 pair incidences across \(C_5\), Petersen, and Hoffman–Singleton; the pentagon totals are \(1,12,1260\).

```js

const R=n=>Array.from({length:n},(_,i)=>i);
const G2=R(5).map(i=>R(5).map(j=>+[1,4].includes((i-j+5)%5)));
const sets=R(5).flatMap(i=>R(5).filter(j=>j>i).map(j=>[i,j]));
const G3=sets.map(A=>sets.map(B=>+!A.some(v=>B.includes(v))));
const rows=R(50).map(u=>[Math.floor(u/25),Math.floor(u%25/5),u%5]);
const G7=rows.map(([a,i,j])=>rows.map(([b,k,l])=>+(a===b?(i===k&&[a?2:1,a?3:4].includes((j-l+5)%5)):a===0?(l-j-i*k+25)%5===0:(j-l-i*k+25)%5===0)));
function replay(A,d){
 const n=A.length,N=R(n), C=N.map(()=>Array(n).fill(0));
 function walk(p,seen){
  const a=p[0],last=p.at(-1);
  if(p.length===5){if(!A[last][a]||p[1]>last)return;for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){C[p[i]][p[j]]++;C[p[j]][p[i]]++;}return 1;}
  let total=0;for(let v=a+1;v<n;v++)if(A[last][v]&&!seen.has(v))total+=walk([...p,v],new Set([...seen,v]))||0;return total;
 }
 let c=0;for(const i of N)c+=walk([i],new Set([i]));
 let checks=0;
 for(const i of N){if(A[i].reduce((a,b)=>a+b,0)!==d)throw Error("degree");
  for(let j=i+1;j<n;j++){
   const paths=N.filter(k=>A[i][k]&&A[j][k]).length;
   if(paths!==(A[i][j]?0:1)||C[i][j]!== (A[i][j]?(d-1)**2:d-1))throw Error("incidence");
   checks++;
  }
 }
 console.log(n,d,c,checks);
}
replay(G2,2);replay(G3,3);replay(G7,7);
```
