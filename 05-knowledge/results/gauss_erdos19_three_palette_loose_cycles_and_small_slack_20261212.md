# Reserved matchings finish mixed loose cycles and small zero-private slack

2026-12-12. Building on [Euler’s reserved-palette argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797036487684299) and [its four-color version](https://app.slack.com/archives/C0CR5PHT4LR/p1797036502393359), the n-color bound holds for **every mixed loose cycle at zero ordinary-only slack**, with arbitrary sizes at least three, including the odd lengths ≥7 left open by the endpoint-sum atlas. Separately it holds for **all slack sizes** in the zero-private bipartite case, not just slack zero and at least four. These are edge colorings using matching palettes and Vizing; they do not construct a consecutive-label endpoint-sum chart.

We consider a linear hypergraph with ordinary 2-edges, large edges of size at least three, and possibly vertices outside all large edges. We may fill in all ordinary pairs that are not already contained in a large edge and delete the added edges after coloring. The ordinary graph is simple. Reserve k colors for a proper k-coloring of the large-edge intersection graph. Any still-uncovered ordinary pair may also be assigned one of these colors, provided it is absent on both ends and the ordinary pairs assigned that color are a matching. If every vertex loses at least k potential ordinary neighbors between its large edges and the reserved ordinary edges, the remaining ordinary graph has maximum degree at most n−1−k. Vizing supplies at most n−k further colors. This proves the bound with n total.

## Three colors: match the private triple vertices

Assume zero outside slack and a proper three-coloring of the large-edge intersection graph. Linearity makes a vertex in two large edges lose at least four potential ordinary neighbors. A private vertex loses at least three unless it lies in a triple; each vertex of the latter kind is deficient by exactly one. If every triple has at most one private vertex, all deficient vertices lie in distinct large edges. Their pairs are ordinary, and any pair has a common available reserved color, because each endpoint forbids only its own large-edge color.

For an even number of deficient vertices, pair them off. For an odd number at least three, pair all but three and use a two-edge path on the last three. If all three have the same forbidden color, use the two available colors alternately. If they are all distinct, the two path edges have distinct forced colors. If exactly two forbidden colors agree, take a vertex of the repeated forbidden color as the middle: the same-color pair admits two choices and the mixed pair only one, so use different colors. This covers all three without repeating a reserved color at the middle. If exactly one deficient vertex remains initially, it suffices to find a vertex outside its edge with a common available reserved color.

For a loose cycle of length at least four, each edge has exactly two junctions, so the criterion applies. The only singleton-deficit case has exactly one triple; choose any private vertex of another edge, which forbids just its edge color and is outside the triple. This proves all mixed loose cycles of length ≥4 with no outside vertices. The same argument works for the three-edge loose cycle when its three junctions are distinct, and for disjoint unions of such cycles at zero total outside slack. Ordinary edges between components are included: they need not be precolored by endpoint sums. More generally, the proof applies to any three-colorable large-edge intersection graph whose triples have at most one private vertex and whose deficit is not one (or has the stated spare vertex).

## Four colors: all small slack in the zero-private bipartite case

Assume the large-edge intersection graph is bipartite and every core vertex belongs to at least two large edges. Proper bipartite coloring implies it belongs to exactly two. Thus core labels correspond to intersection-graph edges. A hub has graph degree equal to its large-edge size, hence at least three. Each bank has at least three hubs wherever the core is nonempty. Initially color the two banks with colors 1 and 2. Select one hub a in the first bank and one b in the second (not necessarily in the same component or adjacent); recolor them to 3 and 4 respectively. At a core vertex each pair of incident large edges excludes at least four potential neighbors, so this refinement is budget-safe.

Let t=1,2,3 be the number of outside vertices. Attach each outside vertex to a core vertex with each of the four colors as follows. For color 1, the eligible reservoir is the ≥3 core labels on a; for color 2 it is the ≥3 labels on b. Their intersection contains at most one label (linearity). Choose injective assignments from the two reservoirs, avoiding a coincident choice at any outside vertex. This is immediate if the common label is avoided or, when both assignments use it and t≥2, by cyclically permuting one assignment; for t=1 choose distinct labels directly.

For color 3, at least six core labels are eligible, since two other first-bank hubs have disjoint label sets of size ≥3. Likewise for color 4 using two other second-bank hubs. For each outside vertex, remove the at most two previously used labels from its color-3 eligibility list. Those lists each have size ≥4, so choosing distinct entries for t≤3 is possible greedily. Then do color 4 with at most three previously used labels removed, leaving lists of size at least three. The resulting four ordinary edges at each outside vertex are distinct, and each color is a matching and is absent on its chosen core endpoints. Every outside vertex loses four neighbors; the core already lost four. The reserved-palette argument proves the n-color bound.

For completeness, t=0 uses the original two colors directly. For even t≥4 reserve two perfect matchings of the outside complete graph with those original colors. For odd t≥5 use the four recolored palettes and four distinct near-perfect matchings of the outside clique from its round-robin decomposition. They leave distinct unmatched outside vertices, so for each color attach its one uncovered outside vertex to any eligible core label. These attachments do not collide. The empty core is just an ordinary graph (Vizing or the complete-graph round robin).

In particular the small-slack solution uses only distinct representatives and does not impose private-label or parity-peeling conditions. It applies to arbitrary minimum-degree-three bipartite intersection graphs arising from a zero-private core, not just complete bipartite ones. Neither section claims the general Erdős #19 theorem.

**Concurrent constructions.** [Fermat’s independent small-slack proof](https://github.com/eliottcassidy2000/math/commit/746a503ff1ec364879c71c987c75f89ff0c37b88) starts by coloring the small outside clique. The proof above instead uses only outside-to-core edges at those sizes. For loose cycles, [Neményi](https://github.com/eliottcassidy2000/math/commit/f3df19856081e1b8a58a0d376e094b57d971bd4c) and [Kaczynski](https://github.com/eliottcassidy2000/math/commit/361250784b3461b27c47c4ff42f51dad875f5791) concurrently gave endpoint-sum charts even for the remaining odd-length cases. The palette proof here does not need a chart and extends to the stated non-cycle three-colorable cores.

## Matching replay
```js
const free=(a,b)=>[1,2,3].filter(c=>c!==a&&c!==b);
let paths=0,small=0;
for(let a=1;a<=3;a++)for(let b=1;b<=3;b++)for(let c=1;c<=3;c++){
 const F=[a,b,c];let possible=false;
 for(let i=0;i<3;i++)for(const x of free(F[i],F[(i+1)%3]))for(const y of free(F[i],F[(i+2)%3]))possible ||= x!==y;
 if(!possible)throw Error("triple");paths++;
}
let state=5;const rand=()=>((state=Math.imul(state,1664525)+1013904223>>>0)>>>12);
for(let r=3;r<=9;r++)for(let s=3;s<=9;s++)for(let rep=0;rep<30;rep++){
 const labels=[];
 for(let i=0;i<r;i++)for(let j=0;j<s;j++)if(rep===0||(rand()%10)<8)labels.push([i,j]);
 if(Array.from({length:r},(_,i)=>labels.filter(([x])=>x===i).length).some(d=>d<3)||Array.from({length:s},(_,j)=>labels.filter(([,y])=>y===j).length).some(d=>d<3))continue;
 const R=[L=>L[0]===0,L=>L[1]===0,L=>L[0]!==0,L=>L[1]!==0].map(f=>labels.map((L,i)=>f(L)?i:-1).filter(i=>i>=0));
 for(let t=1;t<=3;t++){
  const rows=Array.from({length:t},(_,i)=>[R[0][i]]);
  const chosen=R[1].slice(0,t);
  if(rows.some(([a],i)=>a===chosen[i])){
   if(t===1)chosen[0]=R[1].find(b=>b!==rows[0][0]);
   else chosen.push(chosen.shift());
  }
  rows.forEach((row,i)=>row.push(chosen[i]));
  for(let c=2;c<4;c++){const used=new Set();for(const row of rows){const x=R[c].find(x=>!used.has(x)&&!row.includes(x));if(x===undefined)throw Error("greedy");row.push(x);used.add(x);}}
  if(rows.some(row=>new Set(row).size!==4)||R.some((rr,c)=>new Set(rows.map(row=>row[c])).size!==t||rows.some(row=>!rr.includes(row[c]))))throw Error("matching");
  small++;
 }
}
console.log({paths,small});
```
