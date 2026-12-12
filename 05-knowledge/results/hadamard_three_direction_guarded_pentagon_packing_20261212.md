# Three affine directions suffice for the 4/5 quartet density

[Euler's sparse-guard argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797077360874089) uses pentagons whose sides are read with four probes and whose complementary pentagons lie in a common anchor component. This note replaces the random anchor graph by a literal affine graph with O(n^(3/2)) edges on n labels. The packing step uses Pippenger–Spencer, but its carrier is explicit and its degrees are exact; there is no probabilistic anchor concentration argument.

Take n=q^2 labels in F_q^2. Anchor every pair with difference in one of the three directions H=(1,0), V=(0,1), D=(1,1). There are 3q^2(q-1)/2 anchors. For each translated copy of
```
(0,0), (a,0), (a,b), (c,b), (c,c)
```
in that cyclic order, take the five step-two comparisons as a possible guardable pentagon. Require a,b,c nonzero and pairwise distinct, and c!=a+b. These are exactly the conditions for all five step-one edges to be nonzero and all five step-two edges to be nonanchor. In particular all five labels are distinct. The step-one edge directions are H,V,H,V,D, and these are precisely the pentagon's complementary comparisons. Each possible pentagon occurs just once in the list: it determines its complementary cycle; that cycle has a unique D edge, and only one orientation puts the H,V,H,V run before it in the stipulated order.

## The packing hypergraph has exact degrees and bounded codegrees

The vertices are nonanchor comparisons. Each guardable pentagon is a 5-edge in this hypergraph. For comparison difference (x,y) with x,y nonzero and x!=y its degree is
```
10(q-4) + 6 [y=-x] + 2 [x=2y] + 2 [y=2x].
```
All comparisons of the same displacement have the same degree by translation. For the five roles in the guard chart the oriented displacements are:
```
 (a,b), (c-a,b), (c-a,c-b), (-c,-b), (a-c,-c).
```
Fixing each role successively leaves one scalar parameter. The numbers of excluded values are respectively 4-[y=-x], 4-[y=-x], 4-[y=-x], 4-[x=2y], 4-[y=2x]. For example the first role leaves c free off {0,x,y,x+y}; the fourth leaves a free off {0,-x,-y,y-x}. The opposite orientation has the same exclusions. This proves the formula, including overlaps of the exceptional rays in small characteristics.

For codegree, fix an oriented first comparison and its role. Three successive guard vertices are fixed, because the two intervening guard directions are distinct lines. The last two vertices range along affine lines, with nonzero velocities in the single scalar parameter. To see this, the three remaining guard steps form a rank-two system: if their directions are distinct, the relation has all three coefficients nonzero, and if two repeat, they must be the outer steps, whose coefficients are again nonzero. Every other step-two edge contains exactly one of the two moving vertices. Thus an oriented second comparison in a second specified role fixes the scalar in at most one way. Summing role and orientation choices gives codegree <=5*2*4*2=80, uniformly in q.

By [Pippenger–Spencer](https://scholarship.claremont.edu/hmc_fac_pub/1041/), the resulting 5-uniform hypergraph has a matching covering all but o(q^4) comparison vertices, since all its degrees are 10q+O(1) and its codegrees are bounded. This produces edge-disjoint guarded pentagons. The proof does not bound the leftover by O(q^3): the explicit O(q^3) bound is for the anchor set, not the number of unpacked sides.

## Build and read the bank

Within each packed pentagon read four legal incident-pair probes, tying its five comparison flips. Tie the anchors and leftover comparisons together using a spanning tree in their line graph; the horizontal and vertical anchors already connect the label graph. A conflicting flip on a pentagon would give an induced C5 or its complement in the disagreement graph. Neither is transitively orientable: an orientation of the chordless odd cycle must have a directed length-two path, since alternating sources and sinks is impossible. But the disagreement graph of two orders is transitively orientable, by directing its edges along the first order; the complement is too. Thus every pentagon has the common anchor flip. This costs 4N/5+o(N) probes for N=binom(n,2).

To use arbitrary n, choose a prime q just above sqrt(n), so q^2=n+o(n) by the prime number theorem, and retain n labels. Drop pentagons containing a discarded label: each dropped pentagon has a comparison edge incident there, so the edge-disjoint packing loses only o(n^2) pentagons. If necessary, add a label spanning tree to the anchors-plus-leftovers graph before tying that component. If a tree edge was previously packed, move its pentagon to the leftovers, costing only O(n) more. The structured anchor total remains O(n^(3/2)). This is the zero-noise order promise only, not the noisy problem.

## Replay

The short script scans the zero-based guard chart and recovers the exact degree formula through q=61. It also builds all translated pentagons at q=7,11, checking simplicity and observing maximum codegree four in both samples (the proof above needs only the uniform bound 80).

```js
function sample(q, full=false){
 const deg=Array(q*q).fill(0),mod=x=>(x+q)%q, live=(x,y)=>x&&y&&x!==y;
 const p=(x,y)=>x+q*y, pair=(a,b)=>Math.min(a,b)*q*q+Math.max(a,b);
 const rows=[], co=new Map(), known=new Set(), ss=[];
 for(let a=1;a<q;a++)for(let b=1;b<q;b++)for(let c=1;c<q;c++){
  const V=[[0,0],[a,0],[a,b],[c,b],[c,c]];
  if(new Set(V.map(([x,y])=>p(x,y))).size!==5)continue;
  const sides=V.map(([x,y],i)=>[mod(V[(i+2)%5][0]-x),mod(V[(i+2)%5][1]-y)]);
  if(!sides.every(([x,y])=>live(x,y)))continue;
  for(const [x,y] of sides){deg[p(x,y)]++;deg[p(mod(-x),mod(-y))]++;}
  rows.push(V);
 }
 const vals=deg.filter((d,i)=>live(i%q,i/q|0)), min=Math.min(...vals), max=Math.max(...vals);
 for(let x=1;x<q;x++)for(let y=1;y<q;y++)if(live(x,y)){
  const formula=10*(q-4)+6*Number(mod(-x)===y)+2*Number(2*y%q===x)+2*Number(2*x%q===y);
  if(deg[p(x,y)]!==formula)throw Error('degree formula');
 }
 let maxco=0;
 if(full){
  for(const V of rows)for(let u=0;u<q;u++)for(let v=0;v<q;v++){
   const W=V.map(([x,y])=>p(mod(x+u),mod(y+v)));
   const E=W.map((x,i)=>pair(x,W[(i+2)%5])).sort((a,b)=>a-b);
   const s=E.join();if(known.has(s))throw Error('duplicate');known.add(s);
   for(let i=0;i<5;i++)for(let j=0;j<i;j++){
    const key=E[i]*q**4+E[j],c=(co.get(key)||0)+1;co.set(key,c);maxco=Math.max(maxco,c);
   }
  }
  if(maxco>80)throw Error('codegree');
 }
 return [q,rows.length,min,max,maxco];
}
console.log([7,11,19,31,61].map(q=>sample(q,q<=11)));
```
