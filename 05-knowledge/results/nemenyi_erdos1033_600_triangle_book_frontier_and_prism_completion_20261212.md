# The triangle–book bridge for Erdős #1033 and #600

2026-12-12. [#1033](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/1033.lean) asks for a large sum of degrees on a triangle just above the Mantel edge threshold. [#600](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/600.lean) restricts to graphs where **every** edge has a page and asks about the successive edge thresholds forcing a book of r triangles on an edge. Here are an exact triangle-level dictionary and a dense construction addressing both observables. Neither settles the questions; the #600 fixed-r thresholds and the above-Mantel regime must not be conflated.

## The exact loss between the two reads

For a triangle T, let a_j count outside vertices with exactly j neighbors on T, and let c(e) count common neighbors of an edge e. Direct counting gives
```
Σ_(v in T) d(v) = n + Σ_(e in T) c(e) − a_0 − a_3.
```
A missed vertex contributes a loss; so does a vertex touching all three vertices, because its three book incidences exceed its net degree-sum contribution by one. Thus the excess above n is not just “three times a book.” If b is the maximum book then every triangle has degree sum at most
```
min(n+3b, floor(3(n+b)/2)).
```
The first bound uses the identity. The second adds the three inequalities d(u)+d(v)≤n+c(uv) on the edges of T. In the opposite direction, a triangle with degree sum at least yn forces one of its own edges to have at least (y−1)n/3 pages, and the exact identity strengthens this if the two loss cells are known. Applying the upstream claimed asymptotic constant [y≈1.463877](https://itsdavis.com/solved-conjectures/results/erdos-1033-triangle-degree-sums/) would give about 0.1546n pages by this route alone; it is not an improvement over the classical above-Mantel book bound, nor a resolution of #600.

The inequalities are locally sharp in graphs with **no uncovered edges**, with the one parity exception below. For 2≤b≤n−2 and n≤3b, take a core triangle. Make floor((3b−n)/2) vertices adjacent to all three core vertices, then distribute all remaining vertices among the three two-neighbor page types without exceeding b on a core edge. This is possible since the total residual capacity is 3(b−1−a_3)≥n−3−a_3. Noncore edges have at most two pages. For n≥3b, start with b−1 exclusive pages on each core edge. Additional vertices can be placed in triangle pairs attached only to a single core vertex, or in a 3-vertex path whose three vertices all attach to a single core vertex (every edge then has at most two pages). Thus attain the first bound for every excess that is even or at least three. At the lone surplus n=3b+1, connect that vertex to one core vertex and one existing page through that same core vertex. That page’s edge to the core now has two pages (at most b), and the new two edges are in their new triangle. For b=1, use only the triangle pairs; on even n equality fails since each singleton class must be paired to avoid uncovered edges with book at most one, and an isolated vertex loses just one in the bound.

## Explicit above-Mantel witness: complete every edge of the six-part prism

Let n=6s. Take three top classes A_i and three bottom classes B_i, each of size s, with i modulo 3. Within each of the two layers join each pair of different classes completely, and between layers join A_i completely to B_i only. The underlying prism has 9s² edges. It has book s on the triangle edges, but its vertical edges have no pages and so are inadmissible for #600.

Now add a perfect matching from A_i to B_(i+1) for each i. Then:
- each old vertical edge has two pages (a matched neighbor on either side);
- each old same-layer edge has its s pages in the third class and exactly one matched page in the other layer;
- each added edge has precisely 2s pages, from the two entire neighboring classes.

The resulting graph has n²/4+n/2 edges, every edge is covered, maximum book n/3, and every triangle has degree sum 3n/2+3 because the graph is (3s+1)-regular. The n/3 book is **unavoidable for a proper supergraph on this fixed prism vertex set**: an added internal-class edge already has 3s common neighbors in the prism, and any added off-diagonal cross edge already has 2s. Thus this is an exact monotone completion test: turning the triangle-on-every-edge hypothesis on can double the largest book while the triangle-degree scale stays 3n/2. It also gives the explicit #600 lower example e(6s,2s+1)≥9s²+3s+1 for a growing parameter r, not for fixed r.

The two observables remain genuinely different. In the published [optimized #1033 butterfly](https://woutercvb.github.io/Erdos1033_smalloptimization.pdf), every present edge has a page for large orders, but the outer DE edges already have the whole shared A-class as pages, about 0.427278n. Its triangle degree sum is smaller than the prism completion’s even though its book is larger. This is a concrete reason to track the loss cells and the book distribution, not rank candidate graphs by a single “triangle size.”

## Replay

Explicit witness constructions and prism readouts, with no finite-search inference about the full conjectures.
```js
function counts(A){
 let m=0,b=0,z=Infinity,s=0,types={};
 const n=A.length,d=A.map(r=>r.reduce((a,b)=>a+b,0));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(A[i][j]){
  m++;const same=[];for(let k=0;k<n;k++)if(A[i][k]&&A[j][k]){same.push(k);s=Math.max(s,d[i]+d[j]+d[k]);}
  b=Math.max(b,same.length);z=Math.min(z,same.length);types[same.length]=(types[same.length]??0)+1;
 }
 return {m,b,z,s,types};
}
function prism(t){
 const n=6*t,A=Array.from({length:n},()=>Array(n).fill(0));const add=(i,j)=>{A[i][j]=A[j][i]=1;};
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  const a=i/t|0,b=j/t|0;
  if((a!==b&&(a/3|0)===(b/3|0))||b-a===3)add(i,j);
 }
 for(let i=0;i<3;i++)for(let k=0;k<t;k++)add(i*t+k,(3+(i+1)%3)*t+k);
 return counts(A);
}
function witness(n,b){
 const A=Array.from({length:n},()=>Array(n).fill(0));const add=(i,j)=>{A[i][j]=A[j][i]=1;};
 add(0,1);add(0,2);add(1,2);let k=3;
 if(n<=3*b){
  const h=Math.floor((3*b-n)/2);
  for(let a=0;a<h;a++,k++)for(let i=0;i<3;i++)add(i,k);
  for(const [i,j] of [[0,1],[0,2],[1,2]])for(let a=0;a<b-1-h&&k<n;a++,k++){add(i,k);add(j,k);}
  if(k!==n)throw Error("underfill");
 }else{
  for(const [i,j] of [[0,1],[0,2],[1,2]])for(let a=0;a<b-1;a++,k++){add(i,k);add(j,k);}
  let r=n-k;
  if((r&1)&&b>=2&&r>=3){
   for(let i=0;i<3;i++)add(0,k+i);
   add(k,k+1);add(k+1,k+2);k+=3;r-=3;
  }else if((r&1)&&b>=2){
   add(0,k);add(3,k);k++;r--;
  }
  for(let a=0;a<(r>>1);a++,k+=2){add(0,k);add(0,k+1);add(k,k+1);}
 }
 return counts(A);
}
let checks=0;
for(let n=3;n<=40;n++)for(let b=1;b<=n-2;b++){
 const z=witness(n,b);if(!z)continue;
 const target=Math.min(n+3*b,Math.floor(3*(n+b)/2))-(b===1&&n%2===0?1:0);
 if(z.s!==target||z.b>b||z.z<1)throw Error([n,b,z,target]);checks++;
}
for(let t=1;t<=14;t++){const a=prism(t);if(a.m!==9*t*t+3*t||a.b!==2*t||a.s!==9*t+3||a.z<1)throw Error([t,a]);}
console.log(checks,"frontier witnesses and 14 prism completions");```
