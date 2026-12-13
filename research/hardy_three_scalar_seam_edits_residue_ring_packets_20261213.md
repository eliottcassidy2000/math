# Sharp three-edit scalar detection over residue rings

Let R=Z/mZ with m≥3, and colors R^d with d≥2. There are q named rows, equally many of each color, and a known scalar comparison baseline. A nonzero linear form edited at row v adds λ(v−w) to its scalar comparison with w. For detecting a nonempty set of up to three distinct edited rows, the optimal leading fixed-probe rate is
```
                 d(d+2)/(2(d+1)) per row.
```
It is attained exactly when each color occurs a multiple of 2(d+1) times and up to O_(m,d)(1) probes in general. The same lower bound applies to deterministic adaptive detection. This extends [Cauchy's binary three-edit bank](https://github.com/eliottcassidy2000/math/blob/e01c0ab48c9544950fff960062bf3c16e465016a/research/cauchy_additive_seam_three_transverse_edits_exact_probe_bank_20261213.md); it is not a statement about arbitrary zero/nonzero flags or about recovering all the forms.

## Lower bound: work modulo a prime first

As in the [two-edit residue-ring argument](https://github.com/eliottcassidy2000/math/commit/b8d970a9ce613b1d9e70fb5eb7ea89360473697a), the star of each vertex must span modulo every prime p dividing m, or a form mod p lifts by multiplying by m/p to an invisible ring form. A vertex of degree d has a basis star mod p and can isolate each of its incident edges with any prescribed residue on that edge. In particular two such low vertices cannot be adjacent. At degree d+1 the local responses mod p form a codimension-one subspace. If two incident edges go to low vertices, the two-dimensional coordinate subspace supported on those edges meets the response space nontrivially. Make the central edit with this response and at most two low edits with opposite responses on those edges. Multiplying the forms by m/p gives a nonempty invisible set over R. Thus a degree-(d+1) vertex has at most one low neighbor.

Writing D for the degree of a nonlow vertex and l for its low neighbors, D≥d+1−1/(d+1)+l/(d+1). At degree d+1 this was just proved; at higher degree use l≤D. Sum and use the d incidences per low vertex to get total degree at least q(d+1−1/(d+1)). For deterministic adaptive detection, apply this to the fixed queries on the unchanged transcript.

## Construction: two sheets replace each cube

Let c_0,…,c_d be a basis and its sum. Make types L and H_i (1≤i≤d), with two sheets numbered 0 and 1 for each type, one row of each color in each sheet. Use these edges:
- L^σ(x) to H_i^σ(x+c_i), for both sheets and every i;
- H_i^0(x) to H_i^1(x+c_j) for every j≠i, including j=0.

A low star sees a signed basis; a high star sees the full circuit with some signs reversed. Its unit relation forbids singleton changes over R. Each high row has exactly one low neighbor. The queried graph is bipartite: put all H^0 and L^1 on one side, all H^1 and L^0 on the other. This keeps degree d inside each high type, even when a single-sheet shift by c_j has odd order.

Any invisible edit set would have to route every nonzero incident change to another edited row, canceling there. On at most three vertices each low edit therefore needs at least one edited neighbor and each high edit at least two. No high vertex has two low neighbors, low vertices are independent, and a triangle-free graph on at most three vertices has at most one degree-two vertex. These facts rule out every configuration. Per color the packet has 2(d+1) rows and d(d+2) edges, as required. For leftovers, a single-sheet Cayley bank with shifts ±c_j has at least four changed edges for any nonzero star response: the unit circuit forces at least two nonzero c_j values and each sign gives a distinct queried neighbor when m≥3. Such a bank detects up to three edits and costs a bounded additive correction for fixed m,d.

The construction uses actual signed scalar differences. Sums of flag changes do not obey the cancellation argument.

## Exact small controls

Check the packet directions and triangle-free property over moduli 3,4,6 with d=2. For each row, enumerate each nonzero form; every change support meets the stated minimum.

```js
for(const m of [3,4,6]){
 const mod=x=>(x%m+m)%m,C=[[1,1],[1,0],[0,1]];
 const X=Array.from({length:m*m},(_,i)=>[i%m,Math.floor(i/m)]);
 const id=(type,s,[a,b])=>(2*type+s)*m*m+a+m*b;
 const g=Array.from({length:6*m*m},()=>new Map());
 function add(u,v,c){if(g[u].has(v))throw Error("duplicate");g[u].set(v,c);g[v].set(u,c.map(a=>-a));}
 for(const x of X)for(let i=1;i<=2;i++){
  for(let s=0;s<2;s++)add(id(0,s,x),id(i,s,x.map((a,k)=>mod(a+C[i][k]))),C[i]);
  for(let j=0;j<3;j++)if(j!==i)add(id(i,0,x),id(i,1,x.map((a,k)=>mod(a+C[j][k]))),C[j]);
 }
 let e=0;
 for(let u=0;u<g.length;u++){
  const low=u<2*m*m;if(g[u].size!==(low?2:3))throw Error("degree");
  e+=g[u].size;
  for(const v of g[u].keys())for(const w of g[v].keys())if(g[u].has(w))throw Error("triangle");
  for(const [a,b] of X.slice(1)){
   const support=[...g[u].values()].filter(([x,y])=>mod(a*x+b*y)).length;
   if(support<(low?1:2))throw Error("star support");
  }
 }
 if(e!==16*m*m)throw Error("budget");
 console.log({m,rows:g.length,edges:e/2});
}
```
