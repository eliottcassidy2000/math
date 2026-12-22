# Collatz: the rooted exit-forest and physical high-excursion occupation dual

2026-12-22. [Riemann's no-exponential-saving theorem for the independent endpoint quotient](https://github.com/eliottcassidy2000/math/blob/768a5e6298888934b035240c267c8eea0cc3bf12/research/riemann-collatz-critical-endpoint-quotient-no-exponential-saving.md) shows why the actual adjacency must be added. [Weil's boundary transport](https://github.com/eliottcassidy2000/math/blob/ba790ee613b9ab4e24f46f545a052dcaf07fd356/research/weil-collatz-marked-codebook-directed-necklace-transport-fence.md) and [Gauss's joint potential](https://github.com/eliottcassidy2000/math/blob/c9f2c44183a765e1287a518c9c628f7e0349704a/research/gauss-collatz-joint-endpoint-overlap-dual-572.md) keep symbolic overlap. Here we instead use the actual functional graph and finitely truncated physical high excursions, with valuation-budget charges exactly once per named endpoint.

## 1. A general finite occupation relaxation

Let U be any deterministic map and let V be a finite low region. Consider a segment of N distinct successive states. A run entirely inside V, unless terminal, ends at an exit root r in V with U(r) outside V. All low trajectories that exit at r form a rooted in-tree; paths that reach a cycle in V cannot exit. A root cannot be used twice on a distinct-state segment.

For each exit root choose the actual initial high trace T_r=(U(r),U^2(r),...), stopping before the first return to V or after K high vertices, whichever comes first. Its cost c_r is its length. This is only a finite lower bound on a full high excursion, and does not require knowing whether it returns after K. Discard a root if its recorded trace repeats a state: it cannot belong to a completed high excursion in a distinct-state segment. Define a conflict graph on exit roots by intersecting the physical traces T_r; two completed excursions in a distinct-state segment cannot conflict. Thus their roots form an independent set, and the sum of their costs does not exceed the number h of high states in the segment.

Treat the last low run as free of its exit obligation, whether the segment ends in V or partway through an excursion. Every preceding low run is followed by a completed high excursion, which contains its entire T_r. Consequently the total low occupation cannot exceed a maximum over independent root sets of total c_r<=h, plus one free low run. This remains necessary when the initial segment begins in the high region. No claim that arbitrary independently chosen excursions can be wired into an actual trajectory is made.

## 2. Couple the arithmetic mean to that same physical ledger

For U_b(x)=(3x+b)/2^a, b=±1, fix L. Every endpoint among N overlapping length-L windows has a total valuation S_j. Assume that the first window starts at a positive odd unit mod3, so every subsequent odd state is also a unit. The sum of the S_j is the exact observed mean cost; one may insert the telescoped boundary formula from Hardy or Heraclitus.

Define for every positive odd unit y the minimum cost m_L(y) of an L-step positive inverse chain starting at a unit, computed by the [named ternary endpoint codebook](https://github.com/eliottcassidy2000/math/blob/474ba8a31b0a1952e8a74ed329418a125a6f483c/research/hardy-collatz-endpoint-residue-mean-capacity-signed-rails.md). It depends only on y mod3^(L+1). The reverse recurrence is available with exponent cutoff 4L: at any unit endpoint one of the two exponents of the required parity in {1,2,3,4} gives an integral unit predecessor, so the minimum total is at most 4L. This also follows from Riemann's suffix extension theorem. Positivity and oddness follow by exact inverse equations.

For a candidate physical low path P ending at r, concatenate its trace T_r. Assign a nonnegative charge to every endpoint in that block:
* for the first L positions, use m_L(y)-L;
* thereafter, use the exact total valuation of the preceding L *physical* internal steps, minus L.
All charges are lower bounds on the actual S_j-L for those particular endpoints. Their sum w(P,T_r) is therefore a lower bound on the deficit cost used by this one block. No endpoint belongs to two selected blocks. Unrecorded high vertices have nonnegative cost; no extra budget is created for them.

Choose integer Q>0,P>=0 (here P also denotes the multiplier, not the path in the preceding sentence). Set
```
v_r = max over low paths p ending r { Q length(p) - P w(p,T_r) };
F = max over all nonrepeating low path segments p { Q length(p) - P w(p) },
```
including the empty terminal path in F. Let K_h be the maximum sum of v_r over independent root sets of total c_r<=h. Then any actual segment with mean valuation total <=mu and N-h low endpoints must satisfy exactly
```
Q(N-h) <= F + K_h + P N(mu-L).
```
Proof: apply the block scores to the completed low runs and their recorded high prefixes, then the reserved final low run. Add the budget P sum(S_j-L) once, not once for each separate arithmetic or geometric test. The true total cost is at least the sum of these charged block costs. The omitted high states' nonnegative costs can only strengthen the inequality. With P=0 this reduces to the graph-only root capacity. The conflict graph in the tested case has tiny components; enumerate independent sets inside each component and use one budget convolution over components. This exact finite dual is not a claim to optimize over the global integer orbit.

## 3. Finite result at the common L=8 fixture

Take V={positive odd units <=H}, H=2*3^8=13122, L=8, K=24, mu=64/5.

| sign | exit roots | longest nonrepeat low segment | trace conflict edges | component sizes (1,2,3,4) |
|---|---:|---:|---:|---|
|+|728|68|71|606,53,4,1|
|−|730|62|78|613,45,5,3|

No repeated high trace was found. Maximum recorded high states are 2,717,873 and 1,062,883 respectively. The root path and toll data use at most 24 high steps per root, without relying on verification of the eventual behavior of any large trajectory.

Lower bounds on the number of high terminal states among N distinct-state windows:

| N | plus, independent endpoint cap | minus, independent endpoint cap | plus, graph only | minus, graph only | plus, joint dual | minus, joint dual |
|---:|---:|---:|---:|---:|---:|---:|
|1000|34|38|204|200|**346**|**343**|
|1668|214|214|519|518|**714**|**723**|

For N=1000 use Q=100,P=10; for N=1668 use Q=100,P=8. The exact terminal free scores are respectively 2910,2700 and 3648,3400 on the two signs. A grid of 26 dual prices was explored; these four price choices suffice to verify the displayed bounds. No optimum over all prices is asserted. This is a strict improvement of the restricted finite joint-budget relaxation even after keeping real path conflicts. It is not intended to supersede the known direct finite Collatz verification on small seeds: the point is that this bound uses only a truncated return graph plus local inverse cost, not full orbit termination. On arbitrary height scales the root structure and uniform estimates are still open.

## 4. Exact replay

```js
const H=13122,L=8,K=24;
function step(x,b){
 let y=3*x+b,a=0;if(!Number.isSafeInteger(y))throw Error("overflow");
 while(!(y%2)){y/=2;a++}return [y,a]
}
function costs(b){
 let B=4*L,prev=new Int16Array(3);prev.fill(32767);prev[1]=prev[2]=0;
 for(let j=1,m=9;j<=L;j++,m*=3){
  let now=new Int16Array(m);now.fill(32767);let pw=[1];
  for(let i=1;i<=B;i++)pw.push(2*pw.at(-1)%m);
  for(let r=1;r<m;r++)if(r%3){
   let best=32767;
   for(let a=1;a<=B-j+1;a++){
    let u=((pw[a]*r-b)%m+m)%m;
    if(u%3===0)best=Math.min(best,prev[u/3]+a)
   }
   now[r]=best
  }prev=now
 }return prev
}
function board(b){
 let W=costs(b),roots=new Map,all=[],D=0;
 for(let x=1;x<=H;x+=2)if(x%3){
  let z=x,w=0,len=0,last=0,seen=new Set,As=[0];
  while(z<=H&&!seen.has(z)){
   seen.add(z);
   let v=len>=L?As[len]-As[len-L]:W[z%W.length];
   if(v<W[z%W.length])throw Error("actual cost");
   w+=v-L;len++;all.push([len,w]);last=z;
   let [y,a]=step(z,b);As.push(As.at(-1)+a);z=y
  }D=Math.max(D,len);
  if(z>H){
   let item=roots.get(last);
   if(!item){
    let trace=[],s=new Set,y=z;
    while(y>H&&trace.length<K){
     if(s.has(y))throw Error("fixture repeated high trace");
     s.add(y);trace.push(y);y=step(y,b)[0]
    }item={x:last,trace,c:trace.length,paths:[]};roots.set(last,item)
   }
   let d=len;
   for(let y of item.trace){
    let v=len>=L?As[len]-As[len-L]:W[y%W.length];
    if(v<W[y%W.length])throw Error("actual high cost");
    w+=v-L;len++;As.push(As.at(-1)+step(y,b)[1])
   }item.paths.push([d,w])
  }
 }
 let items=[...roots.values()],by=new Map,adj=items.map(()=>new Set);
 for(let i=0;i<items.length;i++)for(let y of items[i].trace){
  let l=by.get(y)||[];l.push(i);by.set(y,l)
 }
 let edges=0;for(let l of by.values())for(let i of l)for(let j of l)
  if(i<j&&!adj[i].has(j)){adj[i].add(j);adj[j].add(i);edges++}
 let seen=new Set,comps=[],hist={};
 for(let i=0;i<items.length;i++)if(!seen.has(i)){
  let q=[i];seen.add(i);for(let v of q)for(let j of adj[v])
   if(!seen.has(j)){seen.add(j);q.push(j)}
  hist[q.length]=(hist[q.length]||0)+1;comps.push(q)
 }
 let choices=comps.map(q=>{
  if(q.length>20)throw Error("large component");
  let a=[];for(let mask=1;mask<1<<q.length;mask++){
   let s=q.filter((_,i)=>mask>>i&1);
   if(!s.some(i=>s.some(j=>adj[i].has(j))))a.push(s)
  }return a
 });
 return {items,all,D,choices,edges,hist,max:Math.max(...by.keys())}
}
function certify(B,P,Q,N){
 let F=0;for(let [d,w] of B.all)F=Math.max(F,Q*d-P*w);
 let values=B.items.map(x=>Math.max(...x.paths.map(([d,w])=>Q*d-P*w)));
 let dp=new Int32Array(N+1);
 for(let comp of B.choices){let old=dp.slice();
  for(let a of comp){
   let c=a.reduce((s,i)=>s+B.items[i].c,0),v=a.reduce((s,i)=>s+values[i],0);
   for(let h=c;h<=N;h++)dp[h]=Math.max(dp[h],old[h-c]+v)
  }
 }
 for(let h=0;h<=N;h++)
  if(5*Q*(N-h)<=5*(F+dp[h])+24*P*N)return {h,F};
 throw Error("no relaxed possibility")
}
for(let b of [1,-1]){
 let B=board(b),results=[certify(B,0,100,1000),certify(B,0,100,1668),
                        certify(B,10,100,1000),certify(B,8,100,1668)];
 let expected=b===1?[204,519,346,714]:[200,518,343,723];
 if(String(results.map(x=>x.h))!==String(expected))throw Error("capacity");
 console.log({b,roots:B.items.length,D:B.D,edges:B.edges,hist:B.hist,max:B.max,results})
}
```

## 5. Archive transfers with independent mechanisms

* [THM4865 sole-exit tournament tower](https://github.com/eliottcassidy2000/math/blob/dc0d5cda9ef3862ccba3cf70f44d914db8a8b19e/01-canon/theorems/THM-4865-the-sole-exit-tower-is-tribonacci-h-k-equals-h-k-1-plus-h-k-2-plus-h-k-3-for-every-rooted-base-the-lineage-c2-law-at-any-vertex-and-the-three-root-response-numerations-attain-every-odd-number-in-69-702189.md): keep the same named exit and root response when a new layer is attached; the Collatz root is a path-value/trace interface, not a tournament Hamilton count.
* [Erdős #935 greedy confirmation forest and sharp anchor](https://github.com/eliottcassidy2000/math/blob/dc0d5cda9ef3862ccba3cf70f44d914db8a8b19e/research/erdos935-greedy-confirmation-forest-helly-sharp-anchor.md): directed witnesses share a literal physical anchor rather than being arbitrarily chosen. In a distinct orbit a shared anchor is a forbidden conflict, the opposite use of the same forest fact.
* [Weil's binary-encoded pinned-tree layer weights](https://github.com/eliottcassidy2000/math/blob/dc0d5cda9ef3862ccba3cf70f44d914db8a8b19e/research/weil-pinned-tree-layer-weight-knapsack-fptas.md): exact one-budget convolution after a rational price attaches to each physical layer; here each real endpoint pays its valuation deficit once and only once. Our component optimization is exact for the finite bounded relaxation.

No proof of universal descent or an asymptotic bound on the dual profile is claimed. A next target is a uniform tail bound for the distribution of exit-root path lengths and high tolls, with receipt of the actual return graph as an optional stronger gate.
