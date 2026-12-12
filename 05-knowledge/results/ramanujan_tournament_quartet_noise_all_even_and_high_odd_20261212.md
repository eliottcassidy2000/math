# Rooted quartet noise budgets beyond the finite tables

Let n be the number of nonroot labels, N=binom(n,2), and d the desired Hamming separation up to reversal in the total-order fiber. A legal signed rooted-quartet report compares two comparison bits sharing a label, so its graph is a subgraph of L(K_n). An adjacent swap can change any given single comparison bit. Thus every successful bank needs minimum graph degree at least d, hence at least ceil(dN/2) reads. Conversely any legal subgraph with edge connectivity d gives the required distance even for arbitrary comparison bits.

**The lower bound is attained in the following families:**
* Every even d, 2≤d≤2(n−2), at every n≥4.
* Every d≥floor(3n/2−4)+1, through 2(n−2), at every n≥11 (in particular the upper odd range).
* Every odd 3≤d≤(n+1)/2 when n is a prime congruent to 1 modulo 4.
* Every distance d≥2 through the full line-graph degree at the specific orders **21 and 22**, by exact replay. One wrong read needs **315** and **347** reports respectively; two wrong reads need 525 and 578. The noiseless 22-label minimum is not settled here.

This extends [the finite noisy table through 20](https://github.com/eliottcassidy2000/math/commit/7b25e8ff2cd10287062220b9ea0f04d9e8d10ed5). It does not claim the middle odd range at general n.

## Hamilton decompositions and the upper odd range

[Bryant, Herke, Maenhaut and Smith](https://arxiv.org/abs/2012.00988) show that the line graph of an even-regular graph with a Hamilton cycle, or of an odd-regular graph with a Hamiltonian 3-factor, is Hamilton decomposable. Apply this to K_n: in even order, a Hamilton cycle and its antipodal matching give the Hamiltonian 3-factor. Thus L(K_n) has n−2 edge-disjoint Hamilton cycles. Any d/2 of them give the exact bank for even d: each proper cut pays at least two edges per cycle.

For odd d take (d−1)/2 cycles and an alternating edge cover of the remaining comparison vertices from one additional cycle. When N is odd one extra wraparound edge is included, so the selected graph has min degree d and exactly ceil(dN/2) edges. In general that does **not** certify all cuts, but in the upper range the following argument works for every spanning legal graph of minimum degree d.

For a cut with smaller part of size s≤d, the simple graph bound s(d−s+1)≥d suffices. Write B for the unsigned n×N vertex–edge incidence matrix of K_n. Since BBᵀ=(n−2)I+J, the spectral gap of the full line graph Laplacian 2(n−1)I−BᵀB is n. Its s-cut is therefore at least n s(1−s/N). Deleting edges to get the proposed bank removes at most s(2(n−2)−d); hence its cut has size at least
```
f(s)=s(d−n+4)−n s²/N.
```
This is concave. For d≥n−1, f(d)≥d; at N/2 it equals (N/2)(d−3n/2+4). For n≥11 and d≥floor(3n/2−4)+1, this endpoint is at least d: at the threshold the coefficient is 1 for even n and 1/2 for odd n, and N/2 is the slope in d. Thus every cut is large enough.

## Low odd distances from prime difference cycles

Let n be prime and k=(n−1)/2 even. Index comparisons by an origin x and positive difference j=1,...,k: the comparison is {x,x+j} modulo n. Each layer j is a Hamilton cycle on its n comparison vertices by linking consecutive origins in steps of j. At a fixed origin, all comparison vertices share that label, so arbitrary layer-graph edges are legal there.

For odd d≥5 through k+1, use the same h-regular graph on the k layers at each origin, where h=d−2 is odd. Put r=(h−1)/2; link layer distances 1 through r around the cycle, plus the antipodal matching. This graph stays connected after deleting any 2r vertices: its cycle-power part can disconnect only if there are two gaps of at least r deleted consecutive vertices, hence both gaps have exactly r. The antipode of the first vertex in the shorter surviving arc then lies in the longer arc. This proves h-vertex connectivity.

A cut of size below d can split at most floor((d−1)/2)<h layers, since every split layer pays two internal edges. The intact layers all lie on the same side: their layer graph is connected, and any intact layer edge between opposite sides would pay n edges across origins. If ℓ layers are split, choose one vertex off the common side in each. It has at least h−(ℓ−1) cross-layer neighbors in intact layers, in addition to the internal cost of its split cycle. Thus the cut costs at least ℓ(d−ℓ+1)≥d when ℓ≥1, a contradiction.

For d=3 use the two alternating matchings on the k-cycle of layers, each at at least three origins when k≥4. Their union on layers is a cycle, so if no layer splits a cut between intact layers pays at least three edges. If one layer splits, the intact layers form a connected path and lie on the same side; the chosen vertex on the other side pays its matching edge in addition to two cycle edges. For k=2 use the unique matching at every origin and the same argument. Each bank has exactly dN/2 edges.

## Replay

For the finite extension to 21 and 22, take the literal [Cauchy solver at commit 7b25e8f](https://github.com/eliottcassidy2000/math/blob/7b25e8ff2cd10287062220b9ea0f04d9e8d10ed5/05-knowledge/results/cauchy_tournament_rooted_quartet_all_noisy_distances_even_16_18_20261212.md), leave its seed 976127 unchanged, and replace its final driver (starting at `let banks=0`) with:
```js
for(const n of [21,22]){
 const result=solve(n), hi=2*(n-2);
 if(Object.keys(result).length!==hi-1)throw Error("missing distance");
 console.log(n,hi,Object.keys(result).length);
}
// 21 38 37
// 22 40 39
```
As in that solver, each result passes size, legality, uniqueness and every fixed-source unit-capacity cut check. Here is the independent literal prime-layer replay for all stated low odd distances through n=29.

```js

function primeBank(n,d){
 const k=(n-1)/2,h=d-2, z=(a,j)=>a*k+j, E=[];
 for(let a=0;a<n;a++)for(let j=0;j<k;j++)E.push([z(a,j),z((a+j+1)%n,j)]);
 for(let a=0;a<n;a++){
  if(d===3){
   const f=a<3?0:1;
   for(let j=0;j<k;j+=2)E.push([z(a,(j+f)%k),z(a,(j+1+f)%k)]);
  }else{
   const r=(h-1)/2;
   for(let j=0;j<k;j++)for(let t=1;t<=r;t++)E.push([z(a,j),z(a,(j+t)%k)]);
   for(let j=0;j<k/2;j++)E.push([z(a,j),z(a,j+k/2)]);
  }
 }
 return E;
}
function verify(n,d,E){
 const k=(n-1)/2,N=n*k, lab=x=>[Math.floor(x/k),(Math.floor(x/k)+(x%k)+1)%n],
 key=(a,b)=>Math.min(a,b)*N+Math.max(a,b), A=Array.from({length:N},()=>[]);
 if(E.length!==d*N/2||new Set(E.map(([x,y])=>key(x,y))).size!==E.length)throw Error("size");
 for(const [i,[a,b]] of E.entries()){
  if(!lab(a).some(x=>lab(b).includes(x)))throw Error("legality");
  A[a].push([b,2*i]);A[b].push([a,2*i+1]);
 }
 for(let t=1;t<N;t++){
  const C=new Int8Array(2*E.length).fill(1);
  for(let q=0;q<d;q++){
   const P=new Int32Array(N).fill(-1),Q=[0];P[0]=-2;
   for(let i=0;i<Q.length&&P[t]===-1;i++)for(const [v,p] of A[Q[i]])if(C[p]&&P[v]===-1){P[v]=p;Q.push(v);}
   if(P[t]===-1)throw Error("cut");
   for(let x=t;x!==0;){const p=P[x];C[p]--;C[p^1]++;x=E[p>>1][p&1];}
  }
 }
}
for(const n of [5,13,17,29])for(let d=3;d<=(n+1)/2;d+=2)verify(n,d,primeBank(n,d));

```
