# The span-fiber exchange graph: exact fixed reads and a genuine adaptive saving

An exact combinatorial result and a consecutive-prime *measurement* example. It uses the [pinned span-interval theorem](https://github.com/eliottcassidy2000/math/blob/df2c38e533b29930012cfbdb9ab9ed37b8bd88b0/research/gilbreath_pinned_seed_exact_span_interval_20261214.md), [ordered-ideal interpretation](https://github.com/eliottcassidy2000/math/blob/e05fb4a8b8f8a94a3cc2fb9e7cd1734657bd3b3c/research/gilbreath_marked_bridge_span_ideal_lattice_20261214.md), and [the adaptive five-read exhibit with no saving](https://github.com/eliottcassidy2000/math/blob/7701f18098676d3b5928c0fd038dbff23c587d0d/research/gilbreath_bridge_span_count_prefix_sum_transfer_and_adaptive_reads_20261214.md). The example below really does save a read. This concerns reconstruction inside an abstract residue-and-span fiber, not a height-five wall exclusion or a verification of primality of alternative lifts.

## Every two lifts are connected by shortest unit transfers

Let the coordinates x_v range over integers in fixed classes modulo M, subject to individual bounds (pins allowed), difference inequalities x_v−x_u≥w_uv on a finite DAG, and one fixed total S=sum x_v. Here a unit means M. Let x,y be feasible with the same S. If unequal, among coordinates where x<y choose i latest in topological order, and among coordinates where x>y choose j earliest. Raise x_i by M and lower x_j by M. Bounds hold because the move stays coordinatewise between x and y.

An outgoing inequality from i to an unchanged vertex is preserved because that vertex is already at least its value at y. Likewise an incoming inequality to j from an unchanged vertex is preserved because that vertex is at most its value at y. If there is an arrow i→j, its slack at x is at least 2M by feasibility of y, so it too survives. The arrow j→i, when present, only improves. These are all possible adverse changes. This move reduces the L1 distance to y by 2M. Iterating gives a path of length ||x−y||_1/(2M), which is optimal, and never changes coordinates on which x and y agree. In particular this holds after any transcript of coordinate reads has been pinned.

## A graph on coordinates, not on lifts

Join coordinates i,j if *some* feasible lift admits a transfer between them. A prescribed read set determines every lift **iff it is a vertex cover of this graph**. An unhit edge directly supplies a pair of indistinguishable lifts. Conversely, if two different lifts agree on all read coordinates, the shortest-transfer proof finds a first move that touches only unobserved coordinates, hence an unhit edge. Thus the exact nonadaptive cost is the vertex-cover number; after a read, rebuild the exchange graph on that conditional fiber. One may also form the graph of transfers at a *single* lift: its vertex-cover number is a lower bound for any adaptive transcript on that particular lift, which explains the earlier five-read example.

The global graph can be computed without listing the fiber. For each ordered pair (i,j), ask whether x and x+M(e_i−e_j) simultaneously obey all constraints and the same S. Intersect the individual bounds on those two vectors and replace each original edge threshold w_uv by w_uv+M·max(0,d_u−d_v), with d=e_i−e_j. This is another pinned-span instance with the same DAG; round edge thresholds up to the correct residue differences before propagating. The exact span interval decides existence, in linear time per ordered pair for a path. Thus no fiber enumeration is needed to build the graph, though the vertex-cover optimization is a separate problem.

## A real strip with costs four versus three

Take these ten consecutive primes:
```
62971,62981,62983,62987,62989,63029,63031,63059,63067,63073
```
Their half-gaps are (5,1,2,1,20,1,14,4,3). Pin the first three to (5,1,2), retain prime labels mod 12 (half-gaps mod 6), and keep the measured half-span 51. There are exactly 15 lifts. In free-coordinate numbering 1–6, position 1 is forced and the global exchange graph is K5 on positions 2–6. Every fixed read set therefore needs four reads. Yet the following key uses at most three:
- Read 2 first. If it is 2, read 4; only answer 20 there needs a third read, at 5.
- If 2 is 8 or 14, read 3; if ambiguity remains, read 4.
- If 2 is 20, read 3. If 2 is 26 the answer is already determined.

For each possible first query 1–6 the worst optimal residual cost is respectively 3,2,3,2,3,3; the exact adaptive minimum is therefore three. The gaps in the listed prime packet are genuinely consecutive. Alternative lifts only have the required residues, order and total span.

## Replay

```js

function rebuild(a,M,pins,S,limit=400){
 const n=a.length; const out=[],x=[]; const min=a.map(z=>z||M);
 const bound=min.map((_,i)=>min.slice(i+1).reduce((u,v)=>u+v,0));
 const dir=a.slice(1).map((v,i)=>(v-a[i]+30)%3); if(dir.includes(0))return [];
 function rec(i,s){
  if(out.length>limit)return;
  if(i===n){if(s===S)out.push(x.slice());return;}
  let base=pins[i]??min[i], cap=pins[i]??S-bound[i]-s;
  for(let v=base;v<=cap&&v+s+bound[i]<=S;v+=M){
    if(i&&(dir[i-1]===1? v<=x[i-1]:v>=x[i-1]))continue;
    x[i]=v;rec(i+1,s+v);
  }
 }
 rec(0,0);return out;
}
function depths(R,free){
 let n=free.length, fixed=n, win=0;
 for(let m=0;m<1<<n;m++){
  let k=free.filter((_,j)=>m>>j&1);if(k.length>=fixed)continue;
  if(new Set(R.map(x=>k.map(i=>x[i]).join())).size===R.length){fixed=k.length;win=m;}
 }
 const memo=new Map();
 function go(ids,mask){
  if(ids.length<=1)return 0;
  let key=mask+":"+ids.join();if(memo.has(key))return memo.get(key);
  let best=n+1;
  for(let j=0;j<n;j++)if(!(mask>>j&1)){
   const d=new Map();for(let i of ids){const v=R[i][free[j]];if(!d.has(v))d.set(v,[]);d.get(v).push(i);}
   if(d.size<2)continue;
   let w=1+Math.max(...[...d.values()].map(a=>go(a,mask|(1<<j))));
   best=Math.min(w,best);
  }memo.set(key,best);return best;
 }
 return [fixed,go(R.map((_,i)=>i),0),win];
}
const motifs=new Set(["4,5,1","6,5,1","5,1,2","1,5,4","1,5,6","2,1,5"]);
function primes(N){let c=new Uint8Array(N+1),P=[];for(let q=2;q<=N;q++)if(!c[q]){if(q>3)P.push(q);for(let u=q*q;u<=N;u+=q)c[u]=1;}return P;}
function seek(N){
 let p=primes(N),g=p.slice(1).map((x,i)=>(x-p[i])/2),checked=0;
 for(let i=0;i<g.length;i++)if(motifs.has(g.slice(i,i+3).join()))for(let w=6;w<=10&&i+w<=g.length;w++){
  let v=g.slice(i,i+w);if(!v.slice(1).every((z,j)=>Math.abs(z-v[j])%3===1))break;
  let pins={0:v[0],1:v[1],2:v[2]},S=v.reduce((a,b)=>a+b),free=v.map((_,j)=>j).slice(3);
  for(let M of [3,6]){
   const R=rebuild(v.map(x=>x%M),M,pins,S);
   if(R.length<3||R.length>400)continue;checked++;
   const d=depths(R,free);if(d[0]>d[1])return {p:p.slice(i,i+w+1),g:v,M,S,R,d,checked};
  }
 }
 return {checked};
}

const P=primes(100000), i=P.indexOf(62971), p=P.slice(i,i+10);
if(String(p)!=="62971,62981,62983,62987,62989,63029,63031,63059,63067,63073")throw Error(p);
const x=p.slice(1).map((v,i)=>(v-p[i])/2), free=[3,4,5,6,7,8];
const R=rebuild(x.map(v=>v%6),6,{0:5,1:1,2:2},51);
if(R.length!==15||String(depths(R,free).slice(0,2))!=="4,3")throw Error(R);
for(let u of free)for(let v of free)if(v>u){
 const e=R.some(x=>R.some(y=>x[u]!==y[u]&&x.every((z,k)=>k===u||k===v||z===y[k])));
 if(e!==(u>3))throw Error([u,v,e]);
}
```
