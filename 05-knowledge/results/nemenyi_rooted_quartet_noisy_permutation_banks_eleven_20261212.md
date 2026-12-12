# Exact rooted-quartet budgets through two errors on eleven labels

[Gauss's cyclic pentagons](https://github.com/eliottcassidy2000/math/commit/c2a654931368cded898b75f3f630ec4c92cbcef0) recover the total order in the all-one determinant fiber from 44 fixed signed rooted-quartet reads. The exact noise budgets on those same eleven nonroot labels are:

| Required minimum report distance | Example guarantee | Minimum reads |
|--:|:--|--:|
| 1 | No errors or erasures | 44 |
| 2 | One known erasure | 55 |
| 3 | One wrong report | 83 |
| 4 | One wrong report and one known erasure | 110 |
| 5 | Two wrong reports | 138 |

A signed root-quartet report is the XOR of two comparison bits whose original label pairs share a vertex, up to a known sign. Global reversal is invisible and is not distinguished. In the usual binary distance criterion, \(d\ge2f+s+1\) suffices and is necessary for \(f\) wrong reads and \(s\) known erasures.

## Lower bound and the pentagon erasure bank

Index comparison variables by edges of \(K_m\), and readers by edges of its line graph. For every variable there are two total orders differing only there: place its two labels next to each other and swap them. The corresponding report distance is exactly that variable's degree in the reader graph. Therefore a bank of distance at least \(d\) requires minimum degree at least \(d\) and at least \(\lceil d\binom m2/2\rceil\) reads.

At \(m=11\), put all five cyclic sensors on each of the eleven comparison pentagons, one more than in each of Gauss's noiseless trees. This is 55 reads. If a difference of two orders is constant on every pentagon, the [forbidden-union certificate](https://github.com/eliottcassidy2000/math/commit/c2a654931368cded898b75f3f630ec4c92cbcef0) shows it must be global zero or global one. Otherwise it splits at least one pentagon, giving at least two changed reports. The degree lower bound gives equality. The promise matters here: this disconnected bank cannot handle all comparison assignments.

## Augment with Euler transitions

For distances three through five the banks below satisfy a stronger certificate: their reader graphs are respectively 3-, 4-, and 5-edge-connected. Thus the upper bounds work for all comparison assignments, not just total orders.

Start with the 55 edges along the eleven pentagons. Write an Euler tour of \(K_{11}\) as its ordered sequence of 55 comparison edges. Consecutive edges in the tour share a label, so pair transitions are legal quartet reports.

* For distance three, add the disjoint transitions \((0,1),(2,3),\ldots,(52,53)\) among tour positions, and add \((54,0)\). There are 28 new readers. The specified tour gives only cross-pentagon links. On contracting pentagons those links have minimum cut five and remain connected after deleting any one pentagon.
* For distance four, use a different Euler tour, adding **all** 55 cyclic transitions, a Hamilton cycle on the comparison variables disjoint from the base readers.
* For distance five, add 28 disjoint-pair-and-wrap transitions from a third tour to this distance-four bank.

The first construction's 3-connectivity can be seen without full max flow. A cut splitting no pentagon is measured by the contracted graph. A cut splitting two pentagons costs at least four base transitions. If only one pentagon splits and the base cut costs two, zero added crossings would put every other pentagon on the same side, since the contracted graph minus the split pentagon is connected. Every variable in the split pentagon has an added link outside it, so this would put all of it on that side too, a contradiction. The replay additionally verifies all three full reader graphs by unit-capacity flows from one vertex to every other vertex. A flow of size \(d\) to each target certifies every nontrivial cut, by choosing a target separated from the source.

### Even distances at all odd orders

For every odd \(m\ge3\) and every even \(2\le d\le2(m-2)\), the same degree lower bound is exact without relying on the small certificates. The line graph of \(K_m\) admits a Hamilton decomposition by the [Hamilton decomposition theorem for line graphs of even-regular Hamiltonian graphs](https://arxiv.org/abs/2012.00988). The union of any \(d/2\) of its edge-disjoint Hamilton cycles uses exactly \(d\binom m2/2\) readers and every cut crosses each cycle at least twice. The adjacent-transposition lower bound still applies even with the order promise. This argument does not give all odd distances or settle the noisy optimum at general even \(m\).

## Exact replay

All tours are literal lists. The verifier checks that the sensors are distinct, legal line-graph edges, and that their graphs have the claimed cuts.

```js
const n=11,base=[0,1,4,2,6],key=(i,j)=>n*Math.min(i,j)+Math.max(i,j);
const C=Array.from({length:n},(_,t)=>base.map(x=>(x+t)%n));
const idx=new Map();
C.forEach((v,c)=>v.forEach((x,i)=>idx.set(key(x,v[(i+1)%5]),c)));
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
function test(tour) {
 const E=tour.slice(0,55).map((x,i)=>key(x,tour[i+1]));
 if(new Set(E).size!==55||tour.length!==56||tour[0]!==tour[55])return null;
 const pairs=Array.from({length:27},(_,i)=>[E[2*i],E[2*i+1]]);
 pairs.push([E[54],E[0]]);
 if(pairs.some(([a,b])=>idx.get(a)===idx.get(b)))return null;
 const a=pairs.map(([x,y])=>[idx.get(x),idx.get(y)]);
 const subsets=Array.from({length:n},()=>0);
 for(const [u,v] of a){subsets[u]|=1<<v;subsets[v]|=1<<u;}
 for(let z=0;z<n;z++){
  let all=((1<<n)-1)^(1<<z),seen=0,w=all&-all;
  while(w){seen|=w;let next=0;for(let j=0;j<n;j++)if(w>>j&1)next|=subsets[j];
   w=next&all&~seen;}
  if(seen!==all)return null;
 }
 let best=Infinity;
 for(let z=1;z<(1<<n)-1;z++)if(z&1){
  let w=0;for(const [u,v] of a)w+=(z>>u&1)^(z>>v&1);
  best=Math.min(best,w);if(w<3)return null;
 }
 return {tour,cut:best,deg:subsets.map(pc),pairs};
}

const all=Array.from(idx.keys()), ix=new Map(all.map((x,i)=>[x,i]));
const ek=(i,j)=>key(i,j);
const sz=(x,y)=>55*Math.min(x,y)+Math.max(x,y);
const B=C.flatMap(v=>v.map((x,i)=>[ix.get(ek(x,v[(i+1)%5])),ix.get(ek(v[(i+1)%5],v[(i+2)%5]))]));
const BKeys=new Set(B.map(([i,j])=>sz(i,j)));
const vars=W=>W.slice(0,55).map((x,i)=>ix.get(ek(x,W[i+1])));
function cyclic(W){const A=vars(W);return A.map((v,i)=>[v,A[(i+1)%55]]);}
function match(W){const A=vars(W);return Array.from({length:28},(_,i)=>[A[i*2],A[(i*2+1)%55]]);}
function available(E,F){
 const keys=F.map(([i,j])=>sz(i,j)), S=new Set(E.map(([i,j])=>sz(i,j)));
 return new Set(keys).size===keys.length&&keys.every(k=>!S.has(k));
}
function minAtLeast(E,d){
 const n=55,N=Array.from({length:n},()=>[]);
 for(const [u,v] of E){N[u].push(v);N[v].push(u);}
 if(N.some(x=>x.length<d))return false;
 for(let t=1;t<n;t++){
   const C=N.map(i=>new Map(i.map(v=>[v,1])));
   for(let a=0;a<d;a++){
    const P=new Int32Array(n).fill(-1),Q=[0];P[0]=0;
    for(let i=0;i<Q.length&&P[t]<0;i++)for(const [u,w] of C[Q[i]])if(w&&P[u]<0){P[u]=Q[i];Q.push(u);}
    if(P[t]<0)return false;
    for(let u=t;u!==0;u=P[u]){
     const v=P[u];C[v].set(u,C[v].get(u)-1);C[u].set(v,C[u].get(v)+1);
    }
   }
 }
 return true;
}

const t3=[0,8,5,7,10,0,5,1,10,8,7,3,4,1,6,10,3,6,7,2,3,0,9,3,5,2,6,5,10,9,8,1,9,6,0,7,1,0,4,5,9,4,8,2,4,10,2,1,3,8,6,4,7,9,2,0],t4=[0,4,6,0,9,6,2,0,10,9,3,6,10,3,7,4,2,5,1,10,7,0,8,2,1,9,7,1,8,6,7,2,3,1,0,5,8,9,4,5,3,4,1,6,5,7,8,10,2,9,5,10,4,8,3,0],t5=[0,4,7,3,8,0,6,3,10,0,5,6,7,2,0,9,4,2,3,5,1,6,9,8,4,6,8,10,5,9,1,7,8,1,2,6,10,4,1,3,4,5,7,10,2,5,8,2,9,3,0,1,10,9,7,0];
const D3=match(t3),D4=cyclic(t4),D5=match(t5);
const isTour=W=>W.length===56&&W[0]===W[55]&&new Set(vars(W)).size===55&&!vars(W).includes(undefined);
if(![t3,t4,t5].every(isTour))throw Error("tour");
if(new Set(B.map(([i,j])=>sz(i,j))).size!==55)throw Error("cycle count");
const banks=[[...B,...D3],[...B,...D4],[...B,...D4,...D5]];
for(let i=0;i<banks.length;i++){
 const G=banks[i],d=i+3;
 if(!available([],G)||!minAtLeast(G,d)||G.length!==Math.ceil(55*d/2))throw Error("bank "+d);
 for(const [u,v] of G){
   const a=[Math.floor(all[u]/11),all[u]%11],b=[Math.floor(all[v]/11),all[v]%11];
   if(!a.some(x=>b.includes(x)))throw Error("not a rooted quartet");
 }
}
console.log({banks:banks.map(x=>x.length),flowChecks:3*54});
```
