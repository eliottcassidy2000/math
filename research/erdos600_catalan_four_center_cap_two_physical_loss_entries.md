# Two exact entries of the physical four-center Catalan loss table

Use the [bounded physical defect cores](https://github.com/eliottcassidy2000/math/commit/3f44b4a046d294eaa3b9e8aa87576b8bf4508fe8) and [the actual subadditive loss table](https://github.com/eliottcassidy2000/math/commit/9c86cc26265f866a501333da2f7a7adc0f9a2bb6). For four centers and page cap two, let the two large-shore widths be 2u,2v, deep in the central chamber, and write s=u+v mod 5. Then
```
s       0     1       2        3       4
loss    0     8/5     ≥11/5    ≥9/5    12/5
```
The two displayed positive equalities are for the **actual graph optimum**. At no nonzero residue can the physical loss be just the fractional part of the LP bound.

## A small necessary integer signature

Use units of 1/10 for loss. The gamma slope is 24/5. Below loss 1.5 there are no isolates or size-one spoke types: even their cheapest incident cross edge costs 1 and a single such contact leaves a deficit of 1.9; two contacts already cost at least 2. Size-four types can only meet size-two types at overlap two in the remaining palette, costing .6 per contact. They need at least two contacts, and with exactly two they lack four spokes' worth of page budget at .1 each, so they cost at least 1.6. Thus only types of size two or three are needed for a lower bound through loss 1.4.

The only admissible atoms in this range are missing pages (cost .7 at a size-two spoke, .3 at a size-three spoke), a size-two/size-two overlap-one edge (cost .4), a size-three/size-three overlap-two edge (cost .2), and a size-two/size-three overlap-two edge (cost 1). Each atom contributes one unit of *removed tight demand* at every involved center spoke. For each tight pair of types X,Y with unique marked center, record their respective unit deficiencies D_X,D_Y. Then the counts n_X,n_Y must satisfy
```
2(n_X−n_Y)=D_X−D_Y.
```
The two orientation graphs are each a subdivided K4 (size-two types are its edges, size-three types are named by their missing center). Check integral potentials on these graphs. A common offset changes the width vector by (6,4) or (4,6), so the parity of each shore and total width mod 5 are invariants of the signature. The necessary check doesn't assume independently chosen atoms are always realizable; it is a relaxation for the lower bound.

Exact enumeration of all atom multisets through cost 14 gives the following nonempty rows (columns are b mod 2, c mod 2, b+c mod 5). There were over 2.4 million tests.
```
loss in tenths    signatures and counts
0                 000:1
8                 111:6
10                000:60
12                104:10, 014:10
```
All other losses through 1.4 are impossible even before enforcing the parity. Since loss differs from γ(b+c) by an integer, imposing even shore widths yields each lower bound in the displayed table.

## Two physical upper bounds

Write h_(v,w) for a nonnegative integer on ordered pairs of different centers, where v and w are the omitted centers of the B3 and C3 types. Install 2h_(v,w) overlap-two contacts between those types, using separate endpoint vertices for each contact. For sufficiently large pools each such endpoint can fill the other spoke slots with tight edges; all unexceptional vertices receive their full page budgets. Tight demands balance by the type equations below, and each list is simple-realizable by the bounded-core degree-list argument.

In the C3 orientation put R_v=Σ_w h_(w,v) and write D_v(w)/2=R_v−h_(w,v), using the center w in the spoke. This says, for the tight edge-type {v,w},
```
n_{vw}=n_v−R_v+h_(w,v)=n_w−R_w+h_(v,w).
```
The other orientation is the transposed calculation; both can choose arbitrary sufficiently large common offsets.

* For h_(v,w)=h_(w,v)=1 on just one pair, the size-three potentials in either orientation are the row sums (total 2), and the size-two potentials sum to 1. The width increment is (3,3) modulo the tight lattice and loss .8. Double the construction to obtain even widths (6,6) modulo the lattice, s=1, and loss 1.6.
* Put h=1 on the three ordered edges leaving one center. In one orientation the size-two potentials are all zero and the size-three potentials sum to 2; in the transposed orientation their sums are 3 and 4 respectively. Thus the increment is (4,5) or its reverse, with loss 1.2. Doubling yields even widths (8,10), s=4, and loss 2.4.

These are genuine graphs; tight contact lists have degrees ≤2 and enough full-degree vertices. Adding arbitrary tight blocks then gives the eventual values in the indicated classes. See the [period lattice and its Catalan-multiple restriction](https://github.com/eliottcassidy2000/math/commit/60e90267072410b1916258a46d1659991e5975db). Neither remaining single-chart entry nor unrestricted #600 is resolved by this calculation.

## Exact lower-bound replay

```js
function compute(limit){
const types=[];const pop=x=>x.toString(2).replaceAll("0","").length;for(let side=0;side<2;side++)for(let m=1;m<16;m++)if([2,3].includes(pop(m)))types.push({side,m,n:pop(m)});const links=[],ports=new Map(),adj=types.map(()=>[]);
for(let i=0;i<10;i++)for(let j=10;j<20;j++){const m=types[i].m&types[j].m;if(pop(m)===1&&types[i].n+types[j].n===5){ports.set(i+":"+m,2*links.length);ports.set(j+":"+m,2*links.length+1);adj[i].push([j,links.length,1]);adj[j].push([i,links.length,-1]);links.push([i,j]);}}
const actions=[];for(let i=0;i<10;i++)for(let j=10;j<20;j++){const m=types[i].m&types[j].m, cnt=pop(m);const w=types[i].n===types[j].n?types[i].n===3&&cnt===2?2:types[i].n===2&&cnt===1?4:types[i].n===2&&cnt===2?18:0:cnt===2?10:0;if(!w)continue;let ps=[];for(let k of [1,2,4,8])if(k&m)ps.push(ports.get(i+":"+k),ports.get(j+":"+k));actions.push([w,ps,[types[i],types[j],m]]);}for(let a=0;a<24;a++)for(let z=0;z<=1;z++)actions.push([types[links[a][z]].n===3?3:7,[2*a+z],[types[links[a][z]],'missing',a,z]]);
actions.sort((a,b)=>a[0]-b[0]);const D=Array(48).fill(0);let tested={},pass={},records={}, W=[];function test(c){tested[c]=(tested[c]||0)+1;for(let l=0;l<24;l++)if((D[2*l]-D[2*l+1])&1)return;const v=Array(20).fill(null);for(let i=0;i<20;i++)if(v[i]===null){v[i]=0;const Q=[i];for(let k=0;k<Q.length;k++){const i=Q[k];for(const [j,l,d] of adj[i]){const x=(D[2*l]-D[2*l+1])/2;const val=v[i]-d*x;if(v[j]!==null&&v[j]!==val)return;if(v[j]===null){v[j]=val;Q.push(j);}}}}const s=v.slice(0,10).reduce((a,b)=>a+b,0),t=v.slice(10).reduce((a,b)=>a+b,0);const k=[((s%2)+2)%2,((t%2)+2)%2,((s+t)%5+5)%5].join("");pass[c]??={};pass[c][k]=(pass[c][k]||0)+1;if(k.startsWith('00')&&!(k in records))records[k]=[c,s,t,W.map(i=>actions[i][2])];}
function rec(i,c){test(c);for(let k=i;k<actions.length;k++){const [w,ps]=actions[k];if(w+c>limit)break;for(let p of ps)D[p]++;W.push(k);rec(k,w+c);W.pop();for(let p of ps)D[p]--;}}rec(0,0);return {tested,pass,records};}
console.log(compute(14));
```
