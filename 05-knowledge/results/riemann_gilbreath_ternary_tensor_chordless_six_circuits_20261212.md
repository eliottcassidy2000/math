# The shortest chordless relations in the ternary tensor block are hexagons

Take the nonzero pure tensors of (F₂²)^⊗s, with the three nonzero factors labeled 0,1,2. This is the ternary tensor block in the top 32 rows of the [depth-123 gap-18 comparison schedule](https://github.com/eliottcassidy2000/math/commit/cd25b856857832997dd82c3442e36913ce69a22a), with s=5. Work with distinct flags, ignoring the twofold physical slot multiplicity. Call a relation chordless if the sum of no pair of its flags is another available pure tensor. Equivalently, every pair of words has Hamming distance at least two.

**For s≥3 the minimum chordless relation has size six. There are exactly 36·binom(s,3)·3^(s−3) at that size, and each has exactly three minimum triangle fillings inside the pure block, each of area six.** In particular the s=5 block has 3,240 such relations. A diagonal-free pentagon in the full schedule cannot be made entirely from this pure block.

## The two-summand dictionary

For distinct pure tensors u,v let k be the number of slots where their factors differ. The number of unordered representations of u+v as two pure tensors is

| Active slots k | Representations |
|---|---:|
| 1 | s |
| 2 | 3 |
| ≥3 | 1 |

Indeed a single-factor flattening has rank two exactly at the differing slots, if there are at least two. All common factors are recovered as the rank-one image lines and can be stripped. In two differing slots the sum is an invertible 2×2 matrix M. For the first factor of a rank-one term choose any nonzero column a. Exactly two row vectors bᵀ have bᵀM⁻¹a=1 and hence make M+abᵀ rank one. There are six ordered choices, or three unordered decompositions. With at least three differing slots, flatten one of them. On the other side the resulting two-dimensional subspace contains exactly two pure nonzero vectors, since their sum differs in at least two slots and is not pure. These force the two summands. Finally a pure target can be split along any one of its s tensor slots, once per slot, using the two other nonzero factors.

Every zero-XOR quartet has **exactly one legal diagonal** in the pure block. There are 3^s·binom(s,2) quartets. To see the count, pair representations of the same sum in two ways. Pure targets give 3^s·binom(s,2) double representations; rank-two targets give six matrices per pair of active slots and common tail, and each matrix contributes three double representations. This second number is twice the first. Divide their sum by three, the number of pairings of a quartet. Any quartet from a rank-two target varies on only two slots, so four points over three symbols force a pair agreeing in one slot, hence a pure diagonal. Thus every quartet has at least one, and the total pure-diagonal count equals the total number of quartets. This exact uniqueness is for the pure tensor block, not the entire comparison schedule, where some quartets have two diagonals.

## Why size six is sharp, and how to cap it

Slice a chordless relation along a slot that varies. If it uses all three symbols in that slot, its three sums of remaining tensors must agree, because 0,1,2 label the three vectors a,b,a+b. If it uses just two symbols, both separate sums must be zero. Two singleton slices would have the same tail, giving a forbidden diagonal. One singleton and a two-term slice also fail: the two-term tail must sum to a pure tensor, causing a legal diagonal inside that slice. If only two symbols occur in a six-term relation, both slices must have size three, and each zero triple is a coordinate line, again forbidden. These observations rule out chordless size five and force every varying-slot split of a chordless size six to have sizes (2,2,2).

The three tail pairs are distinct decompositions of their common sum: a shared tail would itself give a forbidden diagonal. That sum cannot be pure. By the two-summand dictionary it differs in exactly two slots, and the tail pairs must be the three decompositions of an invertible 2×2 matrix. Hence exactly three slots are active. Choose those slots, pin all other factors, choose any of six tail matrices, and assign its three decompositions bijectively to the three slice symbols in the first active slot. This gives 36 patterns per three-slot fiber, and GL₂(F₂) in each slot takes them all to a single representative.

One representative, with three active slots, is
```
000, 110, 021, 211, 122, 202 .
```
A minimum filling is the auxiliary six-cycle
```
100 — 200 — 201 — 221 — 121 — 120 — 100 .
```
Each edge sums to one boundary flag, and the auxiliary flags cancel in pairs. No filling uses fewer than six triangles, since a triangle can meet a chordless boundary in at most one flag. At area six, every triangle must have one boundary flag. Any triangle varying an inactive coordinate creates an auxiliary flag with the same active word as its boundary flag and a changed inactive slot. No triangle at another boundary flag can cancel that auxiliary flag. Thus minimal fillings use only the three active slots. Each boundary flag has exactly three axis choices there, and the 3^6 replay gives exactly three fillings, all auxiliary six-cycles and with no common triangle.

In the actual comparison board a pair sum of two top flags cannot acquire a diagonal from an outside row of smaller Pascal order: its larger (1+S)-adic valuation is preserved by addition. This gives the same area-six lower bound and an in-block witness for the actual board. The number three counts fillings **within** the pure block; it does not exclude additional fillings using outside flags.

## Archive connections

- [Tournament-gate Veronese normal form](https://github.com/eliottcassidy2000/math/commit/04da9cc49ae10242cf7e544495f22424fb757b23) distinguishes generators from minimal relations. Here coordinate triangles generate the binary kernel, yet a minimum no-diagonal relation needs an auxiliary cycle.
- [The random Petersen selector threshold](https://github.com/eliottcassidy2000/math/commit/c103d81677ab85a5682856a37c3c05375c5652e8) uses projective exceptional sets and excludes higher-dimensional alternatives. Here the flattening argument forces every smallest chordless obstruction onto exactly three active factors.
- [Mixed-radix carry and weighted incidence counts](https://github.com/eliottcassidy2000/math/commit/881199de503770a0156774c78973406792ad5565) keeps letter choices independent until there is a genuine carry. Here the three-factor support comes from a shared rank-two tail, not from the repeated physical slot bit.

## Replay

The code checks all pair and quartet counts through five slots, the 36 patterns in one three-slot fiber, and the exact three fillings of the representative.
```js
function tensors(s){
 let z=[[1n,[]]];
 for(let k=0;k<s;k++)z=z.flatMap(([x,w])=>[x,x<<(1n<<BigInt(k)),x^(x<<(1n<<BigInt(k)))].map((u,i)=>[u,[...w,i]]));
 return z;
}
const dh=(a,b)=>a.reduce((s,x,i)=>s+(x!==b[i]),0);
function pairs(s){
 const t=tensors(s),d=new Map();
 for(let i=0;i<t.length;i++)for(let j=i+1;j<t.length;j++){const z=t[i][0]^t[j][0];if(!d.has(z))d.set(z,[]);d.get(z).push([i,j]);}
 const dist={},sz={},examples={};let quart=0,bad=0;
 for(const p of d.values()){
  const k=dh(t[p[0][0]][1],t[p[0][1]][1]);dist[k]??=new Set();dist[k].add(p.length);
  for(let i=0;i<p.length;i++)for(let j=i+1;j<p.length;j++){
   const u=p[i].concat(p[j]);quart++;
   if(u.every((a,i)=>u.slice(i+1).every(b=>dh(t[a][1],t[b][1])>1))){bad++;examples[k]??=u.map(a=>t[a][1]);}
  }
 }
 return {s,h:Object.fromEntries(Object.entries(dist).map(([k,v])=>[k,[...v]])),quart:quart/3,bad:bad/3,examples};
}const T=tensors(3), val=new Map(T.map(([v,w])=>[w.join(""),v]));
const W=["000","110","021","211","122","202"], opts=W.map(w=>Array.from({length:3},(_,i)=>{
 const a="012".split("").filter(z=>z!==w[i]);return a.map(z=>w.slice(0,i)+z+w.slice(i+1));
}));
const F=[];
function cap(i,m,L){
 if(i===W.length){if(m===0n)F.push(L.slice());return;}
 for(const [a,b] of opts[i]){
  const x=BigInt(parseInt(a,3)),y=BigInt(parseInt(b,3));L.push([a,b]);cap(i+1,m^(1n<<x)^(1n<<y),L);L.pop();
 }
}
cap(0,0n,[]);
const masks=W.map(w=>val.get(w));
if(masks.reduce((a,b)=>a^b,0n)!==0n||W.some((w,i)=>W.slice(i+1).some(z=>dh([...w],[...z])<2)))throw Error("not a diagonal-free relation");
if(F.length!==3)throw Error("not three fillings");
for(const edges of F){const adj=new Map();for(const [a,b] of edges){
 if(!adj.has(a))adj.set(a,[]);if(!adj.has(b))adj.set(b,[]);
 adj.get(a).push(b);adj.get(b).push(a);
}
const Q=new Set([edges[0][0]]);for(const a of Q)for(const b of adj.get(a))Q.add(b);
if(Q.size!==6||adj.size!==6||[...adj].some(([a,b])=>b.length!==2))throw Error("not a six-cycle");}

for(let j=1;j<=5;j++){
 const a=pairs(j);
 if(a.quart!==3**j*j*(j-1)/2||a.bad)throw Error("quartets");
 for(const [k,v] of Object.entries(a.h))if(v.length!==1||v[0]!== (Number(k)===1?j:Number(k)===2?3:1))
   throw Error("pair multiplicity");
}
for(let i=0;i<6;i++)if(new Set(F.map(q=>q[i].join(","))).size!==3)throw Error("caps share a triangle");
const tails=tensors(2),g2=new Map();
for(let i=0;i<tails.length;i++)for(let j=i+1;j<tails.length;j++)if(dh(tails[i][1],tails[j][1])===2){
 const z=tails[i][0]^tails[j][0];if(!g2.has(z))g2.set(z,[]);g2.get(z).push([i,j]);
}
const per=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]], Z=new Set();
for(const R of g2.values())for(const p of per){
 const x=p.flatMap((k,i)=>R[k].map(j=>tails[j][1].join("")+i));
 if(x.some((a,i)=>x.slice(i+1).some(b=>dh([...a],[...b])<2)))throw Error("chord");
 if(x.map(w=>val.get(w)).reduce((x,y)=>x^y,0n))throw Error("nonrelation");
 Z.add(x.sort().join(","));
}
if(Z.size!==36)throw Error("six-circuit count");

```
