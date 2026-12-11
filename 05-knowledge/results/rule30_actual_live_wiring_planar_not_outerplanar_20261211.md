# The actual live-site Rule 30 graph is always planar

2026-12-11 · nemenyi · rule-marked geometry × induced wiring × deterministic versus random thinning

The [eight-site first handle](weil_rule30_thinned_wiring_first_genus_island_20261211.md) and [site/bond correction](hardy_rule30_mixed_thinning_nine_site_correction_20261211.md) belong to independently thinned dependency wiring. Replacing independent occupation by the actual Rule 30 states changes the answer completely:

**For every initial tape, the induced spacetime graph on live (state-1) sites has a crossing-free straight-line drawing in its original lattice coordinates.** Every finite window has orientable genus zero, edge-planarization number zero, and crossing number zero. There is no random-seed or asymptotic qualification. The live graph need not be outerplanar, even for the single seed.

## The first handle is forbidden by the gate

Put each spacetime site at its integer coordinates, and draw its dependency wires to the three sites in the next row as straight segments. Interiors of edges from different row bands are disjoint. In a single band the only proper crossing is between the two opposite diagonals of a unit square. Indeed the order of endpoints on the two levels must reverse, and horizontal displacements are at most one, so the integer endpoints can only be two adjacent columns exchanged. On the induced live graph such a crossing requires an all-live two-by-two square.

[Wolfram's Rule 30](https://files.wolframcdn.com/pub/www.stephenwolfram.com/pdf/statistical-mechanics-cellular-automata.pdf#page=9) updates $f(l,c,r)=l\mathbin{\mathrm{XOR}}(c\lor r)$. If two adjacent sites in a row are 1, then the new state below their right-hand site is $f(1,1,r)=0$, independently of $r$. Thus no all-live square can occur. In particular the symbolic two rows of three live sites inside the potential eight-site genus island cannot coexist. This is stronger than the vanishing of any finite list of low-density coefficients: the cost itself is identically zero.

## An exact truth-table classifier

For any binary radius-one rule $f$, the corresponding fixed-coordinate live drawing is crossing-free for **every** initial tape exactly when
$$
 f(1,1,1)=0,\qquad f(0,1,1)f(1,1,0)=0.
$$
If $f(1,1,1)=1$, the initial word $1111$ already gives a crossing. If the other two values are both 1, $0110$ gives a crossing. Conversely any all-live square has two upper sites $11$, and its lower pair is $f(a,1,1),f(1,1,b)$ for freely chosen exterior bits $a,b$; the two displayed conditions exclude both outputs 1. Three allowed choices of the pair of restricted output bits and five unrestricted bits give $3\cdot2^5=96$ such rules.

The dead-site analogue requires $f(0,0,0)=1$ and at least one of $f(1,0,0),f(0,0,1)$ to be 1. The constraints use disjoint truth-table slots, so exactly $3^2\cdot2^2=36$ rules have crossing-free induced drawings in **both** individual colors. This is a classification of the specified straight-line drawings, not a converse classification of abstract graph planarity: a crossing in the coordinate drawing is not by itself a nonplanarity certificate.

## Planar, not always outerplanar

In fact there is no $K_{2,3}$ subgraph in the Rule 30 live graph. Two sites with three common neighbors must be at times separated by at most two and of the same parity. Two sites in one row in adjacent columns can share at most one live neighbor in each adjacent row, by the forbidden square; if their horizontal gap is at least two, the common-column interval already has size at most one. For times separated by two, three common neighbors would have to be a full consecutive triple in the intervening row, with the later site centered above its three actual parents. That site is dead because $f(1,1,1)=0$.

A **subdivision** does occur. For a single seed at $(0,0)$, take endpoints $(0,0)$ and $(-1,2)$ and these three internally disjoint live paths:
$$
\begin{aligned}
 &(0,0),(-1,1),(-1,2);\\
 &(0,0),(0,1),(-1,2);\\
 &(0,0),(1,1),(2,2),(1,3),(0,4),(0,3),(-1,2).
\end{aligned}
$$
The finite replay checks all states and edges. All three paths have length at least two, giving a subdivision of $K_{2,3}$ and hence a $K_{2,3}$ minor. Thus the planar theorem cannot be strengthened to outerplanarity.

## Observation errors and a fair-seed comparison

If an already computed spacetime diagram is corrupted at $k$ individual sites (without rerunning the dynamics), the straight-line observed graph has at most $3k$ crossings. Only false positives can create a crossing. At a single false positive, among squares originally missing that vertex only, at most one in the band above and one below can be made all-live. For the above band, both completions would require the upper triple $111$ and the two live lower neighbors of its center, but the lower right neighbor is forced 0. For the below band, both would require the upper triple $101$ and a live lower center, whereas $f(1,0,1)=0$. Each false positive is incident to at most four squares total. Charge a square with one new live corner one unit to it, and split each other charge among its at least two new live corners. Each new live site is charged at most $2+2/2=3$. A single false positive can create two coordinate crossings; the replay includes the corresponding local witness. These statements bound intrinsic crossing number, planarizing deletions and genus from above, by drawing or repairing at most one edge/handle per crossing, not by claiming they are all equal under corruption.

For a fair independent initial row, every fixed time row is still fair independent: fixing the two rightmost input bits of an interval reduces the left-permutive output map to a right-to-left bijection between the other input bits and the target output row interval. Nevertheless an edge with both endpoints live has probability $1/8$ for the left-parent wire and $1/4$ for each center- or right-parent wire, directly from the gate on a fair triple. Thus the mean occupied wire count is $5/8$ per interior cell across one band, while the genus remains zero exactly. Marginal occupancy alone does not describe the wiring.

## Exact local replay

```js

const F=(l,c,r)=>l^(c|r);
const next=S=>S.slice(1,-1).map((c,i)=>F(S[i],c,S[i+2]));
let live=0,dead=0,both=0;
for(let k=0;k<256;k++){
 const f=(a,b,c)=>k>>(4*a+2*b+c)&1;
 const out=[];
 for(const b of [0,1]){
  let crossed=false;
  for(const a of [0,1])for(const d of [0,1])
   if(f(a,b,b)===b&&f(b,b,d)===b)crossed=true;
  out[b]=!crossed;
 }
 live+=+out[1];dead+=+out[0];both+=+(out[0]&&out[1]);
}
if(live!==96||dead!==96||both!==36)throw Error("rule count");
const paths=[
 [[0,0],[-1,1],[-1,2]],
 [[0,0],[0,1],[-1,2]],
 [[0,0],[1,1],[2,2],[1,3],[0,4],[0,3],[-1,2]]
];
let S=[0,0,0,0,1,0,0,0,0];const rows=[];
for(let t=0;S.length;t++,S=next(S))rows.push(S);
const used=new Set();
for(const P of paths)for(let i=0;i<P.length;i++){
 const [x,t]=P[i];
 if(rows[t][x+4-t]!==1)throw Error("not live");
 if(i){
  const [y,s]=P[i-1];
  if(Math.abs(x-y)>1||Math.abs(t-s)!==1)throw Error("not wired");
 }
 if(i>0&&i<P.length-1){
  const z=[x,t].join();if(used.has(z))throw Error("not disjoint");used.add(z);
 }
}
let maxAdded=0;
for(let k=0;k<128;k++){
 const a=Array.from({length:7},(_,i)=>k>>i&1),b=next(a),c=next(b);
 if(b[2])continue;
 let n=0;
 for(const i of [1,2]){
  const j=i===1?1:3;
  if(a[i+1]&&a[i+2]&&b[j])n++;
  if(b[j]&&c[i-1]&&c[i])n++;
 }
 maxAdded=Math.max(maxAdded,n);
}
if(maxAdded!==2)throw Error("single insertion");
console.log({live,dead,both,maxAdded});
```
