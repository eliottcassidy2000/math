# A 68-lane two-erasure read, and an exact rooted-tree damage rule

The [56-lane one-erasure read](https://github.com/eliottcassidy2000/math/blob/006be071391ceb27421e0d01dfbda5f281df0b54/research/gilbreath_pascal_single_erasure_56_lanes_and_43_extension_barrier_20261214.md) pays only 25 after losing lanes 8 and 40. A new meet-closed **68-lane** read at the same 84,047 chart pays 45 with no loss and at least **35 after any two lane losses** (1, or 0 also allowed). This is an upper bound, not the optimum. The [51-lane lower bound](https://github.com/eliottcassidy2000/abstract-structures/blob/68b8120ace3a884c01acf44fbfdf18c6b1d9ccc8/abstract-concepts/pascal-erasure-replacement-two-output-repair-bound.md) is specifically for layouts that keep the old 35 lanes. The 68-lane witness does keep those lanes. Each candidate is checked by its own Boolean Möbius matrix, minimizing across all choices of the freed bits, rather than reading actual lost bits or adding independent one-erasure losses.

## A structural damage formula

Suppose a meet-closed lane family Q has rooted-tree Hasse diagram, with the bottom as root (every nonroot node has exactly one lower cover). Allow any observed bucket parity vector a. Along an interval in this poset the Möbius value vanishes beyond a cover: the interval is a chain. Consequently the inverse column of node x is its closed child-star, containing x and its immediate children. In a combination of columns, a node is flipped precisely when exactly one of it and its parent is toggled (for the root, just when the root is toggled).

Give a vertex u weight w_u=2a_u−1, and for a selected set F define

    damage(F) = Σ_(u in Q) w_u · [1_(u in F) XOR 1_(parent(u) in F)],

where the root has an unselected fictitious parent. Over up to e erased reads, the exact worst loss is max_(|F|≤e) damage(F). In particular for a saturated family (all a_u=1) this is

    max_(|F|≤e) [Σ_(x in F)(1+number of children of x) − 2·number of tree edges internal to F].

A tree knapsack computes the first formula by carrying (selected root bit, number selected) at a subtree and charging an edge only when joining the child's result. This takes polynomial work O(|Q|e²); it is exact even if a bucket starts even. Non-tree readsets can have additional Möbius support and are not covered by the tree formula. This is a robustness test for the read-set, not a bound on prime heights.

The following replay checks all one- and two-lane losses of the actual 68-lane read, with free unread input.

```js

const N=8192,L=512,B=8,h=N/L-1,p=[],s=new Uint8Array(110000);
for(let x=2;p.length<N+3;x++)if(!s[x]){p.push(x);for(let j=x*x;j<s.length;j+=x)s[j]=1;}
const b=p.map(x=>((x-1)>>1)&1),lane=new Uint8Array(L);
for(let v=0;v<L;v++) for(let q=h;;q=(q-1)&h){lane[v]^=b[N-q*L-v];if(q===0)break;}
let row=lane.slice();for(let j=1;j<L;j*=2) for(let u=0;u<L;u++)if(u&j)row[u]^=row[u^j];


const initQ=[0,2,8,9,10,24,26,28,30,32,34,40,41,42,56,57,58,72,73,74,104,106,120,122,168,170,184,185,186,187,232,248,249,250,251,252,253,254,255,264,265,280,282,284,286,296,312,313,328,329,504,505,507,508,509,511];
const pc=x=>{let j=0;for(;x;x&=x-1n)j++;return j;};
function score(Q){
 const s=Q.length;let y=0n;const rows=[];
 for(let i=0;i<s;i++){
  let f=1n<<BigInt(i),u=Q[i];for(let j=0;j<i;j++)if((u&Q[j])===Q[j])f^=rows[j];
  rows.push(f);
  let r=lane[u];for(let j=0;j<i;j++)if((u&Q[j])===Q[j])r^=Number((y>>BigInt(j))&1n);
  if(r)y|=1n<<BigInt(i);
 }
 const C=Array(s).fill(0n);
 for(let i=0;i<s;i++)for(let j=0;j<=i;j++)if((rows[i]>>BigInt(j))&1n)C[j]|=1n<<BigInt(i);
 const raw=pc(y),vals=C.map((m,i)=>pc(y^m));let guar=Math.min(raw,...vals),bad=[];
 for(let i=0;i<s;i++)for(let j=i+1;j<s;j++){
  const g=pc(y^C[i]^C[j]);if(g<guar){guar=g;bad=[];}if(g===guar)bad.push([Q[i],Q[j]]);
 }
 return {raw,guar,worst:bad.slice(0,4)};
}

const Q=[0,2,4,6,8,9,10,12,24,26,28,30,32,34,40,41,42,56,57,58,64,66,68,70,72,73,74,96,104,106,120,122,128,136,160,164,168,170,184,185,186,187,232,248,249,250,251,252,253,254,255,264,265,280,282,284,286,296,312,313,328,329,504,505,507,508,509,511];
if(!Q.every(x=>Q.every(y=>Q.includes(x&y))))throw Error("not meet closed");
const v=score(Q);
if(Q.length!==68||v.raw!==45||v.guar!==35)throw Error("two-erasure fixture");
console.log(Q.length,v);
```
