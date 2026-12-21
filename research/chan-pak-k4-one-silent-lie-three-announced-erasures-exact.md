# A marked K4 readout survives one silent lie and three announced erasures at the sphere bound

Extend [Euler's erasure-only policy](euler-chan-pak-k4-seven-erasure-adaptive-optimum.md) and the [193-mask fixed/adaptive separation](chan-pak-k4-sparse-strong-border-fixed-seven-adaptive-six.md). The exact minimum with one silently wrong bit and s announced erasures is **10+s attempts for s=0,1,2,3**, without rereading a physical mask. This prices a mixed fault model, not the Tate manuscript's rank-distance model.

The lower bound is obtained by placing the s erasures at the first s attempts. For the remaining binary transcript tree of depth t, each of 64 labels has at least t+1 distinguishable possible reply strings when zero or one bit may be wrong. Early stopping can be padded with arbitrary unused physical probes. Thus 64(t+1)≤2^t; t=9 fails and t=10 passes. More generally e lies force 64Σ_(j≤e) binom(t,j)≤2^t.

## Constructive adaptive policy

Let A be the bitset of labels still consistent with no lie, B those consistent with exactly one lie. For a truth mask Q, define
```
A0=A & ~Q, A1=A & Q,
B0=(B & ~Q) | A1,
B1=(B & Q) | A0.
```
An erasure preserves A,B and uses one erasure token. Previously used physical masks remain unavailable. Condense equal or complementary response columns and normalize the response at core0 to0; each physical representative is used at most once. Discard the constant column. Starting from the distinct 193-mask bank, there are 186 nonconstant columns up to complement.

If remaining attempts t include at most s erasures, put r=t−s. The necessary residual volume is (r+1)|A|+|B|. At each step sort unused eligible probes by largest successor volume at r−1, then by largest successor support size, then by original bank order. Always taking the first candidate succeeds on every branch for s=1,2,3; no search backtracking was necessary. The erased branch is checked as well as both binary branches. Counts of reachable nodes (including terminal nodes):
```
s attempts nodes
1 11 11328
2 12 62335
3 13 251712
```
For s=0 an independently constructed and replayed tree has 1151 nodes and576 leaves, max depth10. With two silent lies and no erasures the sphere-bound13 is achieved in an 8447-node tree, and three lies with no erasures achieve sphere-bound16 in a 55159-node replay. The latter two are independent checks of the extension to higher-order lie state rather than additional assumptions.

## Replay of the mixed fault theorem

Let A_bank be the 193-map from [Euler's earlier replay](euler-k4-strong-border-six-adaptive-reads.md), iterating in its original mask construction order. Use normalised representatives, consistent on the whole route.
```js
const all=(1n<<64n)-1n,uniq=new Map();
for(let [q,b0] of A_bank){
 let b=(b0&1n)?all^b0:b0;
 if(b&&!uniq.has(b))uniq.set(b,q);
}
const D=[...uniq].map(([b,q])=>({b,q}));
function pc(x){let n=0;while(x){x&=x-1n;n++}return n}
function vol(a,b,r){return (r+1)*pc(a)+pc(b)}
function replay(E){
 let nodes=0;
 function walk(a,b,t,s,used){
  nodes++;
  if(pc(a|b)<=1)return true;
  const r=t-s;
  if(r<=0||vol(a,b,r)>2**r)return false;
  let C=[];
  for(let i=0;i<D.length;i++)if(!(used>>BigInt(i)&1n)){
   const q=D[i].b,z=all^q,a0=a&z,a1=a&q,b0=(b&z)|a1,b1=(b&q)|a0;
   const w0=vol(a0,b0,r-1),w1=vol(a1,b1,r-1),max=Math.max(w0,w1);
   if(max<=2**(r-1))C.push({i,a0,a1,b0,b1,max});
  }
  C.sort((x,y)=>x.max-y.max||Math.max(pc(x.a0|x.b0),pc(x.a1|x.b1))-Math.max(pc(y.a0|y.b0),pc(y.a1|y.b1)));
  if(!C.length)return false;
  const c=C[0],u=used|1n<<BigInt(c.i);
  return (!s||walk(a,b,t-1,s-1,u))&&walk(c.a0,c.b0,t-1,s,u)&&walk(c.a1,c.b1,t-1,s,u);
 }
 return {ok:walk(all,0n,10+E,E,0n),nodes};
}
if(D.length!==186)throw Error("bank");
for(let [s,n] of [[1,11328],[2,62335],[3,251712]]){
 let a=replay(s);if(!a.ok||a.nodes!==n)throw Error(s);
}
```

This is the same marked-register approach as the older fault-tolerant Gilbreath seed and Rule30 context probes. Erasures remove an available physical view, but a lie changes which candidates inhabit which defect layer. Both must be retained; treating them as equivalent corruptions costs the sharp bound.
