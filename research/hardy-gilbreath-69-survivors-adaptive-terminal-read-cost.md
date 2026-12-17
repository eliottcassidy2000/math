# Adaptive order saves nine reads on the 69-survivor Gilbreath audit

Use [Hadamard's 69 marked rows and shortest-horizon eight-address bank](https://github.com/eliottcassidy2000/math/blob/43d8f1f24ca8b7565401fca48fba008cb27f0405/research/gilbreath-five-three-free-tail-cores-through-1e16.md), B={2,6,14,30,66,212,216,510}. Each row has at least three wanted sites giving a base-2 compositeness result. Against the all-no pattern and one possibly wrong report, reject only after two yes reports. Read each address at most once; a skipped off-core address supplies no positive evidence. Cost here counts address queries (including an unproductive address), summed across the 69 listed rows with **truthful** transcripts and equal weights. Correctness must still withstand one wrong report.

**Fixed order optimum 202; adaptive optimum 193**, for this particular bank and objective. One optimal fixed order is (2,6,14,30,212,216,66,510). An adaptive optimum opens at 6, then asks 2 after yes and 212 after no. Any branch inconsistent with the truthful rows can continue in arbitrary order until two yes reports or exhaustion. This fallback retains the one-error guarantee, since every row has weight at least three. It also means an address unused on truthful paths is not necessarily dispensable from the fault-tolerant bank. These figures concern the terminal audit only, not the small-prime enumeration, a new cap, or a different bank.

For the optimum, a live state gives the mask U of queried addresses and the mask V of observed yes positions, with |V|≤1. Every row consistent with this truthful transcript pays one for the next read. Minimize that charge plus the costs of the no and yes successors; the latter is zero once there are two yes reports. A transcript with no matching truthful row costs zero in this objective. Two yes reports are necessary on every rejecting transcript because one yes can arise from one lie on the all-no pattern. They suffice on every admissible listed row because the full bank has three or more genuine yes bits. This is the same threshold-versus-read distinction as the other finite atlas audits, now applied to the order of the physical address queries rather than selecting new addresses.

```js
const B=[2,6,14,30,66,212,216,510];
// Bit i means B[i] is a wanted base-2 failure, in Hadamard's OLD-then-new row order.
const rows=[42,124,171,190,199,231,70,173,193,235,15,28,23,155,155,26,30,19,239,99,131,47,239,239,101,239,198,109,135,194,181,246,140,127,52,229,62,19,173,240,198,87,111,14,239,239,169,38,67,70,104,99,225,98,46,110,239,137,37,168,131,164,167,235,47,197,47,239,175];
function pop(n){let k=0;for(;n;n&=n-1)k++;return k;}
if(rows.length!==69||rows.some(n=>pop(n)<3))throw Error("distance");
let fixed=Infinity;
function perm(u,order){
 if(u===255){
  let cost=0;
  for(const r of rows){let hits=0;for(let j=0;j<8;j++)
   if(r>>order[j]&1&&++hits===2){cost+=j+1;break;}}
  fixed=Math.min(fixed,cost);return;
 }
 for(let j=0;j<8;j++)if(!(u>>j&1))perm(u|1<<j,[...order,j]);
}
perm(0,[]);
const memo=new Map();
function dp(u,v){
 const k=u+256*v;
 if(memo.has(k))return memo.get(k);
 const n=rows.filter(r=>(r&u)===v).length;
 if(n===0)return [0,-1];
 let best=[Infinity,-1];
 for(let j=0;j<8;j++)if(!(u>>j&1)){
  const q=u|1<<j, c=n+dp(q,v)[0]+(v?0:dp(q,v|1<<j)[0]);
  if(c<best[0])best=[c,j];
 }
 memo.set(k,best);return best;
}
const [adaptive,j]=dp(0,0);
if(fixed!==202||adaptive!==193||B[j]!==6||
 B[dp(1<<j,0)[1]]!==212||B[dp(1<<j,1<<j)[1]]!==2)throw Error("optimum");
```
