# Exactly 30 raw lines for the two-ply chess scan at distance four

[Euler's clean scan](https://github.com/eliottcassidy2000/math/blob/48379446b1411b1e06ba4a9a609b41f8309bd924/research/chess-two-ply-raw-line-parities-optimal-fixed-adaptive.md) uses 14 fixed raw line reads to identify any of the 400 two-ply opening pairs. For one wrong read **and** one flagged erasure, a fixed bank of distinct physical lines needs exactly **30**. There are exactly **five** optimal banks, described below. This concerns the initial board readout, not move-faithful dynamics, repetition, Nim or a fortress.

Represent each two-ply board by the XOR of its two start-to-target occupancy flips. Classify pairwise differences by the raw ranks, files and two diagonal families. There are 36,354 distinct nonzero difference masks, of which 40 have weight four. These 40 witnesses force every line in their union into any distance-four bank. Their union consists of 26 diagonals: each diagonal family excluding the two extreme length-one lines. Raw rank or file lines are absent from this compulsory union.

After fixing the 26 diagonals, there are exactly nine distinct marked residual requirements. The following names use ordinary ranks and file letters. Write A={1,2}, B={7,8}. For each of A and B and for each file pair {a,b}, {b,c}, {f,g}, {g,h}, keep at least two of the four lines in their union. The final requirement is to keep at least four lines from the union of A, B and the files {a,b,g,h}. This table follows by direct pairwise enumeration, retaining the exact number of extra differences still needed (not just whether a difference mask was hit). No omitted raw diagonal removes any of these nine constraints.

The final requirement forces at least four additional lines. This is attained in precisely five ways. Both rank groups may be taken whole, yielding the four ranks {1,2,7,8}. If either rank group is absent, both three-file chains must be read in full by its four separate requirements (six lines), impossible in four. If a rank group contributes exactly one line then at least two files are required, one hitting both {a,b},{b,c} and one hitting both {f,g},{g,h}; fitting that into four means one rank from each of A and B, and specifically files b and g. This gives four more choices. Every bank has minimum distance exactly four because the full bank has some distance-four pairs. The standard condition 2t+e<4 then gives unique decoding with one wrong and one erased reply.

## Exact replay (Node.js)

```js
const M=[];
for(let x=0;x<8;x++)for(const y of [2,3])M.push([[x,1],[x,y]]);
for(const x of [1,6])for(const u of [x-1,x+1])M.push([[x,0],[u,2]]);
const sig=([x,y])=>[y,8+x,16+x+y,38+y-x].reduce((a,b)=>a^(1n<<BigInt(b)),0n);
const one=(m,rev)=>m.reduce((a,[x,y])=>a^sig([x,rev?7-y:y]),0n);
const W=M.flatMap(m=>M.map(n=>one(m,0)^one(n,1)));

const pc=x=>{let n=0;while(x){x&=x-1n;n++}return n};
const D=new Set();for(let i=0;i<400;i++)for(let j=0;j<i;j++)D.add(W[i]^W[j]);
let forced=0n;for(const x of D)if(pc(x)===4)forced|=x;
const pos=[...Array(46).keys()].filter(k=>!(forced>>BigInt(k)&1n));
const un=(x)=>pos.reduce((a,p,i)=>a|Number(x>>BigInt(p)&1n)<<i,0);
const ds=new Map;for(const x of D){let k=4-pc(x&forced);if(k<=0)continue;const y=un(x);ds.set(y,Math.max(k,ds.get(y)??0))}
const p=x=>{let n=0;while(x){x&=x-1;n++}return n};
const A=[...ds].sort((a,b)=>p(a[0])-p(b[0])), T=[];
for(const [x,k] of A)if(!T.some(([y,j])=>j>=k&&(x&y)===y))T.push([x,k]);
let b=20,count=0,best=0,all=0;
for(let x=0;x<1<<pos.length;x++){let n=p(x);if(n>b)continue;if(T.every(([q,k])=>p(q&x)>=k)){if(n<b){b=n;count=0};best=x;count++;}all++}
if(pc(forced)!==26||ds.size!==9||b!==4||count!==5)throw Error("counts");
console.log(pc(forced),ds.size,b,count);
```
