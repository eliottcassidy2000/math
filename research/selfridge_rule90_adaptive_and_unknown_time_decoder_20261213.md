# Eight adaptive coordinate reads, and the exact cost of forgetting time

Extend the [24-fixed-coordinate lower bound](https://github.com/eliottcassidy2000/math/commit/af915487667c7723e9bf245b3c808848d69811df) and the [structural decoder at a known round](https://github.com/eliottcassidy2000/math/commit/b104f1d3b22b855f8dbff5e5958fbc3eb5b19c18).

* At every **known** Rule 90 snapshot t≥0 on the 36-site ring, the 144 valid parity seeds can be recovered with exactly eight raw reads in the worst case, when the next coordinate can depend on earlier answers. Greedily split the remaining candidate list as evenly as possible using one coordinate, breaking ties at the least address. The replay certifies depth eight at steps 0,1,…,29; then the whole family repeats with period 28 from step two. A seven-bit binary decision tree has at most 128 leaves, so this is sharp. In particular adaptivity changes the minimum from 24 to eight at time zero.
* If t is **forgotten**, 288 snapshots have one candidate (the two transient levels) and 2,016 have two candidates (all recurrent levels). The recurring aliases are exactly 72 pairs of covers, with their time phases displaced by 14 modulo 28. In each alias pair the classes of the prime-5 guard differ by two modulo four. One bit, the high bit of that class, thus suffices and is necessary for recovery from the full undated snapshot. This is a one-bit arithmetic sidecar on the valid family, not a decoder against arbitrary noncovers.

Both bounds count *named cover addresses*, not arbitrary multipliers that happen to have the same finite word. Fixed probes and adaptive probes are distinct questions. In the unknown-time case even unlimited snapshot probes cannot distinguish true collisions without extra information.

```js
const M=[2,4,3,12,18,36,9], F=(1n<<36n)-1n;
const R=M.map(m=>Array.from({length:m},(_,r)=>{let z=0n;for(let i=r;i<36;i+=m)z|=1n<<BigInt(i);return z;}));
const W=[];
function gen(i,or,xor,labels){if(i<R.length){for(let j=0;j<R[i].length;j++)gen(i+1,or|R[i][j],xor^R[i][j],[...labels,j]);return;}if(or===F)W.push([xor,labels]);}
gen(0,0n,0n,[]);
const step=x=>((x<<1n)&F)^(x>>35n)^(x>>1n)^((x&1n)<<35n);
const pop=x=>{let c=0;while(x){x&=x-1n;c++}return c;};
const stats=W.map(([x])=>x);
const D=[...new Set(stats.flatMap((x,i)=>stats.slice(i+1).map(y=>x^y)))];

// Greedy tree: read the coordinate with the more balanced split, least address on ties.
function depth(A,S) {
  if(S.length===1)return 0;
  let best=null;
  for(let i=0;i<36;i++){
    const z=[],o=[];
    for(const j of S)(A[j]>>BigInt(i)&1n?o:z).push(j);
    if(!z.length||!o.length)continue;
    const m=Math.max(z.length,o.length);
    if(!best||m<best.m)best={i,z,o,m};
  }
  if(!best)throw Error('collision');
  return 1+Math.max(depth(A,best.z),depth(A,best.o));
}
let A=stats, early;
const O=new Map();
for(let t=0;t<30;t++){
  if(t===2)early=A.slice();
  if(depth(A,A.map((_,i)=>i))!==8)throw Error('depth');
  for(let i=0;i<144;i++){
    const mark=O.get(A[i])??[];mark.push([i,t]);O.set(A[i],mark);
  }
  A=A.map(step);
}
if(A.some((x,i)=>x!==early[i]))throw Error('period');
let single=0,double=0;const pairs=new Set();
for(const s of O.values()){
  if(s.length===1){single++;continue;}
  if(s.length!==2)throw Error('multiplicity');
  const [[i,t],[j,u]]=s;
  if(i===j||t<2||u<2||(u-t+28)%28!==14||(W[i][1][1]^W[j][1][1])!==2)throw Error('alias');
  double++;pairs.add([i,j].sort((a,b)=>a-b).join(','));
}
if(single!==288||double!==2016||pairs.size!==72)throw Error('census');

```
