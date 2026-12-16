# The cap-30 seam needs 20 distinct taps for mixed errors and erasures

Continue [Littlewood's clean and single-error cap-30 seam calculation](https://github.com/eliottcassidy2000/math/blob/bb1c6708e48599c6bfa6bc2d2e9c3f87f237dc98/research/littlewood-gilbreath-wheel128-seam-clean-and-one-lie-read-budgets.md). The 2,048 physical seams form an eleven-dimensional binary code once each depth is encoded relative to its baseline. Distance d means that all combinations of t wrong reports and e flagged erasures are correctable when 2t+e<d.

| Required distance | Optimal fixed physical taps, no rereads | Optimal pooled XORs |
|---:|---:|---:|
| 1 | 11 | 11 |
| 2 | **12** | 12 |
| 3 | 16 | 15 |
| 4 | **20** | 16 |

Thus one lie plus one erasure, or three erasures, needs 20 physical taps. Another lie cannot be corrected even using every distinct depth. At distance four there are exactly **3,326** minimum physical banks, represented by **42** distinct multiplicity profiles of tap masks. Repeated masks at different depths remain distinct physical taps. The inherited distance-four interval needs 50 consecutive taps. Pooled distance four is exactly 16 by extended Hamming: puncturing a code of length 15 and distance 4 would give a length-14 distance-3 code for 2,048 messages, impossible by the sphere bound. For distance two, eleven bits would use the entire binary cube so cannot have distance two; a 12-tap witness is exhibited.

## Exact lower bound and census

Twelve depths are forced because they lie in supports of weight-four codewords of the full physical bank. Any distance-four bank must read every cell of each such support. For each nonzero seam difference, subtract the number of its forced hits from four. The remaining demand is a multicover over the 19 available types of unforced masks, with capacities equal to the available multiplicities. Only 81 componentwise undominated constraints remain. An allocation of seven additional reads can always be checked by enumerating the capacity-respecting multiplicity vectors; there are 199,344 of them, none feasible. Any smaller candidate could be padded to seven, so it is impossible too. Eight extras have 42 feasible profiles. Weight each profile by the product of binomial coefficients of its type capacities and selected counts to count actual depth sets.

```js
const W=[..."12122122111225515212521112212152521511211122121151525111212221211515252555515252555515255551555515555152525555155255515555155555"].map(Number),J=[12,19,31,51,68,77,79,86,103,105,113];
function taps(m){
 let r=W.slice();for(let i=0;i<11;i++)if(m>>i&1){let j=J[i];[r[j],r[j+1]]=[r[j+1],r[j]];}
 let a=4,A=[];for(let t=0;t<=129;t++){
  A.push(a);a=Math.abs(a-6*r[0]);
  r=r.map((x,i)=>Math.abs(x-r[(i+1)%128]));
 }return A;
}
const T=Array.from({length:2048},(_,i)=>taps(i));
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const masks=T[0].map((v,t)=>J.reduce((m,_,i)=>m|(+(T[1<<i][t]!==v)<<i),0));
for(let t=0;t<130;t++)if(new Set(T.map(x=>x[t])).size>2||
 T.some((x,i)=>+(x[t]!==T[0][t])!==(pc(i&masks[t])&1)))throw Error("nonlinear");
if(masks[128]||masks[129])throw Error("late mark");
const good2=[46,52,78,86,93,94,104,110,112,114,120,126];
const good4=[20,30,46,52,77,78,84,86,94,104,106,108,109,110,114,118,120,122,124,126];
const hit=(m,x)=>pc(m&x)%2;
const D=Array.from({length:2047},(_,i)=>masks.flatMap((m,t)=>hit(m,i+1)?[t]:[]));
const dist=(b)=>Math.min(...D.map(s=>b.filter(t=>s.includes(t)).length));
if(dist(good2)!==2||dist(good4)!==4)throw Error("witness");
const P=[...new Set(D.filter(x=>x.length===4).flat())].sort((a,b)=>a-b);
if(P.join()!=="78,94,104,106,108,110,114,118,120,122,124,126")throw Error("forced");
const free=masks.filter((m,t)=>m&&!P.includes(t)), M=[...new Set(free)];
const B=M.map(m=>free.filter(q=>q===m).length);
let R=[];
for(let x=1;x<2048;x++){
 const d=4-P.filter(t=>hit(masks[t],x)).length;
 if(d>0)R.push([d,M.reduce((s,m,i)=>s|(hit(m,x)<<i),0)]);
}
R=R.filter(([d,s],i)=>!R.some(([e,t],j)=>i!==j&&e>=d&&(t&s)===t&&(e>d||s!==t||j<i)));
if(M.length!==19||R.length!==81)throw Error("reduction");
const choose=(n,k)=>k===0?1:choose(n-1,k-1)*n/k;
function count(k){
 let z=new Uint8Array(B.length),n=0,w=0,leaves=0;
 function f(i,left,p){
  if(i===B.length){
   if(left)return;leaves++;
   if(!R.every(([d,s])=>{let x=0;for(let b=s;b;b&=b-1)x+=z[31-Math.clz32(b&-b)];return x>=d;}))return;
   n++;w+=p;return;
  }
  for(let t=0;t<=Math.min(B[i],left);t++){z[i]=t;f(i+1,left-t,p*choose(B[i],t));}
 }
 f(0,k,1);return [leaves,n,w];
}
if(count(7).join()!=="199344,0,0"||count(8).join()!=="498541,42,3326")throw Error("census");
```

The target is the seam only, not the physical tape behind a seam or the prime-2 wall.
