# Fault-tolerant collar budgets for the full time-64 Rule 30 fiber

[Hadamard's full-fiber census](https://github.com/eliottcassidy2000/math/blob/f00985eb71309418f4b0d46b0d0517e063936235/research/hadamard-rule30-full-fiber-ancestor-depth-and-rim-budget.md) supplies all 131,072 mirror edits, their compact inverse prefixes, and physical left-collar disagreement sets; [Euler](https://github.com/eliottcassidy2000/math/blob/e13dcf71f14a8d32995242fb6b37362f155764e1/research/euler-rule30-full-fiber-optimal-collar-bank-census.md) counts the minimum noiseless banks and their logical signatures. Here support feasibility and the time-64 starting data are trusted. Faults affect separately read, named earlier left-collar cells; no reread is allowed. We decide genuine versus rival, not which rival was supplied.

| Compact inverse depth | Minimum disagreement with all collar cells | No faults (distance 1) | One erasure (distance 2) | One error or two erasures (distance 3) | Distance 4 | Two errors or four erasures (distance 5) |
|--:|--:|--:|--:|--:|--:|--:|
| 9 | 2 | 5 | 8 | impossible | impossible | impossible |
| 10 | 3 | 4 | 6 | 9 | impossible | impossible |
| 11 | 5 | 3 | 5 | 7 | 10 | 12 |
| 12 | 11 | 2 | 4 | 6 | 7 | 9 |
| 13 | 29 | 1 | 2 | 3 | 4 | 5 |
| 14 | 68 | 1 | 2 | 3 | 4 | 5 |
| 15 | no rivals | 0 | 0 | 0 | 0 | 0 |

Distance h guarantees distinguishing the genuine trace from the union of rival traces with e errors and s erasures precisely when h>2e+s, by intersecting error balls on the unerased coordinates. This needs every rival disagreement support to be hit h times, not merely once. In particular depth 9 **cannot** handle a wrong read even with every cell, while depth 10 and nine reads suffice. Depth 11 plus twelve reads is the earliest two-error certificate. The depth-8 collar collision in Hadamard's census excludes every fault model there.

For example a nine-read one-error bank at depth 10 is (5,14),(5,15),(6,15),(7,15),(8,14),(9,12),(9,14),(10,6),(10,12), in backward-depth and zero-based left-offset coordinates. Euler's physical/logical distinction matters under faults: repeated signatures on different cells are independent positions in the Hamming model and must not be deduplicated.

## Exact multicover check

The replay preserves Hadamard's inverse enumeration verbatim through its observation extraction, then branches on an unsatisfied rival. If only as many available bits as its deficit remain, all are forced. A greedily chosen family of disjoint remaining rival supports gives a lower bound by adding their individual deficits. Otherwise choose an unmet rival, try one of its available positions in order, and on each branch forbid all earlier positions in that order. Every solution contains some position of the chosen support; its first such position assigns it to a branch. Testing budgets in increasing order certifies the minima.

```js
const {C,witnesses,allMatch}=(()=>{
const N=64,K=16,I=65, n=131, genuine=[new Uint8Array(n)];genuine[0][I]=1;
function step(a){const b=new Uint8Array(n);for(let i=1;i<n-1;i++)b[i]=a[i-1]^(a[i]|a[i+1]);return b;}
for(let t=0;t<N;t++)genuine.push(step(genuine.at(-1)));
function back(x,r){const y=new Uint8Array(n);for(let j=I+r;j>=I-r;j--) {const v=x[j]^(y[j]|y[j+1]);if(j===I-r){if(v)return null;}else y[j-1]=v;}if(y[I-r])return null;return y;}
const C=Array(N+1).fill(0), witnesses=Array.from({length:N+1},()=>[]), allMatch=Array(N+1).fill(0);
for(let mask=0;mask<(1<<17);mask++){
 let x=genuine[N].slice(), marks=0n;for(let j=0;j<17;j++)if(mask>>j&1){x[I+32+j]^=1;x[I-32-j]^=1;}C[0]++;
 for(let k=1;k<=N;k++){x=back(x,N-k+1);if(!x)break;C[k]++;
  for(let j=0;j<K;j++){const i=I-N+k+j;if(x[i]!==genuine[N-k][i])marks|=1n<<BigInt((k-1)*K+j);}
  if(!marks)allMatch[k]++;
  if(mask&&k>=5)witnesses[k].push({mask,marks});
 }
}
return {C,witnesses,allMatch};
})();

const solve=function(w,D,R,timeout=4000){
const rows=w.map(([_,m])=>BigInt(m)), all=(1n<<BigInt(D*16))-1n;
const pop=x=>{let n=0;while(x){x&=x-1n;n++}return n}, pos=x=>x.toString(2).length-1, list=x=>{const a=[];while(x){const b=x&-x;a.push(b);x-=b;}return a};
if(rows.some(r=>pop(r)<R))return {min:null};
let calls=0;
const rec=(left, chosen,avail)=>{
 calls++;
 const live=[];let forced=0n;
 for(const r of rows){const need=R-pop(r&chosen);if(need<=0)continue;const pool=r&avail,c=pop(pool);if(c<need)return null;if(c===need)forced|=pool;live.push([pool,need,c]);}
 if(!live.length)return chosen;if(!left)return null;
 if(forced){const n=pop(forced);return n>left?null:rec(left-n,chosen|forced,avail^forced);}
 live.sort((a,b)=>(a[2]-a[1])-(b[2]-b[1]));
 let pack=0n, demand=0;
 for(const [pool,need] of live){if(!(pool&pack)){pack|=pool;demand+=need;if(demand>left)return null;}}
 const [first,need]=live[0], bits=list(first).map(b=>[b,live.reduce((s,[p])=>s+((p&b)!==0n),0)]).sort((a,b)=>b[1]-a[1]).map(x=>x[0]);
 if(bits[0]&&need>left)return null;
 let rem=avail;
 for(const b of bits){const z=rec(left-1,chosen|b,rem^b);if(z!==null)return z;rem^=b;}
 return null;
};
try{for(let i=R;i<=24;i++){const a=rec(i,0n,all);if(a!==null)return {min:i,bank:list(a).map(b=>[Math.floor(pos(b)/16)+1,pos(b)%16]),calls}}}catch(e){return {error:e.message,calls}}
return {error:"bound",calls}
};
const pop=x=>x.toString(2).replace(/0/g,"").length;
const T=[[9,2,8],[10,2,6],[10,3,9],[11,2,5],[11,3,7],[11,4,10],[11,5,12],
[12,2,4],[12,3,6],[12,4,7],[12,5,9],[13,2,2],[13,3,3],[13,4,4],[13,5,5],
[14,2,2],[14,3,3],[14,4,4],[14,5,5]];
if([9,10,11,12,13,14].map(d=>Math.min(...witnesses[d].map(w=>pop(w.marks)))).join()!=="2,3,5,11,29,68")
 throw Error("full bank distances");
for(const [d,h,m] of T){
 const w=witnesses[d].map(x=>[x.mask,x.marks]), ans=solve(w,d,h);
 if(ans.min!==m)throw Error([d,h,ans.min]);
}
```

This is finite discrimination within the ambient inherited fiber. It is not a claim about the Rule 30 stationary center or the attainable error rate in another readout.
