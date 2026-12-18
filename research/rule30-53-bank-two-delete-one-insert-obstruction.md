# The 53-read two-lie Rule 30 bank has no two-for-one shortening

This is an exact neighborhood test on the [named 53-read bank](https://github.com/eliottcassidy2000/math/blob/177f3813bdbe8f8f397ad1f3b5c5780ae811a707/research/rule30-two-lie-53-fixed-offsets.md), not a lower bound for all fixed banks. Out of 1378 deletion pairs, 478 do not immediately violate a distance-five witness by deleting two separating coordinates. No one offset can repair any of the 478; the smallest repair list contains 36 phase pairs.

There are 1315 close phase pairs in the replay (296 at distance five); representatives may duplicate an orbit, which does not affect the test. Seven disjoint buckets recover every pair at distance at most six, the only distances that could drop below five after two deletions. For a permitted deletion pair the replacement must separate every distance-five pair hit once and every distance-six pair hit twice.

Replay: use `pop`, phase tape `w`, and packed `lo,hi` from the linked 53-read verifier, with `N=131072,H=65536` and its ordered bank [0,48453,17403,50379,42585,14969,56410,47291,19209,46293,38155,283,13077,52701,583,51808,35504,31126,6298,48987,11198,15185,39473,42696,34053,22281,44258,64970,41319,4102,51207,44501,12240,65437,9714,39520,2862,28914,37461,64598,56525,16163,22886,23642,45389,53589,65218,65339,63646,24300,36170,58956,417]. Append:
```js
let T=new Map();
for(let k=0;k<7;k++){
 const a=Math.floor(53*k/7),b=Math.floor(53*(k+1)/7);
 const head=new Int32Array(1<<(b-a)).fill(-1),next=new Int32Array(N);
 for(let i=N-1;i>=0;i--){
  let z=a>=32?hi[i]>>>(a-32):b<=32?lo[i]>>>a:(lo[i]>>>a)|(hi[i]<<(32-a));
  z&=(1<<(b-a))-1;
  if(i<H)for(let j=head[z];j>=0;j=next[j]){
   const p=lo[i]^lo[j],q=hi[i]^hi[j],d=pop(p)+pop(q);
   if(d<=6){if(d<5)throw Error('old bank');T.set(i*N+j,[i,j,p,q,d]);}
  }
  next[i]=head[z];head[z]=i;
 }
}
const old=new Set(S),bit=(r,a)=> (a<32?r[2]>>>a:r[3]>>>(a-32))&1;
let ok=0,min=Infinity;
for(let a=0;a<53;a++)for(let b=a+1;b<53;b++){
 const C=[];let blocked=false;
 for(const r of T.values()){
  const k=bit(r,a)+bit(r,b);
  if(r[4]===5&&k===2){blocked=true;break;}
  if(r[4]-k===4)C.push(r);
 }
 if(blocked)continue;
 ok++;min=Math.min(min,C.length);
 for(let t=0;t<H;t++)if((!old.has(t)||t===S[a]||t===S[b])&&
   C.every(([i,j])=>w[(i+t)&(N-1)]!==w[(j+t)&(N-1)]))
  throw Error('52-read witness');
}
if(T.size!==1315||[...T.values()].filter(r=>r[4]===5).length!==296||ok!==478||min!==36)
 throw Error('census');
```
