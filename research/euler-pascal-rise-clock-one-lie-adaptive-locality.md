# Silent-error feedback: seven short queries require allowing length four

Use the marked 12-coordinate parity word and 299 bad alternatives from the [fixed distance-three census](https://github.com/eliottcassidy2000/math/blob/2ab29681c2a6723d45fd8b2b1cce6182d43a3da2/research/gilbreath-pascal-rise-clock-one-error-minimum-eight-probes.md). With one silent erroneous reply, no rereads and interval length at most four, the exact adaptive budget is **seven** (fixed budget eight). With length at most three, at least **eight** are needed, and nine suffice. With length ≤2 it is impossible even adaptively: the terminal-only witness differs on at most two physically available queries, so the two possible tapes can always spend one lie apiece to share a transcript. This is about a marked decision, not recovery of all toggles. No assertion is made that seven is optimal if intervals of length five or more are allowed.

For the length-three upper bound use the [nine-query fixed bank of span 18](https://github.com/eliottcassidy2000/math/blob/fcfde4df652ba0def8eb53042b4fecdeef4ea133/research/euler-pascal-rise-clock-noisy-bottleneck-span.md). For the length-four upper and both lower bounds use the following exhaustive search, with E and rows defined as in the fixed-distance census. Each observer query has a known reference answer, so replies are compared to that reference.

```js
const F=(1n<<299n)-1n;
const hits=E.map((_,i)=>rows.reduce((s,r,j)=>s|((r>>BigInt(i)&1n)<<BigInt(j)),0n));
function solve(L,cap){
 const T=E.map((q,i)=>({...q,h:hits[i],u:1n<<BigInt(i)})).filter(q=>q.w<=L),memo=new Map;
 function f(B,C,a,U,b){
  if(!B&&!C)return true;
  if(b<=a+(B?1:0))return false;
  const k=[B,C,a,U,b].join();if(memo.has(k))return memo.get(k);
  let Q=T.filter(q=>!(q.u&U)&&(q.h&(B|C)));
  if(!a&&!B){
   let best=null;
   for(let j=0;j<299;j++)if(C>>BigInt(j)&1n){
    const z=Q.filter(q=>q.h>>BigInt(j)&1n);
    if(!best||best.length>z.length)best=z;
    if(best.length<=1)break;
   }
   Q=best??[];
  }
  for(const {h,u} of Q){
   const V=U|u;
   if(!f(B&~h,(C&~h)|(B&h),a,V,b-1))continue;
   if(a&&!f(B&h,(C&h)|(B&~h),0,V,b-1))continue;
   memo.set(k,true);return true;
  }
  memo.set(k,false);return false;
 }
 return f(F,0n,1,0n,cap);
}
if(solve(3,7)||solve(4,6)||!solve(4,7))throw Error("local adaptive budget");
```
B and C are the bad alternatives that have spent zero or one lie, and a is the marked reference's remaining lie allowance. The cut budget is valid by the common-transcript two-state bound. Queries that exclude no remaining bad tape can be ignored on their reference branch, where they leave the state unchanged. After both sides have spent their lie (a=0, B=0), the remaining problem is ordinary coverage and the solver can reorder to hit the chosen uncovered alternative first. A successful first query at length four is the singleton [2,2]; retaining the successful option at each state yields the full decision tree.

This does not require any exact raw prime-gap observations.
