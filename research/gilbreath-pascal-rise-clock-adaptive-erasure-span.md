# Feedback reduces the one-erasure span from 11 to 7

On the [marked twelve-bit Gilbreath rise-clock word](https://github.com/eliottcassidy2000/math/blob/1bdb970b9cbaf85efab0e213aaf28999e5819c7d/research/gilbreath-pascal-rise-clock-sharp-parity-witnesses.md), certify at least four Pascal toggles using distinct contiguous XOR intervals. One announced erasure is allowed, and its identity is known immediately. Count all attempted queries including an erased query, charging its full span. As before this is a one-sided marked decision, not classification of all positive words.

The adaptive frontier is:

- Four attempts: impossible, even unrestricted XOR (erase one; the remaining three equations have a three-column solution).
- Five attempts: sharp worst-case span **8**. Fixed five-probe banks cost 24.
- Six attempts: sharp worst-case span **7**, globally optimal even with arbitrarily many attempts. The unrestricted fixed optimum is 11.

For five attempts, read [3,3], [4,4], [12,12], [1,2] along the no-erasure branch. On the first erasure replace the suffix of that plan by the following table (inclusive intervals):
```
erased [3,3]   -> [12,12] [2,2] [4,4] [1,3]
erased [4,4]   -> [12,12] [3,4] [1,2]
erased [12,12] -> [11,12] [1,2]
erased [1,2]   -> [1,3]
```
Worst cost 8, or 5 with no erasure. For six attempts, take the singleton plan 1,2,3,4,12. If the erased index is j among 1,2,3,4, read the missing remaining singletons except j and then one pair containing j and an already or subsequently read neighbor. For j=1 or 2 use [1,2], j=3 use [2,3], j=4 use [3,4]. If j=12, read [11,12] instead. In the last case the resulting comparison with the known coordinate 4 still certifies four toggles though it need not recover input 12. Thus the worst-case cost is 7. A mismatching available answer rejects the marked transcript immediately; every accepted transcript excludes all weight-at-most-three alternatives.

## Exact lower bound by state gluing

A state consists of the mask of already excluded bad words, remaining attempts and span, and the one surviving erasure budget. If the queried interval is erased, its mask is not added: one must finish with an ordinary set cover, never rereading the erased interval. With no erasure yet, both the erased and the honest continuation must succeed. Honest observations not adding any exclusion cannot help this decision. After an erasure, a successful query in the past already excludes all bad words that it can exclude, so it never needs to be banned explicitly; only the erased query is banned.

For ordinary cover choose an unexcluded alternative and branch over all affordable queries that exclude it. Any successful cover contains such a query and can be reordered once errors are exhausted. For the adaptive step enumerate all first queries. These recurrences are exhaustive, not greedy. In particular the impossibility at span 6 with at most six attempts excludes it at every attempt budget (each attempt has positive integer span).

This is the online version of three prior ideas: a rooted cut carries a named relation, a Ferrers bank has different cardinality and length costs, and a missed mixed direction should be repaired at the step when the failure is visible rather than reconstructed everywhere. It remains a finite parity witness and does not establish prime adjacency.

```js
for (const [R,want] of [[5,8],[6,7]]) {
const result=(()=>{
const {E,rows,actual}=((()=>{
const pop=x=>{let p=0;while(x){x&=x-1;p++;}return p;};
const pas=y=>Array.from({length:12},(_,i)=>{let v=0;for(let j=i;;j=(j-1)&i){v^=y>>j&1;if(!j)break;}return v<<i;}).reduce((a,b)=>a|b,0);
const actual=pas(2062),bad=Array.from({length:4096},(_,i)=>i).filter(i=>pop(i)<4).map(i=>pas(i)^actual);
const E=[];for(let l=0;l<12;l++)for(let r=l+1;r<=12;r++)E.push({l:l+1,r,w:r-l,m:(1<<r)-(1<<l)});
E.sort((a,b)=>a.w-b.w||a.l-b.l);
const rows=bad.map(u=>E.reduce((s,e,i)=>s|(pop(e.m&u)%2?1n<<BigInt(i):0n),0n));
const keep=rows.filter((r,i)=>!rows.some((q,j)=>i!==j&&(q&r)===q));
return {E,rows,keep,actual};})());
const all=(1n<<299n)-1n;
const hit=E.map((_,i)=>rows.reduce((s,r,j)=>s|((r>>BigInt(i)&1n)<<BigInt(j)),0n));
let calls=0;
const memo=new Map();
function cover(A,r,w,ban){
 if(A===all)return [];
 if(r<=0||w<=0)return null;
 const key=[A,r,w,ban].join(':');if(memo.has(key))return memo.get(key);
 calls++;
 // choose a deficient alternative with the fewest still affordable probes.
 let best=null;
 for(let j=0;j<299;j++)if(!(A>>BigInt(j)&1n)){
  const options=E.map((e,i)=>i).filter(i=>i!==ban&&E[i].w<=w&&(rows[j]>>BigInt(i)&1n));
  if(best===null||options.length<best.length)best=options;
  if(best.length<=1)break;
 }
 for(const i of best){
  const b=cover(A|hit[i],r-1,w-E[i].w,ban);
  if(b!==null){const v=[i,...b];memo.set(key,v);return v;}
 }
 memo.set(key,null);return null;
}
function solve(A,r,w,used){
 if(A===all)return {};
 if(r<=1||w<=1)return null;
 for(let i=0;i<E.length;i++){
  const e=E[i];
  if(e.w>=w)break;
  if(A===(A|hit[i])||used.includes(i))continue;
  const erase=cover(A,r-1,w-e.w,i);if(erase===null)continue;
  const ok=solve(A|hit[i],r-1,w-e.w,[...used,i]);if(ok!==null)return {i,erase,ok};
 }
 return null;
}
let answer=null,front=[];
for(let w=5;w<=12;w++){
 let v=solve(0n,R,w,[]);front.push([w,v!==null,calls]);if(v!==null){answer=v;break;}
}
const show=i=>[E[i].l,E[i].r];
function fmt(v){return v.i===undefined?{}:{q:show(v.i),erase:v.erase.map(show),ok:fmt(v.ok)};}
return {front,answer:answer?fmt(answer):null,calls};
})();
if (result.front.at(-1)[0]!==want || !result.front.at(-1)[1] ||
    result.front.slice(0,-1).some(z=>z[1])) throw Error("frontier");
}
```

[Fixed one-erasure frontier](https://github.com/eliottcassidy2000/math/blob/4d54a9c85c088ab2287437507726a333f67a1bd0/research/gilbreath-pascal-rise-clock-one-erasure-span-frontier.md) · [One wrong-answer locality](https://github.com/eliottcassidy2000/math/blob/fcfde4df652ba0def8eb53042b4fecdeef4ea133/research/euler-pascal-rise-clock-noisy-bottleneck-span.md)
