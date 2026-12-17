# The unique two-bit shallow adjacent bank at width thirteen

At sharp width thirteen, [two fixed comparisons between arbitrary raw gaps](https://github.com/eliottcassidy2000/math/blob/e5ef92a42ebe2132dae0b60a1264dff604c21fc3/research/gilbreath-fourgram-classify-all-ten-optimal-fixed-comparison-banks.md) determine the first failure. Suppose instead the sensor can compare only **adjacent operands** in the first three comparison rows. With both ends and the four-gram inventory pinned, **there is still a two-bit fixed bank, and it is unique** if both bits use the convention [right > left]. Its addresses are **(1,6) and (2,6)**, in zero-based (row, left-column) coordinates. One may choose a separating comparison after seeing the record if only one read is desired.

Row 2 is necessary even with adaptive choice: the [span-242 common-wheel record](https://github.com/eliottcassidy2000/math/blob/8d68237881cfd50fde23d87b091e8b0aea7c82f7/research/gilbreath-sharp-fourgram-no-universal-signed-comparison.md#stronger-shallow-read-obstruction) has identical signs, including ties, in rows 0 and 1, but first failures 6 and 4. This is a local observation result in the prime-wheel model, not consecutive-prime realization.

## Upper proof with no gap cap

Start with the [twelve marked depth-changing templates](https://github.com/eliottcassidy2000/math/blob/5e1e3480e582064b4d81a8c0e51fbb7b9a0385/research/gilbreath-width-thirteen-one-record-chosen-comparison.md), which already allow the two words to have separate wheel starts. The two chosen comparisons do not touch the last gap. In the first twelve positions, each template has at most one unfixed label x and all other labels are integers at most sixteen. Thus one variable covers the complete upper proof.

On the ray x≥129 all comparisons through row 2 are stable. Inductively each current entry is affine in x with an integer slope and intercept of absolute value at most 16·2^r, so the next signed difference has intercept of absolute value at most 16·2^(r+1). A nonzero integral slope beats that bound at x≥129, and a zero slope has constant sign. The two selected bits separate every template on the ray without any further wheel checks.

For 1≤x≤128, discard identical prefixes and screen each prefix separately modulo 3, 5 and 7. The two bits distinguish every case left. This final check does not assume that the earlier twelve-template census can itself be reproduced using only the wheels through 7.

## Sharpness and uniqueness

The five explicit common-wheel pairs in the replay eliminate every other two-address bank among the 33 available addresses. This is stronger than only checking the 30 addresses independent of the last gap. A universal singleton would extend to more than one valid pair, so the uniqueness certificate also proves no fixed singleton works in this local sensor model. All five are checked for identical records, differing failure depths, and simultaneous wheel admissibility, including primes through 23; the union contains fewer than 29 offsets.

## Exact replay

The template records below retain the two ordered label words and the pinned values, with zero marking a free label. They are the output of the cited exhaustive template source, not a bounded search over actual half-gaps.

```js
const T=[[[0,1,2,3,4,5,5,5,4,5,5,4,6],[0,1,2,3,4,5,5,4,5,5,5,4,6],[1,2,4,8,6,12,0]],[[0,1,2,3,4,5,5,4,5,5,5,4,6],[0,1,2,3,4,5,5,5,4,5,5,4,6],[1,2,4,8,6,12,0]],[[0,1,2,3,4,3,5,4,3,4,3,4,6],[0,1,2,3,4,3,4,3,5,4,3,4,6],[1,2,4,8,10,12,0]],[[0,1,2,3,4,4,4,5,3,4,4,5,6],[0,1,2,3,4,4,5,3,4,4,4,5,6],[1,2,4,8,6,0,0]],[[0,1,2,3,4,3,4,3,5,3,4,3,6],[0,1,2,3,4,3,5,3,4,3,4,3,6],[1,2,4,8,10,0,0]],[[0,1,2,3,4,4,5,3,4,4,4,5,6],[0,1,2,3,4,4,4,5,3,4,4,5,6],[1,2,4,8,6,10,0]],[[0,1,2,3,4,3,4,3,5,4,3,4,6],[0,1,2,3,4,3,5,4,3,4,3,4,6],[1,2,4,8,10,0,0]],[[0,1,2,3,4,3,4,5,2,3,4,5,6],[0,1,2,3,4,5,2,3,4,3,4,5,6],[1,2,4,8,10,0,0]],[[0,1,2,3,4,1,2,3,5,1,2,3,6],[0,1,2,3,5,1,2,3,4,1,2,3,6],[1,2,4,8,16,0,0]],[[0,1,2,3,4,1,2,3,5,2,3,4,6],[0,1,2,3,5,2,3,4,1,2,3,4,6],[1,2,4,8,16,0,0]],[[0,1,2,3,4,1,2,3,5,3,4,1,6],[0,1,2,3,5,3,4,1,2,3,4,1,6],[1,2,4,8,16,0,0]],[[0,1,2,3,4,1,2,3,5,4,1,2,6],[0,1,2,3,5,4,1,2,3,4,1,2,6],[1,2,4,8,16,0,0]]];
const W=[[[1,2,4,8,16,2,4,8,61,2,4,8,1],[1,2,4,8,61,2,4,8,16,2,4,8,1]],[[1,2,4,8,10,8,10,8,19,8,10,8,4],[1,2,4,8,10,8,19,8,10,8,10,8,4]],[[1,2,4,8,16,2,4,8,22,8,16,2,3],[1,2,4,8,22,8,16,2,4,8,16,2,3]],[[1,2,4,8,6,12,12,12,6,12,12,6,40],[1,2,4,8,6,12,12,6,12,12,12,6,40]],[[1,2,4,8,6,6,6,70,8,6,6,70,3],[1,2,4,8,6,6,70,8,6,6,6,70,3]]];
function report(w){
 const a=w.slice(),s=new Map(),h=[];
 for(let r=0,n=a.length;n;r++,n--){
   h.push(a[0]);
   for(let j=0;j+1<n;j++){const d=a[j+1]-a[j];s.set(r+":"+j,Math.sign(d));a[j]=Math.abs(d);}
 }
 let d=h.findIndex(x=>x!==1);return [s,d<0?w.length:d];
}
function wheel(w,p){
 let x=0;const u=new Set([0]);for(let v of w){x=(x+2*v)%p;u.add(x);}return u.size<p;
}
function bits(s){return [s.get("1:6")>0,s.get("2:6")>0].join();}
for(const [A,B,V] of T){
 const M=new Set([...A.slice(0,12),...B.slice(0,12)].filter(i=>!V[i]));
 if(M.size>1||Math.max(...V)>16)throw Error("template structure");
 for(let x=1;x<=129;x++){
   const u=A.slice(0,12).map(i=>V[i]||x),v=B.slice(0,12).map(i=>V[i]||x);
   if(u.join()===v.join())continue;
   if(x<129&&[3,5,7].some(p=>!wheel(u,p)||!wheel(v,p)))continue;
   if(bits(report(u)[0])===bits(report(v)[0]))throw Error("upper certificate");
 }
}
function record(w){
 return JSON.stringify([w.slice(0,4),w.slice(-4),
   w.slice(3).map((_,i)=>w.slice(i,i+4).join(":")).sort()]);
}
function off(w){let a=[0];for(let x of w)a.push(a.at(-1)+2*x);return a;}
const addresses=[];
for(let r=0;r<3;r++)for(let j=0;j<12-r;j++)addresses.push(r+":"+j);
const separating=[];
for(const [a,b] of W){
 const [s,d]=report(a),[t,e]=report(b),U=new Set([...off(a),...off(b)]);
 if(d===e||record(a)!==record(b)||U.size>=29||
    [2,3,5,7,11,13,17,19,23].some(p=>new Set([...U].map(x=>x%p)).size===p))
   throw Error("lower witness");
 separating.push(new Set(addresses.filter(k=>(s.get(k)>0)!==(t.get(k)>0))));
}
const good=[];
for(let i=0;i<addresses.length;i++)for(let j=i+1;j<addresses.length;j++){
 const a=addresses[i],b=addresses[j];if(separating.every(S=>S.has(a)||S.has(b)))good.push([a,b]);
}
if(JSON.stringify(good)!=='[["1:6","2:6"]]')throw Error(good);
```

The key distinction is between where one may place a sensor and how much it reads. Two local folded comparisons can substitute for two distant raw comparisons, but only after using the extra fold depth.


## One flagged erasure: the unique fixed bank has four adjacent bits

In this same shallow local sensor model, **four** fixed bits are necessary and sufficient to tolerate one flagged erasure. The unique minimum bank is (1,6), (2,2), (2,3), (2,6), all strict [right>left]. The lost address is known and no sensor is reread. For comparison, [two record-chosen folded reads](https://github.com/eliottcassidy2000/math/blob/7955d87e54c8dcf3ddebe9cad34d36644bc95089/research/fermat-gilbreath-width-thirteen-sharp-fold-depth-under-noisy-comparisons.md) already handle one erasure; this result measures the cost of fixing the addresses before seeing the record. Unlike [distinct raw gap comparisons](https://github.com/eliottcassidy2000/math/blob/4a85f5a0c0a14ac575bfedff18b118123d0a8be3/research/gilbreath-fourgram-one-adaptive-signed-comparison.md), folding gives more than one separating local address on the swapped-gap record.

Run the following after the first replay block. A bank tolerates one erasure if every opposite-answer pair differs on at least two of its bits. The same finite-domain and stable-ray certificate proves the upper bound. The first two witnesses already disqualify every bank of size at most three; three extra records leave exactly one four-bank. Moreover one wrong bit is impossible in this shallow sensor model: the first witness differs at only two of the 33 available bits, so an adversary can produce a common corrupted transcript even if all sensors are read.

```js
const bank=["1:6","2:2","2:3","2:6"];
function count(a,b,K){return K.filter(k=>(a.get(k)>0)!==(b.get(k)>0)).length;}
for(const [A,B,V] of T)for(let x=1;x<=129;x++){
 const a=A.slice(0,12).map(i=>V[i]||x),b=B.slice(0,12).map(i=>V[i]||x);
 if(a.join()===b.join()||x<129&&[3,5,7].some(p=>!wheel(a,p)||!wheel(b,p)))continue;
 if(count(report(a)[0],report(b)[0],bank)<2)throw Error("erasure upper");
}
const examples=[[[1,2,4,8,16,2,4,8,61,2,4,8,1],[1,2,4,8,61,2,4,8,16,2,4,8,1]],[[1,2,4,8,10,8,10,8,19,8,10,8,4],[1,2,4,8,10,8,19,8,10,8,10,8,4]],[[1,2,4,8,10,8,10,8,9,10,8,10,3],[1,2,4,8,10,8,9,10,8,10,8,10,3]],[[1,2,4,8,6,6,6,70,8,6,6,70,3],[1,2,4,8,6,6,70,8,6,6,6,70,3]],[[1,2,4,8,16,2,4,8,22,8,16,2,3],[1,2,4,8,22,8,16,2,4,8,16,2,3]]];
const masks=[];
for(const [a,b] of examples){
 const [s,d]=report(a),[t,e]=report(b),U=new Set([...off(a),...off(b)]);
 if(d===e||record(a)!==record(b)||U.size>=29||
    [2,3,5,7,11,13,17,19,23].some(p=>new Set([...U].map(x=>x%p)).size===p))
   throw Error("erasure witness");
 masks.push(new Set(addresses.filter(k=>(s.get(k)>0)!==(t.get(k)>0))));
}
if(masks[0].size!==2)throw Error("wrong-bit lower");
function meet(k,F){
 const out=[];
 function walk(i,A){
  if(A.length===k){if(F.every(S=>A.filter(x=>S.has(x)).length>=2))out.push(A);return;}
  for(let j=i;j<=addresses.length-(k-A.length);j++)walk(j+1,[...A,addresses[j]]);
 }
 walk(0,[]);return out;
}
if(meet(3,masks.slice(0,2)).length||
   JSON.stringify(meet(4,masks))!==JSON.stringify([bank]))throw Error("erasure lower");
```
