# Two fixed strict comparison bits are optimal at sharp four-gram width

**PROVED, wheel model.** Given a width-13 positive integral half-gap word's pinned four-gap ends and directed four-gram multiset, two fixed binary comparisons recover its first leading-one failure depth:
[
[g_4<g_9],qquad [g_5<g_9].
]
A tie is simply a false answer. One fixed comparison cannot suffice even if it reports three outcomes, by the [two-record obstruction](https://github.com/eliottcassidy2000/math/blob/22941764a9ae2eebdcbfc4c055f83e8b8eea30f2/research/gilbreath-width-thirteen-no-universal-signed-gap-comparison.md). This closes the [fixed 2–3 bracket](https://github.com/eliottcassidy2000/math/blob/a718387ce103ab3438f9fa99abaab6d003eb49ab/research/gilbreath-fourgram-one-record-chosen-comparison-and-fixed-three.md). The record-chosen one-bit budget is a different model.

## Exhaustive reduction without a height cap

Use the standalone replay in the [gap-nine proof](https://github.com/eliottcassidy2000/math/blob/e6fa798d450d25f3fe0f0816e551c183e2e8936b/research/gilbreath-fourgram-gap-nine-and-arbitrary-modulus-blindness.md). Its 12 ordered marked cases are necessary conditions for two tapes with different depths. In every case the labels read at slots 4, 5 and 9 belong to the first six representative classes. The seventh representative, at the last address, is irrelevant to the comparisons and remains a free residue in the wheel screen. When the sixth representative is not already fixed by the first-hit test, call its value x; then every other comparison literal is at most 16. If x>16 its two comparison reports on each tape are exactly those at x=17. That entire open ray is already separated, without needing any additional wheel or height restriction. Test x=1,…,16 under the separate-start wheels, and test the fixed cases; the only equal-report case has x=16 in the exchange of (16,2,4,8) with (x,2,4,8), so the two tapes coincide. Equal reports with different failure depths are therefore impossible.

Append this to that linked replay (the variables S and wheel are defined there):

```js

const C=[[3,8],[4,8]];
const equalReports=(A,B,W)=>C.every(([i,j])=>
  (W[A[i]]<W[A[j]])===(W[B[i]]<W[B[j]]));
const survivors=[];
for(const {A,B,V} of S){
 if([A,B].some(w=>C.some(c=>c.some(i=>w[i]>=6))))throw Error("unexpected free label");
 if(V[5]!==null){
   if(equalReports(A,B,V))survivors.push([A,B,V]);
   continue;
 }
 if(V.slice(0,5).some(v=>v===null||v>16))throw Error("unexpected fixed value");
 const W=V.slice(); W[5]=17;
 if(equalReports(A,B,W))throw Error("unbounded surviving tail");
 for(let x=1;x<=16;x++){
   W[5]=x;
   if(equalReports(A,B,W)&&[3,5,7,11,13,17,19,23].every(p=>wheel(A,B,W,p,false)))
      survivors.push([A,B,W.slice()]);
 }
}
if(survivors.length!==1||survivors[0][2][5]!==16)throw Error("surviving templates");
for(const [A,B,V] of survivors)
 if(A.some((v,i)=>v!==B[i]&&(V[v]===null||V[v]!==V[B[i]])))throw Error("not identical");
```

No claim about realized consecutive-prime windows, wider tapes, or the conjecture anchored at 2 follows.
