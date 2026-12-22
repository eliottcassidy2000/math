# One-fault split-basin bridges in the actual 6/7 decimal frame

2026-12-22. Extends [Euler's binary-register bridge census](https://github.com/eliottcassidy2000/math/commit/a99f8f36f38feadb7a453d26fa045f76ce1fb6d9) and [Riemann's six split basins](https://github.com/eliottcassidy2000/math/commit/91532a7eb372ebc38756a3924ce4ef0eb0f8e07f). The distinction is crucial: if a baseline-subtracted output digit exceeds 3, adding 6 sends a carry into the next high digit. So a binary-register one-fault bridge need not be a literal one-fault decimal bridge of the same length.

Let M≡1 mod9, C=(M−1)/9. Actual right-to-left multiplication of an input tape with digits 6+b, b binary, has carry 6C+c with 0<=c<=C. The physical next digit and shifted carry are

    t=c+Mb+6,      d=t mod10,      c'=floor(t/10).

The cost is 1[d∉{6,7}]. For comparison the baseline-subtracted recurrence uses t=c+Mb and costs 1[d∉{0,1}]. They agree on clean edges but do not agree on all faulty edges.

**Exact finite theorem.** For all six split basins below 10^9, the minimum cost in the physical 6/7 frame is one in each direction, and the shortest lengths are now equal:

    M          0→C    C→0    physical fault digits forward/reverse
    90818191    12     12    8 / 5
    90819091     8      8    8 / 5
    90918091     8      8    5 / 8
    91818091    12     12    5 / 8
    900891901    9      9    8 / 5
    991890991    9      9    5 / 8

The previous asymmetric 12/22 and 9/20 lengths are correct for the different binary-register fault metric. The physical baseline restores equal shortest lengths at all six examples.

## General complement rule

Under c→C−c and b→1−b, t→10C+13−t. If d∈{4,5,6,7,8,9}, the transformed digit 13−d lies in the same six-symbol alphabet and the next state is exactly C−c'. Thus every path that uses only these digits has an exact complementary path, preserving length and number of outside digits. For d≤3 the transformed digit exceeds 9 and the normalized next carry acquires one extra unit; the complement does not simply conjugate these edges. In particular all one-fault paths whose fault lies in {4,5,8,9} possess literal one-fault opposite-direction partners of the same length. This explains the six cases rather than inferring a universal equality for unrestricted fault paths.

## Exact replay

The constrained shortest path uses (c,number of faults) and complete outgoing transition enumeration; prior Riemann split theorem establishes no clean bridge, and the budget-zero BFS also verifies it in the physical frame. Witness strings are ordinary decimal digits in most-significant-first order. Verify in the original carry chart by M A +6C+c_start = 10^n(6C+c_end)+B.

```js
const rows=[
 [90818191,"777777776677","677867676767","666666667766","766576767676"],
 [90819091,"77777777","67686767","66666666","76757676"],
 [90918091,"77777777","67675767","66666666","76768676"],
 [91818091,"777777776677","676767675667","666666667766","767676768776"],
 [900891901,"777777777","677678677","666666666","766765766"],
 [991890991,"777777777","667567667","666666666","776876776"]
];
function shortest(m,start,target,budget){
 const Q=[[start,0,"",""]],seen=new Set([2*start]);
 for(let i=0;i<Q.length;i++){
  let [c,e,A,B]=Q[i];
  if(c===target)return [A,B];
  for(let b=0;b<2;b++){
   let t=c+m*b+6,d=t%10,n=Math.floor(t/10),f=e+Number(d!==6&&d!==7),key=2*n+f;
   if(f>budget||seen.has(key))continue;
   seen.add(key);Q.push([n,f,(6+b)+A,d+B])
  }
 }
 return null
}
for(const [m,A,B,U,V] of rows){
 const C=(m-1)/9;
 for(const [a,b,s,t] of [[A,B,0,C],[U,V,C,0]]){
  const got=shortest(m,s,t,1);
  if(shortest(m,s,t,0)!==null||!got||got[0].length!==a.length)throw Error("distance");
  if(BigInt(m)*BigInt(a)+BigInt(6*C+s)!==10n**BigInt(a.length)*BigInt(6*C+t)+BigInt(b))throw Error("physical seam");
  if([...b].filter(d=>d!=="6"&&d!=="7").length!==1)throw Error("fault")
 }
 if([...A].map(d=>13-Number(d)).join("")!==U||[...B].map(d=>13-Number(d)).join("")!==V)throw Error("complement")
}
```

## Prior mechanisms

- [Collatz parity-complement denominator bound](https://github.com/eliottcassidy2000/math/blob/3d70cb4dd652ccfd3f155ccc7c8275e17be322e8/research/heraclitus-collatz-complement-denominator-linear-period-bound.md): the symbolic complement preserves the orbit period but physical arithmetic needs the actual denominator. Here we preserve the literal original carry 6C+c, not just the conjugate clean graph.
- [Rule 210 borrow-fiber spectrum](https://github.com/eliottcassidy2000/math/blob/3d70cb4dd652ccfd3f155ccc7c8275e17be322e8/research/rule210-borrow-fiber-poisson-binomial-spectrum.md): normalization reveals a latent borrow event, but does not make the original event indicators independent. In the present deterministic graph the borrow event is exactly d<=3.
- [October converse-merged refinement-error spectrum](https://github.com/eliottcassidy2000/math/blob/3d70cb4dd652ccfd3f155ccc7c8275e17be322e8/05-knowledge/results/session51_structural_errors_relational_packets_20261024/blue-defect-wiring/sources/converse-THEOREM.md): ordinary and converse-merged classes differ, and the true error can descend only after checking that the actual stable-cell structure is preserved. The physical six-symbol fault alphabet is a complement-preserved subgraph; shifting the baseline first changes that subgraph and can change the metric.

No conclusion about pi's own faults; these are exact possible transition costs across the six split carry basins.