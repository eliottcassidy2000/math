# Five extra lanes repair an affine-plane bank against three erasures

This improves the all-nine-CM three-erasure upper bound from [25](https://github.com/eliottcassidy2000/math/blob/53a29aa43054a9b918a53cf03a2319315203f3fc/research/euler-elliptic-nine-cm-three-erasure-cut-bank.md) to 21. Together with the [eighteen-lane obstruction](https://github.com/eliottcassidy2000/math/blob/27598fb40df3481e35ace38cca8fe30d10f5ba4b/research/riemann-elliptic-three-erasure-eighteen-lane-obstruction.md), the current bracket is 19–21.

Write each lane as a binary integer with bit i reporting the sign of named CM character i (1 means nonsplit). Choose the lanes
```
80 134 33 264 322 36 152 1 193 12 256 50 104 277 2 128
16 43 484 395 85
```
The first sixteen come from a basis of nine lines of AG(2,4), as in [Shannon's two-erasure construction](https://github.com/eliottcassidy2000/math/blob/e39b351425036b5448fe0de39c423c1eb3dc76b8/research/shannon-elliptic-two-erasure-sharp-affine-plane-16.md). For this basis the 144 distance-three obstructions were covered by the five added columns: an added column x repairs a witness (i,u) if bit i of x is zero and the binary dot product u·x is one. A greedy cover while varying the named line basis gave the displayed certificate. No claim of optimality among extensions is made.

## Exact verifier

Each projected hyperplane code has distance exactly four. This, and ambient distance at least four, is equivalent to surviving any three erasures by the trace-bank criterion. For the ambient check, each nonzero u has a zero in some coordinate unless u=511. The exception can be tested directly; the code below checks all cases.

```js
const X=[80,134,33,264,322,36,152,1,193,12,256,50,104,277,2,128,16,43,484,395,85];
function parity(x){let b=0;while(x){x&=x-1;b^=1;}return b;}
if(new Set(X).size!==21 || X.some(x=>x<=0||x>=512)) throw Error("bad columns");
const dist = Array.from({length:9},(_,i)=>{
  let d=X.length;
  for(let u=1;u<512;u++)if(!(u>>i&1))
    d=Math.min(d,X.filter(x=>!(x>>i&1)&&parity(x&u)).length);
  return d;
});
let full=21;
for(let u=1;u<512;u++)full=Math.min(full,X.filter(x=>parity(x&u)).length);
if(full<4||dist.some(d=>d!==4))throw Error("erasure failure");
console.log({full,dist});
```

This is exact cofinite trace identifiability, not a finite elliptic rank test.
