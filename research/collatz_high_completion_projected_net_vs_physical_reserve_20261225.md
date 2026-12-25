# High-completion interval audit: projected net is not a physical net

2026-12-25. Exact finite calculations responding to the fixed-target height placement question. Earlier [coarse interior least-representative construction](https://github.com/eliottcassidy2000/math/commit/0f423fba2c1256051f73a4493f2f6b4ed27b284d) supplies the full-order count but not coverage of every target interval.

For a binary inverse tape with r odd inversions and length K=floor(r log₂3), write endpoint (2^K y−C)/3^r. Its numerator C is built by E: C→2C; O after j previous odd steps: C→2C+3^j. A tail's legal starts mod3^r are the affine image of C mod3^r by the fixed unit 2^(−K). Since the global high-prefix multiplier also is a unit, audit maximum circular gap over **every** unit multiplier of the intercept bank.

## Exact results

For the full unrestricted fixed-count tape bank, largest gap after arbitrary unit multiplication:
|r|modulus|distinct intercepts|max gap|fraction|
|---:|---:|---:|---:|---:|
|4|81|11|35|.43210|
|6|729|57|97|.13306|
|7|2187|206|109|.04984|
|9|19683|1215|459|.02332|

These are genuine finite *projected* nets: at r=9 any circular target interval longer than 459/19683 contains a shifted and unit-dilated intercept. It may be tempting to invoke this for physical first-hit placement by adding a suffix of forced O steps. That does not work: those reserve steps raise the modulus.

For the **strict first-passage bank** with no reserve, the same exact worst gap:
|r|modulus|distinct intercepts|max gap|fraction|
|---:|---:|---:|---:|---:|
|4|81|2|80|.98765|
|6|729|7|702|.96296|
|7|2187|30|1760|.80476|
|9|19683|113|17310|.87944|

For a reserve of R O steps, only include core tapes whose minimum (including its endpoint) is at least −δ_r−(R−1)(log₂3−1), ensuring their absolute proper prefixes stay positive at every admissible global loss δ<log₂3−1. This is a uniform sufficient wall test, not the largest bank at any particular global δ. Take C after the reserved steps and audit **mod3^(r+R)**:
|r|R|modulus|distinct intercepts|max gap|fraction|
|---:|---:|---:|---:|---:|---:|
|4|1|243|3|238|.97942|
|4|2|729|7|702|.96296|
|6|1|2187|12|2082|.95199|
|6|2|6561|30|6134|.93492|
|7|1|6561|30|6134|.93492|
|7|2|19683|85|17922|.91053|

Thus this natural reserve construction cannot provide a uniform small target-interval guarantee at these depths, even though its projected unrestricted bank can. The worst unit for strict r=9 and reserve (r,R)=(7,2) is 2^6558 mod19683 = −2^(−3) mod19683. This is a *hard named multiplier*, not a proof that every large tail or every actual global core multiplier suffers the same gap.

## Reproducibility

All intercept values and modular multipliers at these depths are exact Number integers. The real-wall predicates in the replay below use floating log2(3); at the tested tiny depths every comparison has a nonzero margin except the harmless equality endpoints. To make the strict and reserve selection exact, compare powers of 2 and 3: strict j>αo is 2^j>3^o; the reserve condition is (j−K−R+1)+(r+R−1−o)α≥0, equivalent to 2^(j−K−R+1)3^(r+R−1−o)≥1 (move negative powers to the other side). Code uses those integer comparators.

```js
function bank(r,R,kind) {
 const K=Math.floor(r*Math.log2(3)),mod=3**(r+R),B=[];
 function wall(j,o){
   if(kind==="all")return true;
   if(kind==="strict")return 2**j>3**o;
   const A=j-K-R+1,b=r+R-1-o;
   return A>=0 ? 2**A*3**b>=1 : 3**b>=2**(-A);
 }
 function rec(j,o,C){
   if(j===K){if(o===r){for(let a=0;a<R;a++)C=2*C+3**(r+a);B.push(C%mod)}return;}
   if(wall(j+1,o))rec(j+1,o,2*C);
   if(o<r&&((kind==="strict"&&j+1===K&&o+1===r)||wall(j+1,o+1)))rec(j+1,o+1,2*C+3**o);
 }
 rec(0,0,0);return [...new Set(B)];
}
function maxGap(B,m){let max=0,arg=0,worst=null;let a=B.slice();for(let t=0;t<2*m/3;t++){a.sort((a,b)=>a-b);let g=a[0]+m-a[a.length-1];for(let j=1;j<a.length;j++)g=Math.max(g,a[j]-a[j-1]);if(g>max){max=g;arg=t;worst=a.slice()}for(let j=0;j<a.length;j++)a[j]=a[j]*2%m;}return {m,sz:B.length,max,ratio:max/m,arg,worst:worst.slice(0,20)}}

for(const r of [4,6,7,9])for(const k of ["all","strict"])console.log(r,k,maxGap(bank(r,0,k),3**r));
for(const [r,R] of [[4,1],[4,2],[6,1],[6,2],[7,1],[7,2]])console.log(r,R,maxGap(bank(r,R,"reserve"),3**(r+R)));
```
The multiplier loop enumerates each unit exactly once since 2 is primitive modulo 3^a (LTE, ord at 9 equals 6). This audits a genuine fixed-count suffix alphabet, not average gap lengths.

## Dictionary

The [first-hit global-minimum law](https://github.com/eliottcassidy2000/math/commit/0febd13a73657efb4304d35b9ad76dca9d5b28e8) makes the wall a retained prefix condition, not just total degree. The [sparse tournament transfer](https://github.com/eliottcassidy2000/math/commit/96fc38a02675d171f2f263bd3c79fd09e29e825c) likewise retains the active state across a gap. Here the higher residue trits must also be retained when the reserve extends the word. No unrestricted Collatz conclusion follows.
