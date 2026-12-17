# All precision thresholds and minimizers for maximal two-gap overlap

This completes the [period-12 minimum span calculation](https://github.com/eliottcassidy2000/math/blob/b8835b2c61c7abe72df8f286bdd5b48c7ef6bc78/research/gilbreath-maximal-overlap-sharp-admissible-span-constant.md) in the missing small precisions and determines **all** minimizers. The controls are unchanged: same first two and last gaps, same span, tops congruent modulo q=2^s, equal full valuation triangles, and different positive first drops, both at depth at least 2. No prime occurrence is asserted.

| preserved bits s | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|
| least half-span without admissibility | 36 | 36 | 36 | 51 |
| least admissible half-span | 67 | 81 | 81 | 81 |

The admissible minimizers are unique at these precisions. In the tape form (a,b,c,a,b,c+δ,a−δ,b), their parameters are (1,6,23,−18) for s=1 and (3,6,27,−16) for s=2,3,4. Without admissibility they are (2,4,9,−8) for s=1,2,3 and (1,2,21,−16) for s=4.

For every **s≥5** the earlier period-12 formula already applies, with leading half-span 2q. The unfiltered optimum 2q+19 has the unique parameters (a,b,x)=(1,2,5), c=q+x, δ=−q. Admissibility leaves the unique minimizers reported in the previous period-12 table except at s≡2 mod 4, when there are **two**: (a,b,x)=(2,15,3) and (3,8,12), both with excess 57. This shows a genuine minimizing tie rather than a hidden third arithmetic phase. Small precision s=1 is different in kind: the minimum uses transfer −9q, not either nearest transfer.

## Exact finite replay

For s≤4 the explicit upper admissible bound 81 permits complete enumeration: the forced b≥2a and half-span 3a+3b+2c bound a,b,c, then positivity bounds δ in the interval [1−c,a−1]. For 5≤s≤11 the known boxes apply too: both δ>0 and δ≤−2q cost more than 2q+57 already at q=32. Test those seven s directly. For s≥12 the affine stabilization and prime-period proof in the linked note then requires only one representative per exponent class.

```js
const val=n=>n===0?99:31-Math.clz32(n&-n);
function check(A){let h=[],d=0,L=[],r=0;for(;;){L.push(A[0]);if(r&&!d&&A[0]<L[r-1])d=r;h.push(...A.map(val));if(A.length===1)break;r++;A=A.slice(1).map((x,i)=>Math.abs(x-A[i]));}return [h.join(),d,L];}

const small=[[1,36,[[2,4,9,-8]],67,[[1,6,23,-18]]],[2,36,[[2,4,9,-8]],81,[[3,6,27,-16]]],[3,36,[[2,4,9,-8]],81,[[3,6,27,-16]]],[4,51,[[1,2,21,-16]],81,[[3,6,27,-16]]]];
const expected=[[40,[[3,9,2]]],[35,[[1,8,4]]],[57,[[2,15,3],[3,8,12]]],[39,[[1,6,9]]],[40,[[3,9,2]]],[30,[[1,3,9]]],[57,[[2,15,3],[3,8,12]]],[39,[[1,6,9]]],[40,[[3,9,2]]],[30,[[1,3,9]]],[57,[[2,15,3],[3,8,12]]],[39,[[1,6,9]]]];
for(let s=1;s<24;s++){
 const q=2**s, smallCase=s<=4, cap=smallCase?81:57;
 let raw=Infinity,allow=Infinity,R=[],G=[];
 function test(a,b,c,d){
  const W=3*a+3*b+2*c, U=check([a,b,c,a,b]), V=check([a,b,c+d,a-d,b]);
  if(U[0]!==V[0]||U[1]<2||V[1]<2||U[1]===V[1]||!U[2][U[1]]||!V[2][V[1]])return;
  const row=[a,b,c,d];
  if(W<raw){raw=W;R=[];}if(W===raw)R.push(row);
  const P=[0];for(const z of [a,b,c,a,b,c+d,a-d,b])P.push(P.at(-1)+z);
  if([3,5,7].some(p=>new Set(P.map(x=>x%p)).size===p))return;
  if(W<allow){allow=W;G=[];}if(W===allow)G.push(row);
 }
 for(let a=1;9*a+2<=cap;a++)for(let b=2*a;3*a+3*b+2<=cap;b++)for(let x=1;3*a+3*b+2*x<=cap;x++){
  if(!smallCase){test(a,b,q+x,-q);continue;}
  for(let d=q*(1-Math.ceil(x/q));d<a;d+=q)if(d)test(a,b,x,d);
 }
 if(smallCase){
  if(JSON.stringify([s,raw,R,allow,G])!==JSON.stringify(small[s-1]))throw Error("small "+s);
 }else{
  if(raw!==2*q+19||JSON.stringify(R)!==JSON.stringify([[1,2,q+5,-q]]))throw Error("raw "+s);
  if(JSON.stringify([allow-2*q,G.map(([a,b,c])=>[a,b,c-q])])!==JSON.stringify(expected[s%12]))throw Error("admissible "+s);
 }
}
```
