# Modulo 11 bounds runs of cheap Collatz square exits

This extends the [thirteen-move budget](https://github.com/eliottcassidy2000/math/blob/e3718cf13bde89929935459f5b9ea8567b3472c3/research/collatz-square-exit-deferred-cost-thirteen-move-budget.md). With m square-sum marks on an ordinary positive cycle of k odd steps and h halvings,

    6(k+h) ≥ 79m.

Thus the price per mark is at least 13+1/6, and the fraction is below 19.64% on [Banthia's stated cycle inputs](https://github.com/anotb/collatz-density/blob/main/cycles/README.md). This is a necessary mark bound, not a period exclusion.

## Limit consecutively cheap segments

A segment of cost 13 followed by another of cost 13 must end at a mark with even valuation c in {2,4,6}; since spacings are at least four, a larger exponent alone forces cost ≥15. Test the source word mod 4096 and the co-root equation mod 243 (both roots are divisible by 3 on a cycle: each marked source has an odd predecessor and is 2 mod 3). Only two transitions survive:

    (6,1,1,1)→4,  (4,1,1,1,1)→4.

Consequently in any run of ℓ consecutive cost-13 segments, all segments numbered 2 through ℓ−1 have word W=(4,1,1,1,1). Its source-to-next-source affine map is (243x+1121)/256. Its start has a square edge, so (19x+1)/16 is square. Working mod 11, this restricts x to {0,1,3,4,6,10} and the update is 4x+10. No four consecutive starts survive. The lengths starting at 0,…,10 are (1,2,0,1,3,0,1,0,0,0,2). Thus at most three consecutive middle segments can be W and ℓ≤5. An entirely cost-13 cycle would make that run unbounded and is impossible.

## Count the deferred cost and the run breaks simultaneously

Let p be the number of cost-12 segments and q the number of segments of cost ≥14. Each 12 has a distinct successor of cost ≥27 by the [deferred bound](https://github.com/eliottcassidy2000/math/blob/e3718cf13bde89929935459f5b9ea8567b3472c3/research/collatz-square-exit-deferred-cost-thirteen-move-budget.md). Hence the surplus over 13m is at least q+12p. A 12 is immediately followed by a particular segment counted by q. Thus although there may be p+q non-13 segments, they delimit at most q nonempty runs of 13. Hence m≤p+6q and q+12p≥m/6, yielding the claimed inequality. If there are no non-13 segments, the run obstruction has already ruled out the marked cycle.

```js
    function pw(e,m){let x=1;while(e-->0)x=2*x%m;return x;}
    function comp(n,k){if(!k)return n===0?[[]]:[];const z=[];
      for(let x=1;x<=n-k+1;x++)for(const q of comp(n-x,k-1))z.push([x,...q]);
      return z;}
    function local(a,w,c,m,step){
      const A=pw(a,m),C=pw(c,m);let J=0,Q=1,P=1;
      for(const b of w){J=(3*J+Q)%m;Q=Q*pw(b,m)%m;P=3*P%m;}
      const K=((P+J*(A+3))*(C+3)+Q*(A+3))%m;
      const V=Q*(A+3)*C%m,W=3*P*(C+3)%m;
      const S=new Set();
      for(let u=0;u<m;u+=step)S.add(V*u*u%m);
      for(let t=0;t<m;t+=step)if(S.has((K+W*t*t)%m))return true;
      return false;
    }

let keep=[];
for(let g=4;g<=6;g++)for(let a=2;a<=14-2*g;a+=2)
 for(const w of comp(13-g-a,g-1))if(w.at(-1)&1)
  for(const c of [2,4,6])
   if(local(a,w,c,4096,2)&&local(a,w,c,243,3))keep.push([a,...w,c].join());
if(keep.join(";")!=="6,1,1,1,4;4,1,1,1,1,4")throw Error(keep);
const sq=new Set([0,1,3,4,5,9]);
const counters=Array.from({length:11},(_,x)=>{
 let r=0;while(r<11 && sq.has((19*x+1)*9%11)){x=(243*x+1121)*4%11;r++;}
 return r;
});
if(counters.join()!=="1,2,0,1,3,0,1,0,0,0,2")throw Error(counters);
```

The key reuse from the deferred-cost argument is not another per-segment price: the terminal exponent is the same physical register as the next source exponent. Modulo 11, the orientation of the transition now orders the cheap marks. A count of allowed exponents without that transport would miss the bounded run.
