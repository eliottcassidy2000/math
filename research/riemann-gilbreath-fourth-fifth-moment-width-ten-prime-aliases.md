# Fourth and fifth gap moments still allow all-prime aliases at width ten

The [width-ten third-moment barrier](https://github.com/eliottcassidy2000/math/blob/fa8ec5421644d0db15e4f356a0c87de0687fb80e/research/riemann-gilbreath-third-moment-sharp-width-ten-all-prime.md) stays sharp after adding two more moments. Both pairs below have the same endpoint and comparison signs (including ties), and therefore the listed different apices are not attributable to a sign-sheet change. Their top parities also agree.

| Matched orders | Top row | Apex |
|:---|:---|---:|
| 0 through 4 | 2,3,5,7,41,61,199,241,311,317 | 3 |
| 0 through 4 | 2,3,5,7,43,53,211,233,313,317 | 1 |
| 0 through 5 | 2,3,5,11,89,107,337,349,463,467 | 1 |
| 0 through 5 | 2,3,5,13,79,127,317,359,461,467 | 3 |

The top perturbations, on the unfixed consecutive sites, are `(2,−8,12,−8,2)` and `(2,−10,20,−20,10,−2)`. Taking gaps raises the finite-difference order by one. The respective gap stencils annihilate polynomials through degree 4 and 5. For indices starting at zero the shared moments are (315,1668,9412,55620,341236) and (465,2372,13040,75800,460424,2896712).

A width smaller than ten is excluded already by the [third-moment Pascal test](https://github.com/eliottcassidy2000/math/blob/126130d51ffe390f6622bdefa1ee5fa948845104/research/gilbreath-first-width-all-order-moment-pascal-parity-barrier.md). The common genuine initial prefixes of lengths four and three are also maximal at width ten for orders 4 and 5 respectively: a longer prefix leaves at most m freely variable top entries between it and the pinned endpoint. The m nonconstant gap moments then give a square or overdetermined Vandermonde system on their changes, by summation by parts. Therefore the rows must coincide.

Both examples skip primes. No claim is made about matching the sixth moment or about consecutive-prime realization.

```js
const cases=[
  [4,[2,3,5,7,41,61,199,241,311,317],[2,3,5,7,43,53,211,233,313,317],3,1],
  [5,[2,3,5,11,89,107,337,349,463,467],[2,3,5,13,79,127,317,359,461,467],1,3],
];
function receipt(a,m){
 for(const n of a)for(let p=2;p*p<=n;p++)if(n%p===0)throw Error("composite");
 const step=r=>r.slice(1).map((v,i)=>v-r[i]), gaps=step(a), signs=[];
 let r=a;
 while(r.length>1){const d=step(r);signs.push(d.map(Math.sign).join(","));r=d.map(Math.abs);}
 return {apex:r[0],signs:signs.join(";"), moments:Array.from({length:m+1},(_,k)=>gaps.reduce((s,z,i)=>s+z*i**k,0)).join()};
}
for(const [m,a,b,v,w] of cases){const x=receipt(a,m),y=receipt(b,m);
 if(x.apex!==v||y.apex!==w||x.signs!==y.signs||x.moments!==y.moments||a.some((z,i)=>(z-b[i])%2))throw Error("mismatch");}
```

The search keeps the two current right edges, rejecting the first differing sign as each prime pair is appended. Only the final common prime is read backward from apex 1 or 3 by inverting the folds. Compare the [first-moment alias](https://github.com/eliottcassidy2000/math/blob/bcaf7f79f1906f85ba50ae94f68180bb14bdd73c/research/gilbreath-prime-2-fixed-span-first-moment-width-six-family.md), [inverse-edge threshold](https://github.com/eliottcassidy2000/math/blob/ea572a1fa954e2e4b054ada230c28089b432c8a7/research/gilbreath-pinned-prefix-exact-last-coordinate-collar.md), and [Erdős moment stencils](https://github.com/eliottcassidy2000/math/blob/280ce44ff75c720d42b2a867493f6992caf863fb/research/riemann-erdos-abc-weight-five-conic-stencils.md).
