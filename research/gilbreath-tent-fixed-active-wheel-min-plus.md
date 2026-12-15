# Min-plus sharp tents with a fixed active wheel

This extends [the fully divisible height walk](https://github.com/eliottcassidy2000/math/commit/678e8ccdf5a721e484dc2eac1c88522e57234aec) and the [mod-eleven sign census](https://github.com/eliottcassidy2000/math/commit/e5273508593739eebf93b11d9ff6cfb1f72694d3). The algorithm gives exact finite-scale admissible spans, not merely eventual slopes, and does not enumerate sign words.

Write n=2d+3, P for the product of odd primes <=n+1, D for the product of those not dividing s, and Q=P/D. A normalized height path h_0,...,h_{n-1} has minimum 0 and step magnitudes 0,1,...,d,d,...,1,0. Each height is at most H=d(d+1), the total variation. Its half-gaps are m+s h_i, m>=1. At primes dividing Q the offsets cover all residues exactly when m is nonzero there (the n+1 labels suffice), so require Q|m.

At active primes, set mu=m/s mod D. The normalized label offsets, including the first zero, are the successive cumulative sums of mu+h_i mod D. They must omit one f_p in {1,...,p-1} at every p|D. The same mu and f must serve the whole path. For each mu and each omitted-residue vector, run the height walk with state (h,k,z): current height, normalized cumulative offset mod D, and whether zero has appeared. From before the first height, k=0 and z=false. Choose initial height freely, then choose h'=h±t on the next mandated step, using each zero step once. Set k'=k+mu+h' and z'=z or (h'=0); forbid k'=f_p mod p for any active p. Charge h'. Keep only the cheapest accumulated charge per state. End with z=true and minimize over states and omitted vectors to obtain L_D(mu), allowing infinity.

Let m_s(mu) be the least positive CRT solution m=0 mod Q, m=s mu mod D. The exact answer is

    F_d(s) = min_mu [2s L_D(mu) + 2n m_s(mu)].

Indeed the path and the CRT solution construct the full admissible gap shape; any admissible gap shape supplies a path and a missing-residue vector, and cannot beat its path minimum or its CRT minimum. Each fixed divisibility regime therefore has one eventual slope, 2 min_mu L_D(mu), independent of the unit part of s. The optimal correction may depend on that unit part. If the first prime is prescribed modulo P, pin f_p=-u/(2s) mod p at active p (an entrance of zero is immediately infeasible) and require u nonzero at primes dividing Q. This computes the marked optimum without separately matching local paths.

Costs are O(d^3 D^2 phi(D)) elementary updates with precomputed forbidden sets, and O(d²D) cells. For a fixed active wheel this is polynomial in width, even when the inactive wheel grows. CRT bit arithmetic is separate. This is not a polynomial bound in the size of an unrestricted wheel.

One-active-wheel examples: when only 3 is active, the L_3(0),L_3(1),L_3(2) profiles at d=11,17,23 are (176,infinity,288), (494,infinity,468), (896,infinity,1007). At width 37 the best normalized translation phase changes to 2, and the slope is 936, rather than the 472 of the fully divisible ray. These are exact congruence-constrained heights, not prime-occurrence results.

## Replay: one active prime

```js
function run(d,p){let n=2*d+3,H=d*(d+1),INF=1e9;let ans=[];for(let mu=0;mu<p;mu++){let best=INF;for(let f=1;f<p;f++){let A=new Int32Array((H+1)*p*2).fill(INF);for(let h=0;h<=H;h++){let k=(mu+h)%p;if(k!==f)A[(h*p+k)*2+(h===0?1:0)]=h;}for(let j=1;j<n;j++){let t=j<=d+1?j-1:n-1-j;let B=new Int32Array(A.length).fill(INF);for(let h=0;h<=H;h++)for(let k=0;k<p;k++)for(let z=0;z<2;z++){let a=A[(h*p+k)*2+z];if(a===INF)continue;for(let g of t?[h+t,h-t]:[h]){if(g<0||g>H)continue;let l=(k+mu+g)%p;if(l===f)continue;let i=(g*p+l)*2+(z||g===0?1:0);B[i]=Math.min(B[i],a+g)}}A=B;}for(let i=1;i<A.length;i+=2)best=Math.min(best,A[i]);}ans.push(best===INF?null:best)}return ans}
if (JSON.stringify([11,17,23].map(d=>run(d,3))) !==
    '[[176,null,288],[494,null,468],[896,null,1007]]') throw Error("profile");
```
