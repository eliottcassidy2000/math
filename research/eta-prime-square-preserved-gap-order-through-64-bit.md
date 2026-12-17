# Prime-square eta indices preserve strict adjacent gap order through 2^64

Define E(p)=(p²−1)/24 for primes p>3. This is an integer and lies in the generalized pentagonal support of the eta series: write p=|6k+1|, then E(p)=k(3k+1)/2. We use the prime-root subset of this support, not the full eta sequence. See the [structural 24 note](https://github.com/eliottcassidy2000/math/blob/3f777cdc500f8eaebc178f75cc57bf1e2e7d77f0/research/mondrian-24-contact-rigidity-affine-ratios-and-the-eta-square-bridge.md).

For consecutive primes 3<p<q<r<2^64, let d=q−p and e=r−q. The comparison between the two successive E-gaps is **strictly decreasing iff e<d**. If e≥d it is strictly increasing. Thus the transform preserves both strict signs while breaking every original tie upward.

The identity is
```
24 [E(r)−2E(q)+E(p)] = 2q(e−d) + d² + e² .
```
For e≥d the right side is positive. In particular if d=e it gives a positive increment d²/12 in eta-index units. If e<d but the right side is nonnegative, then d−e≥2 and d²+e² ≥ 4q. Since e²<d², this forces d²>2q. The implication uses oddness, not primality; primality is needed for the next bound.

The [Prime Gap Searches exhaustive computation](https://primegap-list-project.github.io/fully-analyzed/) through 2^64 gives maximum gap 1,550 in that range (also recorded in [Visser, p. 18 and Table 3](https://warwick.ac.uk/fac/sci/maths/people/staff/visser/large_gaps_between_primes.pdf#page=22)). Thus at q≥1,201,250 we have d²≤1,550²≤2q. The exact small sieve below covers all remaining middle primes, testing 93,023 consecutive triples, including 3,522 equal-gap triples. Its maximum d²/(2q), 98/127 at (113,127,131), is itself below one. These two checks give the claimed cutoff without an independent scan of 64-bit primes.

This strengthens the no-equal-square-gap conclusion in the covered range from [Vidal’s proposed conjecture](https://ssrn.com/abstract=7526720), by retaining the sign when the original gaps are unequal. It does not prove that any hypothetical later square-root-scale gap can reverse the sign; the inequality is only necessary. For an actual tie example, (47,53,59) has gaps (6,6) and E-gaps (25,28). For a scope test, the *nonconsecutive* prime triple (7,13,17) has gaps (6,4) but ties after the transform, at (5,5).

This is a signed first-gap comparison, distinct from an exact absolute-difference array. For decoding actual higher finite rows, see [the affine decoder](https://github.com/eliottcassidy2000/math/blob/23b8cbe635ed8cabdc7347ceb5e92bb0fe7efb52/research/gilbreath-eta-square-transform-integer-decoder.md) and the [two-sided curvature/even rounding bound](https://github.com/eliottcassidy2000/math/blob/d3d9b340392cf9c7fdc7d5b268daee6952ccfed5/research/heraclitus_gilbreath_eta_binomial_curvature_and_even_decoder.md). None supplies an all-depth bound from prime 2.

```js
const T=1201250,N=1204000;
const mark=new Uint8Array(N+1),P=[];
for(let n=2;n<=N;n++)if(!mark[n]){
 if(n>=5)P.push(n);
 if(n*n<=N)for(let k=n*n;k<=N;k+=n)mark[k]=1;
}
let tried=0,ties=0,bn=0,bd=1,w=[];
for(let i=1;i+1<P.length&&P[i]<=T;i++){
 const [p,q,r]=P.slice(i-1,i+2),d=q-p,e=r-q,D=2*q*(e-d)+d*d+e*e;
 if(Math.sign(D)!==(e>=d?1:-1))throw Error('sign at '+[p,q,r]);
 tried++;ties+=Number(d===e);
 if(d*d*bd>bn*(2*q)){bn=d*d;bd=2*q;w=[p,q,r];}
}
if(tried!==93023||ties!==3522||bn!==196||bd!==254||String(w)!=="113,127,131")throw Error('census');
console.log({tried,ties,bn,bd,w});
```
