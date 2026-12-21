# Growing wheels force exponential height in periodic Gilbreath collapse rails

[Euclid's two-rail construction](https://github.com/eliottcassidy2000/math/blob/256d55d3f9c68f1fced410612a7a6587032fd0e5/research/euclid-gilbreath-dyadic-mass-collapse-through-any-wheel.md) and [Erdős's bounded-run refinements](https://github.com/eliottcassidy2000/math/blob/57b15a0b76b10ffd8ba83968a91b3f64044d0547/research/erdos-gilbreath-wheel-admissible-right-edge-mass-collapse.md) let the gap cap depend on the fixed wheel. There is an exact converse at the level of periodic rails: increasing the run length while retaining primality forces exponential growth of the period. The result requires neither gap heuristics nor adjacency.

## Two legs force divisibility

An alternating run of 2R positive gaps a,L−a (0<a<L) has vertices
~~~
x+jL       (0 ≤ j ≤ R)
x+a+jL     (0 ≤ j < R).
~~~
If all are primes, every prime q≤R divides L. Otherwise multiplication by L permutes residues modulo q, and each of the two disjoint legs contains a multiple of q. They cannot both be the one prime q. This doubles the range of the naive one-leg argument that permits a single exceptional prime. If x>R+1 then every prime q≤R+1 divides L, by the longer leg alone.

In particular, write Q_R=∏_{q≤R}q. With half-gaps at most H, L≤4H, so Q_R≤4H and R≤(1+o(1))log(4H), by the prime number theorem. The same divisibility works for any period word of at least two positive gaps repeated R times: use the first two interlaced legs.

For two R-period rails meeting at a switch, with respective half-gap pairs (g,b) and (g,c), the same result also applies to the seam: Q_R divides 2(b−c), whether or not the cut packet elsewhere skips primes. Thus when b≠c the seam itself must grow exponentially, not just the rails. In particular a fixed unit change b−c=±1 is impossible once R≥3. A unit change in |g−b| versus |g−c| can instead arise from opposite sides of g; that is a different seam.

## The exponent is sharp for local admissibility

Let Q be the primorial through R+1 and P be the product of the primes in (R+1,2R+1]. Take L to be the smallest positive multiple of Q strictly greater than 2P, and set a=L−2P. Then both gaps are even and positive. For every q≤R+1 the whole packet occupies at most two residues; parity is constant. For R+1<q≤2R+1, a≡L mod q, so the second leg occupies a subset of the first leg, which uses at most R+1 residue classes. For q>2R+1 there are fewer vertices than residues. The packet is therefore admissible for all primes. The prime number theorem gives both log Q and log P equal to (1+o(1))R, and hence log L=(1+o(1))R. This matches the necessary exponential scale. It is not a primality result; even the realization of a fixed packet high up as a consecutive-prime block would require the conjectural tuple input (and a CRT cover of the gaps).

## Actual finite replay

In the first 2,097,152 successive half-gaps from 3, ending at 34,136,077, the longest exactly period-two segment has **six** gaps; 54 segments attain it. For example 5,7,11,13,17,19,23. A collapse need not contain exact periodic runs, so this census and the growing-wheel criterion do not establish Gilbreath renewal. They tell which kind of information a bounded-cap proof can exploit without falsely treating a fixed wheel as a model for consecutive primes.

```js
const limit=35_000_000, composite=new Uint8Array(limit+1);
for(let p=2;p*p<=limit;p++)if(!composite[p])for(let m=p*p;m<=limit;m+=p)composite[m]=1;
const P=[];for(let p=3;p<=limit&&P.length<=2**21;p+=2)if(!composite[p])P.push(p);
const G=P.slice(1).map((p,i)=>(p-P[i])/2);
let run=0, best=0, count=0, earliest=null;
for(let i=0;i<G.length;i++){
 run=i>=2&&G[i]===G[i-2]?run+1:Math.min(i+1,2);
 if(run>best){best=run;count=0;earliest=[P[i-run+1],P[i+1]];}
 if(run===best)count++;
}
if(P.at(-1)!==34136077||G.length!==2**21||best!==6||count!==54||earliest.join()!=="5,23")throw Error("replay");
console.log(best,count,earliest);
```
