# The incompatible floors and shared conditioned tail of the span-65 weights

After [Shannon's negative covariance result](https://github.com/eliottcassidy2000/abstract-structures/blob/9f679a57984b68caf6ce9107783d572448319c8a/abstract-concepts/gilbreath-span65-orientation-negative-covariance.md), conditioning on a complete small-prime address reveals a different effect near the resulting floors: the two low-weight events are **much more likely to coincide than independence predicts**. Without that conditioning, the true marginal floors are incompatible; the second calculation below gives the exact obstruction. The sharp logarithmic exponents are 50 for either marginal and 71 for the joint event, not 100. These are arithmetic statistics of singular-series weights over spacings; no statement about empirical consecutive-prime events is made.

## What is fixed and what is averaged

Use the two half-offset sets A=(0,2,15,18,29,32,54,65), B=(0,2,14,20,27,33,54,65). Pin a spacing residue class at every prime through a fixed Y≥131, choosing one where the marked tuple passes in both orientations. For example, take the class of the [minimum half-spacing 75](https://github.com/eliottcassidy2000/math/blob/dab118c2771f3960d0e56b82d4ebf19fb67efd7c/research/littlewood-gilbreath-span65-nearest-partner-and-singular-ratio.md). Average over increasing positive integer half-spacings d in that class and above 65. At an odd prime p>Y the normalized local factor for A before B is
```
1 + I_p(d)/(p−16),    I_p(d) = |A mod p ∩ (B+d mod p)|.
```
Here the normalizing floor is the local factor for no cross-collision, multiplied by the prescribed factors through Y. Its product converges and is positive in either order. The other orientation reads I_p(−d). Let Z_± be the log of the full weight divided by this orientation's floor. Each Z is a sum of nonnegative contributions at p>Y.

The collision addresses for A before B are the distinct elements of A−B, and the other orientation uses −(A−B). No two distinct integer addresses within [−65,65] collide modulo p>Y. There are 50 addresses in either list, with intersection size 29, hence union size 71. Their **presence**, rather than their multiplicity, is what matters near the floor.

## Exact lower-tail asymptotics

For one or both orientations let m be the number of addresses involved (50 or 71). As ε→0, the fraction of spacings with the indicated Z's ≤ε is asymptotic to
```
K_Y(m) / (log(1/ε))^m,

K_Y(m) = exp(−γ m)
         product_(p≤Y) (1−1/p)^(−m)
         product_(p>Y) (1−m/p)/(1−1/p)^m .
```
The claim also holds with upper and lower limiting spacing densities if a density at an exact threshold has not been established.

Proof: any hit at Y<p≤1/(2ε) forces at least one log contribution >ε. The upper density is therefore bounded by the CRT product over avoidance of those primes. For the lower bound, avoid all hits until R=1/ε. CRT makes its density exactly the avoidance product. Conditional on this finite bank, the average remaining contribution to either log is O(sum_(p>R) 1/p²)=O(1/(R log R)), since for each fixed p>R the exceptional residues have bounded cardinality and are disjoint from the pinned CRT moduli. To justify the tail estimate with actual spacing averages, up to spacing bound X only p≤X+65 can contribute. In each surviving progression the hit frequency is O(1/p+Q/X), where Q is the fixed product through R. The extra sum is O((Q/X) log log X), tending to zero for each fixed R. A hit contributes O(1/p). Markov therefore discards at most O(1/log(1/ε)) of the surviving fraction. For the joint event apply its bound to the sum of the two tail logs. The two avoidance products at 1/(2ε) and 1/ε have the same asymptotic, by the [Mertens prime product](https://math.colgate.edu/~integers/graham17/graham17.pdf#page=1) and the absolutely convergent correction product in K_Y(m). This proves the assertion with the order of limits specified.

In particular joint low-weight frequency divided by the product of the two marginal low-weight frequencies grows like a positive constant times **(log(1/ε))^29**. This clustering describes the edge after small-prime conditioning, not the joint event at the unconditioned marginal minima. The overlap count 29, not the centered cross-moment used for covariance, is the observed invariant.

```js
const A=[0,2,15,18,29,32,54,65],B=[0,2,14,20,27,33,54,65];
const U=new Set(A.flatMap(x=>B.map(y=>x-y))),V=new Set([...U].map(x=>-x));
if(U.size!==50 || [...U].filter(x=>V.has(x)).length!==29 ||
   new Set([...U,...V]).size!==71)throw Error("collision addresses");
```

## Before pinning the small primes, the two marginal floors are incompatible

Fix only a spacing class mod 105 where both orientations pass, and restrict to spacings that pass all other wheels in both directions. At an odd prime p>7 let b_p(d) be the number of holes in the marked union, and let m_p be its least positive value among local residues for which **both** orders pass (the two orders have the same marginal minimum by d↦−d). Let g_p be the least product b_p(d)b_p(−d) over those residues. Then the infimum of the joint weight product, divided by the product of the two individual infima on this same domain, is
```
product_p g_p/m_p² = 2431/245 = 9.92244897959...
```
There are exactly eight incompatible primes:
```
p        11  13 19 23  29  31  37  41
m_p       1   4  6  7  14  16  21  25
g_p       4  24 42 56 210 272 462 650
```
For p>131 the union of cross-difference addresses leaves a common no-collision residue, giving g_p=m_p². The finite wheel product gives the lower bound. CRT selects each finite minimizing address, and the low-tail estimate above makes the remaining two weights simultaneously arbitrarily close to their conditioned floors. The same argument for each marginal alone proves these are actual marginal infima, not just lower estimates. Thus there is no joint approach to the two *unconditioned* floors. The log exponents 50 and 71 price proximity to a **compatible** pair of floors after the small-prime choices are pinned.

The entire Pareto frontier in the closure is finite: take all local pairs of positive hole counts at the eight incompatible primes, multiply coordinatewise, and delete dominated pairs. At every other prime, one residue simultaneously minimizes both weights. There are **270 distinct nondominated pairs**, up to the fixed coordinatewise floor normalizations. Indeed all additional prime factors are coordinatewise at least their common minima, and CRT plus the tail bound approximates each frontier pair. This is the small-prime geometry that the conditioned large-prime tail observation must retain.

```js
const A=[0,2,15,18,29,32,54,65],B=[0,2,14,20,27,33,54,65];
const mod=(a,p)=>(a%p+p)%p, primes=[];
for(let p=2;p<=131;p++)if(!primes.some(q=>p%q===0))primes.push(p);
let P=[[1n,1n]],u=1n,v=1n,n=0;
for(const p of primes.filter(p=>p>7)){
 const holes=d=>p-new Set([...A,...B.map(b=>b+d)].map(x=>mod(x,p))).size;
 const Z=Array.from({length:p},(_,d)=>[holes(d),holes(-d)]).filter(([a,b])=>a>0&&b>0);
 const m=Math.min(...Z.map(x=>x[0])),g=Math.min(...Z.map(([a,b])=>a*b));
 if(g===m*m)continue;
 n++;u*=BigInt(g);v*=BigInt(m*m);
 const R=P.flatMap(([a,b])=>Z.map(([x,y])=>[a*BigInt(x),b*BigInt(y)]));
 R.sort(([a,b],[x,y])=>a<x?-1:a>x?1:b<y?-1:b>y?1:0);
 let best=null;P=R.filter(([,b])=>{if(best===null||b<best){best=b;return true;}return false;});
}
if(n!==8||245n*u!==2431n*v||P.length!==270)throw Error("frontier");
```
