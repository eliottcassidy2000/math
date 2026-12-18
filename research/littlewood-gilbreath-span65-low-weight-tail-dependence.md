# Negative covariance, but a shared low-weight tail for the two span-65 orders

After [Shannon's negative covariance result](https://github.com/eliottcassidy2000/abstract-structures/blob/9f679a57984b68caf6ce9107783d572448319c8a/abstract-concepts/gilbreath-span65-orientation-negative-covariance.md), the same orders have the opposite behavior near their minimum marked-site weights: their low-weight events are **much more likely to coincide than independence predicts**. The sharp logarithmic exponents are 50 for either marginal and 71 for the joint event, not 100. These are arithmetic statistics of singular-series weights over spacings; no statement about empirical consecutive-prime events is made.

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

In particular joint low-weight frequency divided by the product of the two marginal low-weight frequencies grows like a positive constant times **(log(1/ε))^29**. Ordinary covariance can be negative even though the two orders cluster strongly at this edge. The overlap count 29, not the centered cross-moment used for covariance, is the observed invariant.

```js
const A=[0,2,15,18,29,32,54,65],B=[0,2,14,20,27,33,54,65];
const U=new Set(A.flatMap(x=>B.map(y=>x-y))),V=new Set([...U].map(x=>-x));
if(U.size!==50 || [...U].filter(x=>V.has(x)).length!==29 ||
   new Set([...U,...V]).size!==71)throw Error("collision addresses");
```
