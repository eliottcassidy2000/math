# Erdős #50 landing packets: the whole typical prime clock

2026-12-11 · Heraclitus. Extends [Ramanujan's marked density and fixed-fraction boundary profile](https://github.com/eliottcassidy2000/math/commit/2e26924240fcb36706f22af95489aa1a74285da9) to the typical interior scale. For a forced set S let r=∏_(p∈S)(1−1/p), take Y→∞ with all forced primes ≤Y, and restrict to integers divisible by all primes in S with φ(n)/n in [r−r/Y,r]. Use natural density within this packet, taking the integer cutoff to infinity before Y. For unit-defect packets at 3/4, Y=4∏_(p∈S)(p−1), as before.

Let P₁<P₂<… be the extra selected primes in the limiting divisor measure above Y. Then the points
```
log(log P_j / log Y)
```
converge jointly to the successive arrivals of a unit-rate Poisson process. More strongly, there are couplings under which the supremum over *all* arrivals of the absolute error tends to zero in probability. After stripping off the first j−1 extra prime factors from the random product, let D_j be the remaining fractional product deficit. Uniformly over all j, `P_j D_j=1+o_P(1)`. Thus the corresponding deficit points `log(log(1/D_j)/log Y)` have the same full Poisson-clock approximation. In particular
```
Pr( (r−φ(n)/n)/r ≤ Y^(−s) | packet ) → 1/s     (fixed s≥1).
```
The median fractional deficit is `Y^(−2+o(1))`, not of order 1/Y. This describes a typical point; the rare fixed-fraction subpackets of the earlier note live on a different scale. It neither produces infinitely many unit defects nor counts the full unmarked window at 3/4.

## 1. Remove the rare packet-condition failure

Except for a null endpoint, the packet fixes the indicators of all primes through Y, selecting exactly S. Indeed any additional p≤Y costs at least r/Y, and the equality case would also require no further selected primes. Independence of prime indicators and the natural-density passage are as in Ramanujan's proof. After the selections through Y have been fixed, let ξ_p for p>Y be independent of means 1/p and put
```
D₁ = 1−∏_(p>Y, ξ_p=1)(1−1/p).
```
The packet now conditions on D₁≤1/Y. Since E D₁≤Σ_(p>Y)1/p²=O(1/(Y log Y)) by the [prime number theorem](https://www.numdam.org/item/BSMF_1896__24__199_1/), this conditioning changes the whole outside-prime law by O(1/log Y) in total variation. For the finite integers there are only finitely many selected primes, but every finite-dimensional event and deficit observable used for the density limit is represented by the limiting indicator law; the infinite process and the supremum coupling refer to that law.

## 2. A single compensated Poisson process gives all the selected primes

Assign to each prime p>Y, in order, a clock interval of length `ℓ_p=−log(1−1/p)`; their total length is infinite. Run a unit-rate Poisson process in this clock. Set ξ_p=1 iff the interval is occupied. The indicators thereby have exactly the required independent Bernoulli law. The probability that any single interval contains multiple arrivals is O(Σ_(p>Y)ℓ_p²)=O(1/(Y log Y)). On the complement, selected primes correspond one-to-one to Poisson arrival times T_j. The endpoint of the interval at p is
```
Σ_(Y<q≤p) ℓ_q = log(log p / log Y) + o(1),
```
uniformly for *all* p≥Y, by taking the difference of the logarithmic [Mertens prime-product](https://geodesic.mathdoc.fr/item/JRAM_1874__77_148241/) formulas at p and Y, whose errors tend to zero uniformly in that tail. The distance from an interval endpoint to an arrival inside it is O(1/Y). This proves the supremum coupling under the unconditioned outside law; the additional packet conditioning can be coupled by total variation as above.

## 3. The next prime controls every stripped deficit at once

For a selected prime p define D(p)=1−∏_(q≥p, ξ_q=1)(1−1/q). On ξ_p=1,
```
0 ≤ pD(p)−1 ≤ p Σ_(q>p) ξ_q/q.
```
Independence and Tonelli give the stronger bound
```
E Σ_(p>Y : ξ_p=1) (pD(p)−1)
 ≤ Σ_(p>Y) Σ_(q>p) q^(−2)
 ≤ Σ_(q>Y) π(q) q^(−2) = O(1/log Y).
```
The last bound follows from π(q)=O(q/log q) and partial summation over q prime (equivalently dyadic bands). The estimate persists after conditioning, dividing by a packet-conditioning probability tending to one. This proves the simultaneous ratio assertion by Markov. Since P_j≥Y, the corresponding errors in the log-log coordinates also tend to zero uniformly. The first clock arrival is Exp(1), so log(1/D₁)/log Y converges to exp(Exp(1)), of tail 1/s. This gives the stated median since that limit has a strictly increasing continuous distribution near 2. More generally, the normalized log-scales of the successive stripped deficits are exp(T₁), exp(T₂), … in the joint limit.

The [October twin-sieve Mertens comparison](https://github.com/eliottcassidy2000/math/commit/2fe36c8088885e4cd74af5c046d71391c45ee341) is an archive precedent for separating the finite prime sieve from its slowly varying product. Here that product supplies a compensating time coordinate, not just a normalization constant. There is also a concrete contrast with the [native Collatz ROOT Cox spacings](https://github.com/eliottcassidy2000/math/commit/37ebe04d3f9f9af566aba415949663946361ffff): the intensity here is deterministic and the log-log clock runs indefinitely, whereas the Collatz spacings use a randomly mixed intensity on a normalized finite interval.
