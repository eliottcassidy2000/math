# Active square-wave mass exactly decides the regenerative crossing tail

[Euler’s pulse example](https://github.com/eliottcassidy2000/abstract-structures/blob/b69c505cc4eadd678916a18e1ddd176952028ee3/abstract-concepts/gilbreath-length-biased-height-not-necessary.md) replaces the whole length of an exceptional cycle by its active variation. For square-wave pulses the repair is exact: under a square-integrable ordinary-cycle amplitude, the active-mass condition is both sufficient and necessary. No moment beyond that is needed for the converse.

Consider a stationary regenerative sign tape of iid cycles of finite mean length. Each nonsingleton cycle may contain one active pulse, consisting of complete square-wave periods with run length m and total active length A (possibly zero). Its remaining signs form a bounded-amplitude paired background; every nonsingleton pulse and background returns to its own initial height. Allow iid centered singleton signs to give a Brownian component. Assume E_renewal m²<∞, setting m=0 on cycles without a pulse. Let
```
W(x)=P(stationary site lies in a pulse of run length m≥x)
    = E_renewal[A 1_{m≥x}]/E_renewal L.
```
For any fixed u,T>0, the number C_H of greedy crossings of height H=ceil(uh) in floor(Th²) steps is uniformly integrable **if and only if**
```
x W(x) → 0.
```
In particular failure of the condition makes the crossing tail fail for every fixed pair u,T. This is an exact criterion in a synthetic class, not an arithmetic assumption.

## Sufficiency

On short-amplitude pulses the summed zero-return residual is uniformly O(ηh); it can be absorbed in an arbitrarily small fixed fraction of the switching price by the [prefix-error comparison](https://github.com/eliottcassidy2000/math/blob/1242ba26b350bd560e473c8bad2e043f9ecbed53e/research/gilbreath-overflow-prefix-transport-strictly-weaker-than-hamming.md). High-amplitude residual variation per site has stationary mean W(ηh), since each active sign gives one unit of variation. Its total expected variation divided by h on the strip is O_T(hW(ηh))=o(1). The bounded background is absorbed in the prefix shift, and the iid singleton base has uniformly integrable switching payoff as in [the active variation test](https://github.com/eliottcassidy2000/abstract-structures/blob/b69c505cc4eadd678916a18e1ddd176952028ee3/abstract-concepts/gilbreath-length-biased-height-not-necessary.md). Splitting the switching wall among these components and using the [crossing-count lower comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/ad9d2db9fa2bced918539c4086659160939f9522/abstract-concepts/gilbreath-excursion-count-tail-test.md) gives uniform integrability of C_H.

## Necessity: the exceptional pulse is rare, but pays for its active time

Let X_h be the number of sites in the Th² strip belonging to pulses with m≥4H. Its expectation is floor(Th²)W(4H). A complete monotone run of length m≥4H contributes at least m/(2H) crossings, regardless of the counter’s entrance phase: the first hit needs at most 2H steps, after which it renews every H steps. At most two monotone runs are truncated by the ends of the strip and each may lose at most two from this lower estimate. Thus
```
C_H ≥ X_h/(2H) − 4·1_{X_h>0}.
```
Each run uses crossings after its start and up to its end; the charge is disjoint. Missing signs outside the active pulses do not enter the lower bound.

A strip touches such a pulse either because the starting site is already in one, or because there is a qualifying pulse start inside the strip. The stationary intensity of those starts is P_renewal(m≥4H)/E L. Therefore
```
P(X_h>0) ≤ W(4H) + floor(Th²) P_renewal(m≥4H)/E L = o(1),
```
using square integrability of the ordinary amplitude, which implies x²P(m≥x)→0. This is the point of keeping **both** the ordinary amplitude tail and the stationary active-mass tail.

If xW(x) does not tend to zero, choose x→∞ on a subsequence with xW(x) bounded below and take h=floor(x/(8u)). Then 4H≤x eventually and h is comparable to x, so E X_h/(2H) stays bounded away from zero. The displayed crossing lower bound shows positive expected crossings on an event of probability tending to zero. This contradicts uniform integrability. Equivalently for any fixed K the expectation above the threshold K has a positive limsup, since its loss on the rare event is at most K·P(X_h>0).

The same proof allows several disjoint complete-period pulses per cycle, using the sufficient condition E Σ_(pulses) m²<∞ for the rarity of high-amplitude pulse starts; define W using their total active time. The distinction between [the full repeated square wave](https://github.com/eliottcassidy2000/math/blob/196b3bd4468ff00ef200543b123dc9e85adf7744/research/gilbreath-mixing-brownian-crossing-tail-failure-and-residual-test.md) and the single-pulse tape now follows from the same criterion. The [named medium-gap charge](https://github.com/eliottcassidy2000/math/blob/ca925c043cd1bedef5f4f22697191e0ab2cfd6f4/research/gilbreath-first-crossings-budget-named-medium-gaps.md) is a separate arithmetic example of edge-disjoint charging; the [root-conditioned long-lag Chowla bound](https://github.com/eliottcassidy2000/math/blob/b3d1ddb827bf57beb54ac3be6aa622f2eb8b30f5/research/twin-chowla-prefix-energy-long-lags-four-point-crt.md) similarly distinguishes a small probability from its weighted mass. The criterion here does not supply a pulse decomposition for actual primes.
