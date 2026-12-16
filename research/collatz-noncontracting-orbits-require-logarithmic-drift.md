# A positive noncontracting Collatz orbit must gain logarithmic drift

The [bounded-strip exclusion](https://github.com/eliottcassidy2000/math/blob/879180792ab66870f141cb40ff537ea045121731/research/collatz-narrow-boundary-strip-exact-entropy.md) extends to strips that widen with time. Put a=log₂3, let O_t count odd steps through time t, and let B_t=aO_t−t be the log-base-two coefficient drift. If a positive-integer shortcut orbit never has a contracting prefix (B_t≥0 for every t), then
```
liminf_(N→∞) [max_(0≤t≤N) B_t] / log₂ N  ≥  0.0358567600…
```
In particular, an o(log N) widening strip cannot contain such an integer orbit. This does not exclude an orbit that gains larger drift, so it is not a proof of Collatz.

## A finite counting inequality

Write W=max_(t≤N) B_t, and suppose the first N+1 vertices are distinct and 0≤B_t≤W throughout. Expanding the affine shortcuts gives, for 0≤t≤N,
```
T^t(n) = 2^B_t · (n + (1/3) Σ_(i<t, step i odd) 2^(−B_i))
       ≤ 2^W(n+N/3).
```
For any full window of length L beginning at one of those vertices, its odd count is at least (L−W)/a, since the difference of its two endpoint drifts is at least −W. If (L−W)/(aL)≥p>1/2, the elementary binomial entropy bound gives at most 2^(L H₂(p)) possible parity words. Each is one residue class modulo 2^L. Counting the **same distinct orbit vertices** by residue and by real height now gives
```
N−L+1 ≤ 2^(L H₂(p)) · (1 + 2^(W−L)(n+N/3)).
```
It is essential that the height cutoff and parity windows are applied to the same finite orbit segment, not to separate relaxed families.

## Widening width

Let p₀ be the unique root in (1/2,1/a) of H₂(p)=a p. The constant is c=(1−a p₀)/H₂(p₀). For any w<c, choose p just above p₀ so that H=H₂(p)<ap and w<(1−ap)/H. Then choose
```
w/(1−ap) < r < 1/H .
```
If W≤w log₂N, take L=floor(r log₂N). For all sufficiently large N the required lower bound on the odd fraction holds. The right-hand side of the finite inequality is O(N^(rH)+N^(1+w−r(1−H))). Both exponents are strictly less than one, since 1−H>1−ap. This contradicts N−L+1. The fixed start n only affects the threshold in N. Finally, a positive orbit with B_t≥0 forever has no repetition: a positive periodic orbit has coefficient product strictly less than one, by the positive affine carry in its return equation, so repetition would eventually drive B_t below zero.

The elementary count gives a rate, rather than only a topological distinction. In the [analytic marked half-plane](https://github.com/eliottcassidy2000/abstract-structures/blob/d54916841e2ef9b71e55b1f9f535be378304ac97/concepts/guarded-computation/collatz-analytic-half-plane-and-negative-stable-graph.md), a hypothetical marked survivor cannot asymptotically stay in any slowly widening symbolic tube below this logarithmic scale. No invariant for an individual survivor is asserted beyond the maximum up to time N.

## Numerical constant

```js
const a=Math.log2(3),H=p=>-p*Math.log2(p)-(1-p)*Math.log2(1-p);
let lo=.5,hi=1/a;
for(let i=0;i<60;i++){const m=(lo+hi)/2;if(H(m)>a*m)lo=m;else hi=m;}
const p=(lo+hi)/2,c=(1-a*p)/H(p);
if(!(c>0.03585675&&c<0.03585677))throw Error(c);
```
