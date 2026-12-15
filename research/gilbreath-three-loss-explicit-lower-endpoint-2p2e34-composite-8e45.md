# Explicit actual-prime lower endpoint: 2.2×10^34, or 8×10^45 for composite height

The [Axler fence](https://github.com/eliottcassidy2000/math/blob/bd6bd53de0c2f5078ec312a068887c5427a6f973/research/gilbreath-three-loss-explicit-lower-endpoint-6e29.md) rules out a start A≤6×10^29 for this odd three-loss route. At larger x the key is to switch from an inverse-log-cubed envelope to the certified finite-scale relative errors in [Broadbent–Kadiri–Lumley–Ng–Wilk, Table 14](https://arxiv.org/pdf/2002.11068#page=31). This yields:
```
A > 2.2×10^34 in every case;
A > 8×10^45 if the plateau height H is composite.
```
In particular, any odd three-loss plateau starting at or below 8×10^45 would have **prime** height H, not just height rough with respect to the previous factor cutoff. These are lower-endpoint exclusions for this route only, not checks of the Gilbreath conjecture in this range.

## Proof

The [actual-prime pair wheel](https://github.com/eliottcassidy2000/math/blob/3171171f95ad37dcabd47ce1cd7689c7ffd31858/research/gilbreath-three-loss-actual-prime-span-pair-wheel.md) requires a consecutive plateau span greater than 123524163778709965037692. When H is composite its span exceeds 41330173189161852799935624132353340. The [density obstruction](https://github.com/eliottcassidy2000/math/blob/622a18a8a7dfb9b58e7d08a874d9f32afc157f2f/research/gilbreath-three-loss-short-interval-density-obstruction.md) puts at most 2+Y/(H+2) primes in every included width-Y subinterval, with H≥345744867421.

For x=A>6×10^29, use the following triples (range, upper bound on |θ(z)−z|/z for z≥x, Y/x). At a common row boundary one may use the preceding bound if the new row is strict at equality:
```
6×10^29 < x ≤ exp(70)       1.24×10^−11       2.5×10^−11
exp(70) < x ≤ exp(100)      2.793×10^−12      5.6×10^−12
exp(100) < x ≤ 8×10^45      2.453×10^−12      5.1×10^−12
```
The error bounds are the log-threshold 60,70,100 entries of Table 14, rounded outward when needed. The first Y is <7×10^19. The second Y is ≤1.232×10^23 while x≤2.2×10^34, which fits even the noncomposite span, and it is <1.51×10^32 up to exp(100), fitting the composite span. The third Y is ≤4.08×10^34, again fitting the composite span. Thus the window (x,x+Y] is inside the plateau in every range being excluded.

Subtract the two bounds on θ, with ε the row's bound. In all three rows
```
θ(x+Y)−θ(x) > Y−ε(2x+Y) > 0.0024Y.
```
As log(x+Y)<106, this is more than Y/50000 actual primes. But Y>3×10^18 and H≥345744867421, so 2+Y/(H+2)<Y/50000. This contradicts the plateau constraint.

The method also gives the general parameter test: for a bound ε valid at both endpoints and a span bound S>0, any Y≤S with Y−ε(2A+Y) > log(A+Y)(2+Y/(H+2)) excludes that tuple (A,S,H). Tables should be patched by overlapping scales, not used across gaps where a stronger row has not taken effect.

Archive lenses: [Newton blocks and prime anchor](https://github.com/eliottcassidy2000/math/blob/c5042e961c0190ef02d395ccbaeb78ce090c32d8/research/gilbreath-straight-rail-prime-anchor-newton-block-tolls.md) keeps capacity and source on one actual interval; [orientation torsor local places](https://github.com/eliottcassidy2000/math/blob/4579a7f97cdd9c83a48fef912de78f41611bbbd4/research/berggren-parent-orientation-elliptic-curve-and-crt-count.md) illustrates the need to keep one exceptional chart rather than substituting generic data; [Lucas dyadic Smith clock](https://github.com/eliottcassidy2000/math/blob/b146a2517e93dd0670ab96092babbf1fddada100/research/rule90-dyadic-pair-full-smith-lucas-prime-clock.md) is a separate instance of switching to the correct scale before combining local bounds.
