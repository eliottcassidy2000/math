# A positive single-channel floor and matched pairwise TV: exact first regime

Impose both [Cauchy's positive channel floor](https://github.com/eliottcassidy2000/math/blob/5562f953ab016aa76680cfbf2d2d7887c208df32/research/cauchy-broadcast-asymmetric-two-read-noise-floor.md) and the [matched-star pairwise TV allowance](https://github.com/eliottcassidy2000/math/blob/d4f4692c44ec7be88976da748ce44e39504cbe98/research/erdos-broadcast-star-sharp-small-pairwise-tv-stability.md). Here ε is the lower bound on both outcomes of every *single* report given either root, while δ is standard joint TV for each (root, report, report) marginal from the comparison star with those exact single-report channels. No positive floor is imposed on joint report cells.

Put d*=sqrt(2−2ε−2δ)−1. If
```
d* ≥ max(0,(1−3ε)/(3−ε)),
```
then the exact maximum two-read adaptive advantage is
```
3/2 − ε − sqrt(2−2ε−2δ).
```
It is attained with three reports. At ε=0 the stated regime is exactly 0≤δ≤1/9. With ε>0 it ties the independent transition-floor theorem at δ=0 but admits strictly more gain at positive δ. This is a first-regime result; it does not assert the rest of the transition-floor curve.

## Upper bound

Orient the starter A of contrast d. In either starter branch write b for the minority conditional likelihood (the probability of the starter outcome under the locally disfavored root), so the other likelihood is b+d. For either possible second-report outcome the signed likelihood excess toward the minority root in the comparison star is at most b t−d ε, where t is the larger continuation contrast. Indeed it is b times the signed contrast of the event minus d times its probability under the majority root. In the true law its conditional likelihood excess can increase by at most δ, because the matched-marginal pair perturbation is a checkerboard under each root. At most one outcome per branch can favor a switch. If either branch gives no gain, the fixed continuation for the other one already matches feedback. Otherwise, summing over branches or comparing with the best one gives the two bounds
```
G ≤ min( (1−d)t/4 − d ε/2 + δ/2,
         d(1−t)/2 − d ε + δ ).
```
For the second use the stronger single continuation as a fixed lower benchmark, exactly unchanged by the perturbation. The two affine bounds in t have opposite slopes (or a zero slope at an endpoint); their intersection value is an upper bound whether or not its t is feasible. That value is [d(1−2ε)−d²+2δ]/[2(1+d)]. The maximum in the asserted regime is at d*, yielding the displayed answer.

## Attaining pair tables

Let d=d*, π=(1−d)/2 and t=1−d−2ε. Take A symmetric of contrast d, and matched continuation channels
```
B=(ε, ε+t),   C=(1−ε−t,1−ε)
```
in order of root 0,1. Under root 1, increase the conditional cell (A=0,B=1) by δ, with the other cells adjusted as a checkerboard, and leave C independent of (A,B). Under root 0 make the reflected change increasing (A=1,C=0) by δ and leave B independent of (A,C). The BC pair stays conditionally independent and unperturbed. The only smaller decreased cell has mass π(d+ε), so this precisely requires δ≤π(d+ε), equivalent to d≥(1−3ε)/(3−ε) using the defining equation for d. The channels satisfy the floor since 0≤d≤1−2ε. At either reflected fixed pair's unused branch, the potentially switching likelihood exactly ties: (1−π)(d+ε)+δ=π(1−ε). Thus AB, AC and BC all give the stronger continuation's singleton accuracy, and the branch-selected policy meets both bounds.

This construction keeps a positive single-channel floor even if a perturbed pair cell becomes zero. Requiring a floor on the full conditional pair table would be a different stability problem.
