# One 86-strip attractor for a fixed optimal sixteen-digit Collatz readout policy pair

The rate 90/43 was proved by [Euclid and Gauss](gauss_collatz_16_visible_exact_90_over_43_20261211.md). That rate only forces a cycle length divisible by 43. The [complete stationary replay](../../04-computation/experiments/collatz_16_visible_stationary_attractor_replay_20261211.cpp) for the particular tie rules below yields a stronger fact: **all 9,565,938 retained states enter one 86-strip cycle, in at most 160 strips**. The cycle has total cost 180. This census is of an inverse information game, not of integer Collatz orbits.

## Which policies, and what was checked?

Set U and L to the pointwise min and max of 43 V_(283+i)−90i, for i=0,…,42. The replay checks the raw V_326=V_283+90 entry by entry, then evaluates both Bellman objectives in the same ordered sweep. On each lift, the controller chooses a gap minimizing 43e+U(next), retaining the earlier processed offer on ties (the larger gap). The adversary maximizes the minimum of 43e+L(next) and retains the first lift in reverse-doubling cycle order on ties. Each chosen edge is computed exactly. A functional-graph walk assigns depth and cycle to every vertex, terminating each new walk at a repeated or already assigned vertex. Its output is one length-86 cycle, depth 160, and
```
 min U, max U: 24873 25613
 min L, max L: 24915 25655
```
The cycle length is twice the reduced denominator, not one period merely asserted from average cost. Other tie rules might produce a different graph. These policies use the two phase envelopes; no assertion is made about how many cycles all pairs of common-potential ties may produce. The program prints the winning cost word and checks 43 times its sum equals 90 times cycle length.

## Smaller denominator budget for every initial state's rational shadow

For this pair, adversarial and control inequalities telescope separately, bounding every prefix cost E_i on either side of (90/43)i with error at most Δ=740/43<18. For a starting state with transient h≤160, the shared real and 3-adic rational shadow has denominator dividing
```
  2^E_h · (2^180−3^86).
```
This follows by summing the geometric tail after h. In particular its positive reduced denominator is ≤2^532, since E_(h+86)≤floor((90·246+740)/43)=532. Its real value r is less than 2^18 by the bound 2^Δ/(2^(90/43)−3) and 90/43>2. As in [the general stationary certificate](shannon_collatz_every_finite_readout_exact_drift_20261211.md), r cannot be a positive integer: otherwise all its inverse strips remain positive integers, and multiplying their equations on the eventual cycle forces mean cost ≤2.

If a positive integer x matches this fixed policy pair from its retained state for n reveals, then 3^(15+n) divides bx−a where r=a/b. The nonzero difference has absolute value at most 2^532(x+2^18). This explicitly forces departure before n exceeds floor(log₃(x+2^18)+532 log₃2)−15. Nothing in the calculation controls a genuinely nonstationary integer reveal sequence after that departure.
