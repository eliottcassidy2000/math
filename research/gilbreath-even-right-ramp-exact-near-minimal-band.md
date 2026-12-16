# Every near-minimal even right-ramp tape, not just the optimum

Let P=2^d with d≥4 even, and H=(P−5)(P+2)/2. Use the [right four-from-tip weak chamber](https://github.com/eliottcassidy2000/math/blob/bf2d1b059ed04e282f69477c041325fd3e656714/research/gilbreath-right-four-from-tip-all-width-prime-wheel-pareto.md), with costs in half-gap units. The entire local-wheel band of peak at most H+2P−2 has a simple classification. Its tapes all have b=t=1 and 1≤c≤P−1 in the ramp chart. Such a tape is admissible exactly when 3 does not divide c, and, if d≡0 mod 4, 5 does not divide c. Thus the full near-optimal band contains **8(P−1)/15** tapes if d≡0 mod 4 and **2(P−1)/3** if d≡2 mod 4. The height and span of each one are H+P−1+c and P²−6+P(c−1).

## Why nothing off the ramp enters

In the positive inverse chart of the [integer height proof](https://github.com/eliottcassidy2000/math/blob/0dd6df1d12d432062f058a2147b9519dd3f74e97/research/gilbreath-weak-height-global-single-sign-quadratic.md), each nonzero a,c₂,e,B independently costs more than the cutoff H+2P−2 already at its first unit (the binomial coefficient formulas in the Pareto note give the inequality for r=P−5≥11). Hence b≥1. The first remaining non-ramp start costs at least C(P−1,2)>2P−2 on top of bH. Also 2H>H+2P−2, so b=1. If t=0, the first P−2 offsets form a complete arithmetic prefix modulo every odd prime ≤P−2 unless that prime divides c. Taking 5 and a different prime q with P/2−1<q<P−2, from Bertrand's postulate, would force c≥5q>2P−2. Finally t≥2 already costs at least H+2(P−1)+1, above the cutoff. This leaves t=b=1 and the stated interval for c.

## Wheel

For a ramp with b=t=1, extend the base quadratic offset f(k)=2ck+k(k−1) from 0≤k≤P−3 to the last three inputs, then add respectively 2, 2(P−1), 2(P−1+H) there. For p≥11, the quadratic image plus these three exceptions has size at most (p+1)/2+3<p. At 3 the legal c are 1 and 2, since P≡1 mod 3. At 5 the legal c are all nonzero when P≡1 mod 5, and all classes when P≡4 mod 5. At 7 all c are legal for P≡1,2,4. These small tables can be checked directly by taking k=0,…,p−1 for the quadratic image and then adding the three offsets above; this range is present in the prefix when P≥16. Any prime above P+1 is automatically harmless as well. Counting the permitted residues in 1,…,P−1 uses P≡1 mod 3 and, when d≡0 mod 4, P≡1 mod 5.

For P=16 the eight permitted c are 1,2,4,7,8,11,13,14: the physical peak/span pairs begin (230,500), (232,532), (236,596). These describe locally admissible offset templates, not consecutive-prime realizations.
