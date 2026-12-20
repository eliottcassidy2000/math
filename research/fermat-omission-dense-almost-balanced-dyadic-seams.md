# Almost-balanced seams are dense even outside the exact-balance closure

The four-label omission host's [exactly balanced language](https://github.com/eliottcassidy2000/math/blob/e915bf231cf9c5942b243a721bf99d82848d2654/research/erdos-omission-four-label-exactly-balanced-dyadic-seams.md) has [countable closure](https://github.com/eliottcassidy2000/math/blob/ee21199e8621f6363234d42542f142fc53e5c50c/research/euler-omission-balanced-seam-accumulation.md). Nevertheless for every epsilon > 0 the seams with strictly nonzero normalized defect smaller than epsilon are dense in (0,1). Every dyadic point there has an explicit sequence approaching it with an exact defect law. This concerns spatial placement, rather than the [depthwise spectrum](https://github.com/eliottcassidy2000/math/blob/ac6a981b9dbd67b73e0514c2f231d3e94b8262c9/research/euler-omission-near-balance-finite-prefix-spectrum.md) or the proportion of near misses.

## The lift

Write R=|2u−3v+2w|/(8u+2v) for the oriented prefix row (u,v,w). This is the ratio of the magnitude of the signed imbalance coefficient to the common inward leading register, before their respective zoom factors: in [the signed profile formula](https://github.com/eliottcassidy2000/math/blob/4bbe3906b09f7511f07e28174efdf2e826644691/research/euler-omission-all-dyadic-seams-universal-leading-balance.md) the oriented columns are ±(4,−6,4) and (16,4,0).

Let z=a/2^d in (0,1), a odd. Read all d bits of this terminating word, using A=(4u,6v,v) for repeat and B=(v,4(u+w),4u) for switch. The first-bit rows are (1,0,0) and (0,1,1), up to common scale. The row after d bits belongs to the positive-v invariant region: the 1-start is already there, and the 0-start has switched by the final 1. The inequalities are 0≤u/v≤3/2, 0≤w/v≤1, u/v+w/v≥1/6.

For m≥d+4 take z_m=z+3·2^(−m). Its common prefix is the d-bit word followed by m−d−2 zeros and a 1, so the extra repeat/switch letters are B A^(m−d−3) B. The first B gives ratio t_0=v/[4(u+w)]∈[1/10,3/2]. After the repeats the row, divided by its middle coordinate, is (t,1,1/6), with t=t_0(2/3)^(m−d−3). The last B sends this to (1,4t+2/3,4t). Therefore
```
R(z_m) = 3t/(7+6t) > 0.
```
The defect decreases to zero even though it never vanishes. Choosing a dyadic inside any open interval gives the density assertion. This is consistent with a vanishing fraction of near misses among all depth-m candidates.

## Refuting a geometry-only error bound

At z=3/4, t_0=3/2. There is no exactly balanced point in (1/2,13/16): the two-switch left family lies below 1/2, and the one-switch left family starts at 13/16. Thus for m≥6 the points z_m stay at least 1/64 from every exactly balanced seam, and their limiting distance is 1/16. No positive power of the distance to exact balance can uniformly lower-bound the nonzero normalized defect. This is the obstruction to using geometric proximity as a substitute for the marked equality test.

Exact integer replay: all odd numerators at depths 1–12 and all extra depths 4–10, 28665 lifted addresses. If t=p/q and g=2u−3v+2w at the final prefix, check g<0 and (−g)(7q+6p)=3p(8u+2v). These are reference-host statements, not conclusions about the unrestricted Erdős problems or the Gilbreath prime-2 wall.
