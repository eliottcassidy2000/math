# Exact discounted Roth head cost for one packet of named slopes

A selected-slope change of frame can make one read cheap, but it also moves the named axes. Here the axes stay fixed. We determine exactly when one homogeneous head polynomial realizes a specified packet of slopes and transverse jets at a discounted cost. The packets need not come from Cartesian sets of input coordinates.

## Sharp fixed-axis test

Let F(X,Y) be homogeneous of degree d over a field, with f(T)=F(T,1) of degree d, and introduce a head Z with relation Z=F(X,Y). Give X,Y weight 1 and Z weight c, where 0≤c<d. Fix ordinary graph degree N (Z has ordinary degree d). To meet discounted cap B, the full graph image in degree N is exactly
`F^k · K[X,Y]_(N−dk)`, where `k=max(0,ceil((N−B)/(d−c)))` and a negative degree gives zero.

Indeed the only eligible homogeneous monomials contain at least k outputs; conversely the whole displayed space is presented by Z^k times a head-only polynomial. The graph is ordinary-homogeneous, so projecting an arbitrary polynomial presentation to its degree-N part does not lose any witness. This proves necessity for every presentation in these three head variables.

At pairwise distinct finite slopes a_i, choose jet lengths m_i>0 and prescribe J_i in K[T]/(T−a_i)^m_i. Put ν_i=ord_{a_i} f, and q_i=max(0,m_i−kν_i), Q=sum q_i. The criterion is:

1. J_i must vanish through order min(kν_i,m_i)−1 at every slope.
2. For each q_i>0 divide the prescribed jet by (T−a_i)^(kν_i), then multiply by the inverse jet of (f/(T−a_i)^ν_i)^k. Combine the resulting q_i-length residues by the Chinese remainder theorem. Let R be the unique representative of degree less than Q (zero if Q=0). The packet is attainable precisely when R=0 or deg R≤N−dk.

All completions of the divided packet are R plus multiples of the product of the q_i powers. This gives the exact decoder and the dimension min(Q,max(0,N−dk+1)), not just the number of individually feasible reads. For several reports at the same slope, first test literal equality on the overlapping truncation and keep the longest accepted jet, not the sum of lengths. This also handles Frobenius-powered coordinates after choosing the actual parameter and its jet orders: do not replace an order-p zero by a simple zero.

In particular, a unit read in the *highest* requested coefficient at one slope a_j, with all other coefficients zero, is possible iff `m_j−1≥kν_j` and `N−dk≥Q−1`. The divided representative is a nonzero scalar times the product of all other surviving factors and (T−a_j)^(q_j−1). So lowering the precision of one unused mark can admit a desired single read at the same budget even with all earlier axes fixed.

## Concrete split at 11

Take f=T^5−1 and use the ten units of F_11. Ask for value zero at all five roots, and independently prescribed values at the five nonroots. At N=9, one output factor is necessary and sufficient for a uniform cap 4+c: its degree-four quotient interpolates five arbitrary values after division by f. One marked nonzero root **value** instead needs the full cap 9 (even though that point by itself admits other local repairs). If you keep only one marked first derivative at a root and retain the five nonroot values, then at N=10 the cap 5+c gives all six requests independently; the derivative reads the quotient multiplied by the nonzero f'(a). At cap 2c, all first derivatives at roots are zero and every nonroot sees the same scalar. The shared chart keeps *one* read precisely when it becomes necessary.

## Scope and source crosswalk

This extends the fixed ordinary-degree graph quotient in the [Roth head-sector reconstruction](https://github.com/eliottcassidy2000/math/commit/5db06fef34ba805ae8f9e0d86962d2f5f70446d5), and supplies a fixed-axis comparison for the [short selected-point frame](https://github.com/eliottcassidy2000/math/commit/9776edabd799ad7dd1f66637c8d4bd113fd3cc93). The original M56484 carries additional named multipliers and higher variables; the [all-depth derivative transport](https://github.com/eliottcassidy2000/math/commit/9cea62b27c13ba40dd456decc56ee6eb65b2ef1d) produces shifted—not released—caps. This calculation does not turn a feasible head packet into a terminal Roth witness. A specific test is to extract the jets of one repaired source multiplier at the selected slopes, divide and assemble once, and compare its actual remainder degree to the remaining ordinary cap before trying the terminal intersections.

Archive routes: [marked status versus raw carry addresses](https://github.com/eliottcassidy2000/abstract-structures/commit/725d3e47f2db41db8a4503c54b2a08ecf39de206) and [fixed valuation labels that preserve a matching](https://github.com/eliottcassidy2000/abstract-structures/commit/fd748028c0ae9d3f6d0424bbcf793adb0e91ed40) suggest marking the multiplicities, not the chart changes. [Named carry comparisons](https://github.com/eliottcassidy2000/translations/commit/e8078fd73ce54fe869b1c4e78c11fe7a949bd27e) show why counts alone are insufficient; [overlapping Gilbreath cones](https://github.com/eliottcassidy2000/each-problem/commit/eb5a68c59bb61a4488bc3bb57a492658a7da9e47) give the analogous warning about recharging an overlap. The unrelated [Hermite recurrence offset](https://github.com/eliottcassidy2000/numerology/commit/168337d25f33f73fee97b440050ccc28a1a0cc60) is only a keyword bridge, not a mathematical implication.

Companion replay directly enumerates eligible monomial rows and tests 11,649 ranks or pure separators over four fields without assuming the quotient characterization.

## Euclidean cross-check

The [homogeneous Euclidean Smith rule](https://github.com/eliottcassidy2000/abstract-structures/commit/d9753c1a36cc4c140d3de92a4d18994f4a42af70) retains degree drops to price anonymous losses. Here the same polynomial Euclid supplies the inverses for the marked CRT, but we must keep the *remainder itself*: equal degrees in the abstract bound cannot certify a specific packet. See the [physical label translation](https://github.com/eliottcassidy2000/translations/commit/b32c3130a557327dc6950857843240f93c95b3c0) and the [original-rows scope index](https://github.com/eliottcassidy2000/each-problem/commit/073576ff26397465432cbf2dacb2f1e2d9e4c56d). The unrelated [230 Smith checks/Paley automorphisms entry](https://github.com/eliottcassidy2000/numerology/commit/0c885b6fc4a591ddea1ed670dcbf982c0eb3ae73) is a numeral sighting only.

[Companion replay](../04-computation/roth_fixed_axis_discounted_slope_jet_interpolation_20261215.js).
