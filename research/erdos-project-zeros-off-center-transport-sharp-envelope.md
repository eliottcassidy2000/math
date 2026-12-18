# Project Zeros: the sharp off-center second-moment envelope

**PROVED** for the specified finite-measure coupling; no global descent or Lean theorem is claimed. In [M65838, theorem w542077](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M65838.lean#L142-L172), the support window bounds both squared transport and second-moment change. The [sharp joint-budget extension](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ff7f84fa88e5b4d1174d03ff21dfd20acbe3756e/sources/heraclitus-project-zeros-sharp-joint-transport-second-moment.md) keeps the coupling and charges both to the same budget. Its universal fixed-displacement envelope can be sharpened if the numerical common mean, rather than merely its equality, is retained.

Let both variables lie in [a,b], with common normalized mean μ and total coupling mass κ>0. Put L=b−a, t=(μ−a)/L, and W=∫|Y−X|. If 0<t<1 then the exact envelope is
```
|∫(Y²−X²)| ≤ L W − W²/[4κ t(1−t)],
0 ≤ W ≤ 2κL min(t,1−t).
```
At either endpoint mean all transport is zero. The coefficient of W² is strictly larger than 1/κ off center. W is the actual specified coupling cost, not its infimum over couplings.

## Endpoint rounding that preserves the signed displacement

Normalize to [0,1] and mass one. Write w=E|Y−X|. The displacement is at most both X+Y and 2−X−Y, proving the feasible upper limit. To maximize the positive second-moment change, on a pair y≥x replace y by 1 with probability (y−x)/(1−x) and by x otherwise. On y<x replace y by 0 with probability (x−y)/x and by x otherwise. A zero denominator is a stationary case. The replacement Y' preserves the conditional mean y and the conditional absolute displacement |y−x|, while convexity increases its second moment. The resulting positive moves end at 1, with total mass m_+≤t; negative moves end at 0 with m_-≤1−t. Each direction carries displacement w/2, because the mean is unchanged. Cauchy–Schwarz separately gives
```
E (Y'−X)² ≥ (w²/4)(1/m_+ + 1/m_-) ≥ w²/[4t(1−t)].
```
On a nonstationary pair ending at the endpoint in its direction,
```
(Y')²−X² = |Y'−X|−(Y'−X)².
```
Stationary pairs also satisfy the identity. Combining the bounds and swapping X and Y for the negative sign proves the claim. Scaling to [a,b] adds no linear term to the moment difference because the first moments agree.

Sharpness uses two lines: on mass t take (X,Y)=(1−w/(2t),1), and on mass 1−t take (X,Y)=(w/(2(1−t)),0). Both lines fit exactly throughout the feasible displacement interval. For w>0 these are the only pairs at equality for the positive sign up to splitting atoms: strict convexity forces the rounded target to be deterministic, the mass bounds force all mass to move to endpoints, and Cauchy–Schwarz forces constant displacement within each sign. The negative extremizer is the reversed coupling. Rational weights and mean give ordinary finite split boards after common rescaling.

## Original chart identity and a hostile finite example

The [summed chart-rank identity](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M07097.lean#L47-L78) makes the rank-sum change equal to half the second-moment change when the cutoff, base dimension, and first moment agree. Thus the displayed right side divided by two is an additional bound when those ranks have a common known mean in the window. Combine it with the existing joint squared-distance bound by taking the smaller upper bound.

For an integer split example on [0,12], use one line (8,12) and two lines (2,0). The common mean is 4, the raw W is 8, the squared distance is 24, and second-moment increase is 72, attaining the mean-sensitive envelope. A centered estimate retaining W but not the actual squared distance permits 224/3 instead. The finer reading is the numerical mean, not another formal identification of Lean types. Endpoint rounding is solely an extremal argument about couplings and is not proposed as an operation on arithmetic filtration objects.
