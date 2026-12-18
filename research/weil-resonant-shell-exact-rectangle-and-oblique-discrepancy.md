# Which boxes miss a resonant drift shell?

The [reversed-shell phase law](https://github.com/eliottcassidy2000/math/blob/47a605a261fe83f3ac84713278705c53a02fbebc/research/weil-gilbreath-convergent-shell-reversed-phase-law.md) gives limiting laws
```
D uniform on [0,1], S = x + J/d + λD mod 1,
J uniform on {0,…,d−1}, independent of D.
```
Compare this law μ with the product uniform law ν. Here the best axis-aligned box and the best threshold along the concrete mixed direction dS−dλD have exact discrepancies. An entire regular two-dimensional histogram can be blind, even when neither axis separately has a resolution dividing its phase count. These formulas concern the resonant wheel-phase model, independent of whether a fixed prime support actually realizes a given resonance.

## Exact axis-aligned box discrepancy

By reflecting D if needed, take λ≥0 and write s=dλ. Let I⊂[0,1] be a depth interval and J₀ be a circular share interval, of lengths u,v. Set ρ={su}, δ={dv}. Conditional on depth, the d-point share grid puts either floor(dv) or floor(dv)+1 points in J₀. The latter is the indicator of a circular interval of length δ in the mixed phase d x+sD−d·start(J₀) mod 1. Integrating in D cancels all full periods. For s>0, the signed box discrepancy is therefore
```
(circular overlap length of arcs of lengths ρ and δ − ρδ)/(d s).
```
The relative phase can vary freely by moving the share interval. Thus the exact positive and negative magnitudes for prescribed u,v are respectively
```
[min(ρ,δ)−ρδ]/(ds),     [ρδ−max(0,ρ+δ−1)]/(ds).
```
These are attained by including the shorter arc in the longer, or overlapping as little as possible. Optimizing over both side lengths, the maximum absolute box discrepancy is
```
(1−s)/d       for 0≤s≤1/2,
1/(4ds)      for s≥1/2.
```
Indeed the positive maximum for a fixed δ uses available length min(δ,s) and has numerator (1−δ)min(δ,s), with the negative case obtained by replacing δ by 1−δ. At s=0 a shrinking arc around one share site gives supremum 1/d. In particular for positive integral s the optimal rectangular witness has discrepancy just 1/(4ds), although the two full measures are mutually singular.

## Exactly blind regular histograms when s is a positive integer

Partition depth into m equal bins and share into n equal bins, anchored at zero. The entire joint histogram equals product masses precisely in these cases:
1. m divides s or n divides d (every cell cancels a whole number of periods on one side); or
2. m/gcd(m,s)=n/gcd(n,d)=2 and {d x} equals 1/4 or 3/4.

For proof, in the nonzero case ρ={s/m}, δ={d/n}. The relative starts across cells run through one translate of a regular grid of order lcm(m/gcd(m,s),n/gcd(n,d)). For 0<ρ,δ<1 the circular overlap equals ρδ at exactly two starts: the overlap profile is trapezoidal with one increasing and one decreasing flank, and ρδ is strictly between its extremes. To see the flanks directly, for ρ+δ≤1 move the end of one arc past the other, obtaining a single overlap plateau with one ramp on each side. For ρ+δ>1 take complements of both arcs; this adds a constant to their overlap and preserves the two flanks. Thus the grid order is at most two. Both denominators must then be two, forcing ρ=δ=1/2, and the roots are exactly the quarter-turn offsets. For example d=s=1 and x=1/4 give a perfectly uniform 2×2 histogram with law supported only on a wrapped diagonal.

## Exact contrast: a single oblique threshold

Keep d,s positive integers and let X=dS−sD, using S∈[0,1). Under ν its continuous density is
```
f(z) = length([0,s] intersect [−z,d−z])/(ds).
```
Under μ, X is supported on z≡θ mod 1, where θ={d x}, and its atom at each z has probability exactly f(z): the coordinate J is uniquely prescribed modulo d at that z, while D ranges over [0,1] with 0≤sD+z<d. Thus the target is a two-uniform convolution, and the resonant projection samples its density on a translated unit lattice.

The sharp Kolmogorov distance for X is
```
1/(2 max(d,s))
   − 1_{d=s} min(θ²,(1−θ)²)/(2ds).
```
All breakpoints of f are integers. On cell [j,j+1], write f(j+u)=f(j)+u m_j. The difference between the sampled and continuous mass for the whole cell is (θ−1/2)m_j; all earlier cells telescope to (θ−1/2)f(j). The CDF jump at j+θ therefore has left error −f(j+θ²)/2 and right error +f(j+2θ−θ²)/2. Between jumps the error is nonincreasing. If d≠s the plateau of f contains a whole unit cell, attaining the maximal height. Otherwise the peak is at the common break 0: its two adjacent cells miss it by θ² or (1−θ)², which gives the correction. At d=s=1, x=1/4 the oblique CDF sees 15/32 discrepancy even though the 2×2 grid sees exactly zero. This sharpens the [generic mixed-threshold witness](https://github.com/eliottcassidy2000/math/blob/15b417fb7a9c9f95e95d87b6bdb31de8d4adca01/research/gilbreath-dual-shell-finite-threshold-obstruction.md) in this carrier. The supremum uses arbitrary thresholds, including one-sided approaches to atoms.

## Exact checks and archive lenses

Integer intersection enumeration checked 1,152 rectangular-extremum controls, and all 27,648 regular-grid cases with d,s from 1 to 6, m,n from 1 to 8 and θ in twelfths. Independently integrated every piecewise-linear density cell and checked atoms on 11,616 projected-CDF cases (d,s from 1 to 22 and θ in twenty-fourths).

- [Toric endpoint convolution](https://github.com/eliottcassidy2000/math/blob/d06400e3848df20d82abd5475d2fcc024c3fa80c/05-knowledge/results/weil_toric_tor_explicit_hj_endpoint_residue_convolution_20261211.md) keeps a translated lattice phase together with its convolution envelope. Here the envelope and its sampled masses are both explicit.
- [Phase-colored Pascal windows](https://github.com/eliottcassidy2000/math/blob/d06400e3848df20d82abd5475d2fcc024c3fa80c/research/gauss_pascal_sierpinski_phase_staircases_spheroids_20261214.md) separate an observer's shape from the label law. Here a shift of an ordinary rectangular observer changes its readout even though some entire regular grids are blind.
- [Named tournament path transport](https://github.com/eliottcassidy2000/math/blob/d06400e3848df20d82abd5475d2fcc024c3fa80c/05-knowledge/results/session40_marked_ports_square_sum_20261023/marked-ports/PATH_TRANSPORT_AND_FOREST_RULE.md) needs predecessor and successor corrections on the same vertex rather than separate histograms. The analogous retained association here is between depth and share, and the oblique projection reads it.

No claim about actual consecutive-prime gaps, Gilbreath's leading wall, or the occurrence of a resonance for a particular pair of logarithms follows.
