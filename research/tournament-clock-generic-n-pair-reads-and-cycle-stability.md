# A fixed cycle of n pair jets is generically optimal

The [band-edge weighted circle](./tournament-clock-second-jet-recovers-marked-energy-circle.md) and [hyperbolic log-energy circle](./tournament-clock-hyperbolic-jet-logarithmic-energy-circle.md) recover circular distances from normalized pair jets. Their two-reference method is a uniform worst-case solver. With generic marked positions, **n pair reads suffice and n−1 cannot suffice**, even adaptively. The n useful reads may be chosen in advance as any named Hamilton cycle of the n observed labels; this traversal need not agree with their unknown physical order.

## Signed closure of the queried cycle

Let d_i∈(0,1/2) be the measured short distance on query edge i. Choosing a direction for each short arc gives increments σ_i d_i modulo 1. A placement exists exactly if
```
 Σ_i σ_i d_i ∈ Z .
```
At any configuration with no coincident or antipodal queried points, choose lifts in one local chamber. The actual signed distances satisfy one linear relation, and vary over an open set of its (n−1)-dimensional affine hyperplane. Any other sign vector not proportional to the actual one imposes an independent affine hyperplane for each possible integer sum. Thus away from a finite union of lower-dimensional sets, the only feasible sign vectors are the actual one and its global negative. Integration along the named cycle reconstructs every label up to rotation and reflection. In particular this is an exact generic result for either the ordinary band-edge energy coordinate or the strict-gap logarithmic coordinate.

For the lower bound, any query graph on n labels with at most n−1 distinct edges is disconnected or a tree. Disconnected components can be rotated relative to each other on an open interval. On a tree of generic short distances, each edge can independently be oriented from a chosen root, giving 2^(n−2) distinct realizations modulo the one common reflection, with no accidental coincidence for generic distances. For n≥3 this rules out unique recovery. The same argument applies to an adaptive decision path: all alternative placements matching its observed edge values give the same subsequent queries. Hence the lower and upper bounds coincide generically.

Uniform recovery does need more. On four labels the measured cycle may be (a,b,a,b) with a≠b positive and a+b<1/2. The signings ++−− and +−−+ both close and are not global negatives. The respective positions are (0,a,a+b,b) and (0,a,a−b,−b) modulo one. For instance a=1/10 and b=1/5 give two genuinely distinct marked circles, so the generic cycle method does not replace the two-anchor method on all inputs.

## Explicit noise margin for the generic method

At a fixed generic circle let δ be the smallest distance from Σ σ_i d_i to an integer over sign vectors other than the true pair. It is positive. If each distance measurement has error less than δ/(2n), minimizing the distance of the signed sum to an integer still picks the true pair. Integrating the winning increments incurs circular position error at most n times the individual distance error after fixing the first label.

The normalization from the pair jet to distance is stable even near the antipode, though only at square-root scale in general. For q=μ²>1 in the hyperbolic formula,
```
 f_q(d)=[q+1−q^d−q^(1−d)]/(q−1)^2,  0≤d≤1/2,
 −f_q''(d)≥κ_q=2 sqrt(q)(log q)^2/(q−1)^2.
```
At the band edge use f_1(d)=d(1−d) and κ_1=2. Since f'_q(1/2)=0, integrating the lower derivative bound gives f_q(y)−f_q(x)≥κ_q(y−x)²/2 for x≤y≤1/2. Thus normalized jet errors at most ε (clipped to the read range if necessary) give distance errors at most sqrt(2ε/κ_q), sufficient for the signed-closure test when this is less than δ/(2n).

This theorem counts pair reads given the same singleton normalization and known multiplier as the earlier circle laws. It assumes no reconstruction of heterogeneous masses or of the full Taylor series.
