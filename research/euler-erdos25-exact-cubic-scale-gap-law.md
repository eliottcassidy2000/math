# Exact lower cubic envelope from the ratios of occupied scales

This extends the [seminar's cubic curvature example](https://app.slack.com/archives/C0CR5PHT4LR/p1797914776148689) and [Hadamard's moving optimum](https://github.com/eliottcassidy2000/math/blob/50341a6254528840b169fe861173651e7b12bb19/research/hadamard-erdos25-uniform-carrier-and-adaptive-second-envelope.md). For any strictly decreasing positive sequence t_j→0 with t_1≤1/4, consider abstract laws with W=0 and d∈{0,1,2}, with masses
```
P(d=2)=1/4−t,  P(d=1)=1/2+2t−t²,  P(d=0)=1/4−t+t²
```
where t=0 or t=t_j. These are nonnegative and sum to one. Their first moment is 1−t² and second factorial coefficient is 1/4−t. Hence F_t(p)=p(1−t²)−p²(1/4−t) exactly.

The cubic gain of their upper envelope over p−p²/4 is
```
G(p) = 1/4 − dist(p/2,{0,t_1,t_2,…})²/p² .
```
The formula is just completing the square, so convexifying the family does not change the envelope. On a gap t_(j+1)≤p/2≤t_j the distance is to one of its endpoints. The relative distance divided by p is maximal at p=t_j+t_(j+1): on the lower half (p/2−t_(j+1))/p increases, on the upper half (t_j−p/2)/p decreases. Therefore the exact minimum on this whole range is ρ_j/(1+ρ_j)² where ρ_j=t_(j+1)/t_j. The exact maximum is 1/4 at occupied endpoint scales. In particular
```
limsup G(p)=1/4,
liminf G(p)= ρ_* /(1+ρ_*)²,  ρ_*=liminf ρ_j .
```
The cluster set is the entire closed interval between these two limits, by continuity and the intermediate value theorem. Geometric occupancy ratio 1/2 gives [2/9,1/4]; dense relative occupancy ρ_* =1 gives an actual third coefficient; arbitrarily wide multiplicative gaps ρ_*=0 give the full [0,1/4]. Every possible liminf in [0,1/4] is realized by one such compact family, and all have identical curvature ratio κ=1 and zero cubic coefficient for each fixed law. These are abstract envelope examples, not arithmetic Erdős #25 counterexamples.

Archive transfers: [geometric support filtration](https://github.com/eliottcassidy2000/math/commit/f3c7420e4af53e9a1182c94caf337bc54f0cebb3) suggests parameterizing the real gap by the adjacent occupied scales; [convex-grid support-function law](https://github.com/eliottcassidy2000/math/commit/3920905fcaca10cfaf6b23ae5e7e1c9faf19b803) suggests reducing the optimizer to a nearest feasible point; [multipole log-jets and Legendre transform](https://github.com/eliottcassidy2000/math/commit/c87855523ecaf1b2d0d2da61953c3b176c184f11) suggests separating the ideal quadratic optimum from the discrete sampling penalty.
