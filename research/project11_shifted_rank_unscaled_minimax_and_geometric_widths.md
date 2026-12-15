# Unscaled shifted rank: a sharp zero-width barrier and optimal geometric widths

The [shifted-grid rank identity](https://github.com/eliottcassidy2000/absolute-shtuka/blob/224d946a21e8aad8e56c3152f58f4ef748165731/sources/heraclitus-project11-torus-shifted-grid-sharp-rank-read-20261215.md) supplies the common-cell numerical read
```
G(h) = E[min(1,d/h)],    0<h≤1,    d∈[0,1].
```
The [adaptive scale theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1835a893a518b5d62279697d951d4031ec9f1bbc/sources/project11-torus-rank-curve-fixed-and-adaptive-scale-budget.md) approximates the rescaled curve F(h)=hG(h). Its adaptive decay does **not** extend to uniform absolute error in G(h) down to h=0.

## Without a positive width cutoff

For any finite bound m on the number of deterministic adaptive exact reads, the minimax uniform absolute error for G on (0,1] is exactly **1/2**, even with G(1) supplied and with the input law restricted to **positive finite support**. The constant answer 1/2 gives the upper bound.

For the lower bound simulate the algorithm against an auxiliary law with mass 1−η at 0 and mass η uniform on [0,1], for arbitrary η>0. Every finite transcript of this auxiliary law can also be realized by a positive finite-support law: in each gap between the sampled widths (including 0 and 1), preserve its mass and first moment by concentrating at its barycenter. In the first gap the barycenter is positive because there is uniform mass in that gap. This also justifies running the deterministic procedure when its declared input class excludes an atom at zero: any finite prefix is a valid input transcript, so the query bound and all branch decisions apply.

Let a>0 be the smallest positive mark of the final transcript, including the supplied width 1. The first gap contains mass M=1−η+ηa and moment J=ηa²/2. Replace it in law A by M at t=J/M. Replace it in law B by a mass at ε∈(0,t) and the remaining mass at a, with mean t. In the other gaps use the same positive barycenter atoms in both laws. These laws give **identical answers** at every mark, since all contributions from inside a gap to every sampled clipped moment are determined by mass and first moment. They therefore follow the same adaptive transcript.

At h=√(εt), law A contributes M; law B contributes mass tending to J/a from the upper atom, and its lower-atom contribution tends to zero as ε→0. Their difference tends to M−J/a=1−η+ηa/2≥1−η. One output approximant must thus have error at least (1−η)/2 in the limit, and η is arbitrary. The two adversarial laws need at most m+2 positive atoms each. No claim is made here about randomized error criteria.

## On a positive width interval

Suppose the widths of interest lie in [α,1] for 0<α<1. Supply G(α) and G(1), and permit m **fixed** interior widths. (If d≥α is known, G(α)=1 is automatic.) The exact minimax uniform error is
```
(1/2) tanh(log(1/α) / (4(m+1))).
```
Geometric spacing of the sampled widths attains it. On any gap [a,b], interpolate F linearly through its observed endpoint values, calling the chord L. The [clipping tent kernel](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1835a893a518b5d62279697d951d4031ec9f1bbc/sources/project11-torus-rank-curve-fixed-and-adaptive-scale-budget.md) bounds 0≤F(h)−L(h)≤(h−a)(b−h)/(b−a). Divide by h and add half the bound to L(h)/h. The worst error on the gap is half the maximum of (h−a)(b−h)/((b−a)h), attained at h=√(ab), giving (√b−√a)/(2(√b+√a)). For equality in the lower bound compare a point mass at √(ab) with a mixture at a and b of the same mean; this gives the same observations everywhere outside the open gap and attains the full tent difference there. The largest ratio b/a controls the answer and is minimized by equalizing the m+1 log-width gaps, since their ratios multiply to 1/α.

For [the original common-cell rank call](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M39365.lean#L110-L115), this distinguishes two numerical inverse targets under the same idealized scale oracle. Neither target recovers the named cells or compares different primes.
