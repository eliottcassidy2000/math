# Three equally spaced parity reads have exact lag endpoint log 2

The [two-time parity delay autocorrelation](https://github.com/eliottcassidy2000/math/blob/bb420dd3883a26980b45afa4dc0a0127cedd878e/research/berggren-rank-one-full-parity-delay-autocorrelation.md) persists to lag log 4. For three equally spaced reads x,x+h,x+2h, the exact support endpoint is instead **log 2**.

Use the same per-parent cutoff-average normalization and denote the average of Δ(e^x)Δ(e^(x+h))Δ(e^(x+2h)) by A₃(h). With μ,L,I_t,J_t,Z as in the two-time result, for h≥0 it equals
```
∫ (L(t)−2h)_+ μ(dt)
 + ∫_(1<t<2) Σ |A ∩ (B−h) ∩ (C−2h)| μ(dt),
```
where the sum is over the six mixed ordered triples (A,B,C) of I_t,J_t. Different height shells again give only finitely many intersections for fixed h. The separate same-window contribution counts each genuine parent once. Translating x and reversing the three reads shows evenness in h.

Any three marked reads put two in the same window, so log 2 is an upper bound on |h|. For h<log(√2) the same-window term is positive. For log(√2)≤h≤log(3/2), choose t=6/5; for log(3/2)<h<log 2 choose t sufficiently close to 1. In each case (I_t,I_t,J_t) has strictly positive overlap. The exact conditions used are h<log((t+1)/t), h>log((5−2t)/(t+1)), and 2h<log((7−3t)/t). They follow by comparing the two lower and two upper endpoints of the intersection. Thus the support endpoint is sharp.

For ε=log 2−|h| approaching zero from above, the two repeated reads can only be in I_t, with t near 1. The third must be in J_t to their right. Set x relative to the left endpoint of I_t and t=1+ε z. Its lower constraint from J_t is inactive; the upper bounds on x, to first order in ε, are 1−z/2 and 2−7z/4, in units of ε. The two lines cross at z=4/5 and the second reaches zero at z=8/7. Their positive minimum has integral 16/25+18/175=26/35. Therefore
```
 A₃(h) = [26/(35 Z sqrt(12))] ε² + O(ε³).
```
Here Q(1)=12, and smoothness of the density and the linear endpoint slopes justify the expansion. This preserves the three time marks, rather than inferring a three-way intersection from the pair autocorrelation. It is a rank-one cutoff-average result, not an assertion about individual cutoff sequences or the Fermat spine.
