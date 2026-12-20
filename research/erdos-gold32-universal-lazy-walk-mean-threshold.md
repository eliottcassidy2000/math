# The universal mean-balancing threshold is exactly 2/3

For three bridge gates, the [no-detour optimum under a radius cap](https://github.com/eliottcassidy2000/math/blob/e8943a2c0f6424af43ad7e7cdb722fb083758623/research/erdos-gold32-three-gate-worst-case-probability-frontier.md) is independent of the fixing probability q. The corresponding **mean** optimum has a sharp universal regime: for every dimension and every feasible radius cap, that same gate bank minimizes the mean when (0<q\le2/3). For every (q>2/3), the three-bit uncapped example already disproves the universal statement. This identifies the exact interval where the two objectives always agree, not merely their coincidence at fair fixing.

Let (S_t) be the walk with steps +1,−1,0 of probabilities q/2,q/2,1−q; write (p_t=\Pr(S_t=0)). Then (f(t)=E|S_t|) satisfies (f(t+1)-f(t)=q p_t). The central claim is

    p_t is nonincreasing for all t exactly when q≤2/3.

### A one-crossing Fourier proof

By the coefficient formula for this walk, (p_t) is the tth moment of (Z=1-q+q\cos θ) for uniform θ. Set (f_Z(z)=1/[\pi\sqrt{q^2-(z-(1-q))^2}]) on its support and zero off it. For even t, (p_t-p_{t+1}=E[Z^t(1-Z)]>0). For odd t, fold the moment to the positive axis:
```
p_t-p_(t+1) = integral_0^1 x^t H(x) dx,
H(x)=(1−x)f_Z(x)−(1+x)f_Z(−x).
```
If q≤1/2 there is no negative support and the difference is positive. If q>1/2, on 0<x<2q−1 both densities are present and (f_Z(-x)>f_Z(x)): the negative point is farther from the center 1−q of the arcsine density. Thus H is negative there, while H is positive on 2q−1<x<1. Let c=2q−1. For t>1, weighting by (x^{t-1}) shrinks negative contributions more than positive ones, giving
```
integral x^t H(x) dx > c^(t−1) integral x H(x) dx.
```
But (p_1-p_2=q(1-3q/2)). This proves the exact threshold, and at equality only the step from p₁ to p₂ ties. Above 2/3 that step already increases.

### Apply it to the named gate problem

As in [Hadamard's mean formula](https://github.com/eliottcassidy2000/math/blob/2a4f03908082662d453622ba8846bee2ba7b6852/research/hadamard-gold32-three-gate-exact-mean-optimum.md), the mean extra swaps are (qm-\tfrac12\sum f(d_{ij})). Splitting a constant column strictly improves the mean and does not break any worst-case cap. With no constants, (d_{ij}=m-n_k). Concavity of f, proved above throughout the sharp interval, gives the same constrained balancing rule as for zero-detour probability: choose the least singleton count as large as the cap allows, then balance the other two. At (q<2/3) the concavity is strict. For (q>2/3), the three-bit balanced distances (2,2,2) lose in mean to (1,2,3), because (f(1)+f(3)-2f(2)=q(p_2-p_1)>0).

The folding step is the same kind of single-crossing argument used in [the locked-phase minimax comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/69109a4466962ad3fd11910f392a410abf007472/abstract-concepts/paley-locked-pair-minimax-sandwich.md), but here it resolves the exact range of the probability parameter in the gate model. It does not assume that bridges with these higher dimensions occur in any elliptic chart.
