# Two subthreshold jumps explain the next stopped-microscopic tail

In the [stopped microscopic model](https://github.com/eliottcassidy2000/abstract-structures/blob/5ed13ab3b435e1b5ca9b079526eccfcb9a9850c6/research/project03-microscopic-load-inverse-time-and-one-big-jump.md), stop the half-stable subordinator at an independent T∼Exp(λ), with λ=2π². Write W for its total and J for its largest jump before stopping. The leading W>u event is caused by J>u. If that is forbidden, the next tail has an exact constant:
```
Pr(W>u, J≤u) ~ 1/(πλ² u).
```
Conditional on this event, T tends to **Gamma(3, rate λ)**. The two largest jumps, divided by u and placed in exchangeable order, tend to (X,Y) with density
```
(1/4) x^(−3/2) y^(−3/2) · 1{0<x,y<1, x+y>1}.
```
This pair is independent of T in the limit. Their arrival positions divided by T are independent uniforms, also independent of the pair and T. The unscaled mass left after removing them converges conditionally on the limiting T=t to an independent half-stable load S_t. Thus the exceptional tail has two macroscopic pieces on the u-scale, not one piece plus a moving-threshold overshoot and not three medium jumps.

## Exact amount of the missing tail

At fixed t, the two survival probabilities are erf(t/(2√u)) for W and 1−exp(−t/√(πu)) for J. Since {J>u} is a subset of {W>u}, their difference is the conditional missing tail. Taylor expansion gives t²/(2πu)+O(t³/u^(3/2)), with an absolute error constant valid for t≥0 (for t/√u≥1 the same bound is immediate). Averaging yields the coefficient E[T²]/(2π)=1/(πλ²). This already explains why removing the largest-jump event costs one power of u^(−1/2), not a change in the leading survival exponent of the overall microscopic load.

## Recovering the two pieces and their marks

Fix ε>0 and restrict attention to stops with exactly two jumps above εu, both in [εu,u], and with their sum above u. This event implies W>u, J≤u. Given T=t, the Poisson insertion weight for two such jumps in exchangeable order is
```
exp(−t/√(πεu)) · t²/(8πu) · x^(−3/2)y^(−3/2) dx dy
```
on ε≤x,y≤1, x+y>1. The excluded third jump above εu is exactly the exponential factor; jumps below εu are independent of it. The two arrival fractions have independent uniform densities. For fixed ε, dominated convergence after averaging over t yields the biased clock weight t² λe^(−λt) and an independent truncated pair law.

As ε decreases to zero the pair integral tends to 4:
```
∫₀¹ x^(−3/2) [2(1−x)^(−1/2)−2] dx = 4.
```
For example, x=sin²θ reduces it to 4∫₀^{π/2}(1−cosθ)/sin²θ dθ. Hence the union of these pair events recovers the entire first-order constant of the missing tail. This matches the upper bound from exact survival subtraction, so configurations not accounted for by the pair have vanishing conditional probability in the ordered limit. On each fixed-ε pair event, the remaining unscaled mass has the stable jump intensity truncated at εu, independently of the selected pair and its positions given T. Letting u grow removes that cutoff; then letting ε decrease controls the omitted conditional mass. This proves the joint claims, in particular W/u⇒X+Y in this rare sector.

Unlike the [Gaussian-type large-total split](https://github.com/eliottcassidy2000/abstract-structures/blob/27eb91f2aa1a0e4d35644331980e6102169ad2f8/research/project03-large-total-spine-poisson-dirichlet-law.md), the number of exceptional pieces is exactly two in this limit, forced by a strict cap on each jump and the tail coefficient it leaves. Both results are in limiting probability models; no finite verification or arithmetic transfer follows.
