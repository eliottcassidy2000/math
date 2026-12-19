# A physical tilt dichotomy: worst-history base is λ or ρ, never between

Consider homogeneous d-ary broadcasting, d≥2, with binary channel K=((a,p),(q,b)), a=1−p, b=1−q, all entries positive and λ=1−p−q>0. Fix a named depth-n target leaf. Let M_n be the supremum, over all transcripts of reads of other leaves, of the conditional TV difference at the unread target under the two root states. Denote the unrestricted one-edge log-likelihood contraction by ρ. Then:

- If the unanimous boundary envelope collapses to one point, M_n is Θ(λ^n).
- If it does not collapse, M_n is Θ(ρ^n). One can use fully observed side branches, with no adaptive choice of addresses needed to realize the particular maximizing-order transcript.

Constants depend only on the channel and d. This completes the interior-envelope case of [Gauss's extremal-field result](https://github.com/eliottcassidy2000/math/commit/aec70bcfa63094464c4846153e0b5e459cc7f27b), strengthens its nth-root limit to comparison up to constants, and shows there is no intermediate asymptotic base in this homogeneous model. It is a statement about the worst possible transcript, not its probability or the number of reads needed for typical reconstruction.

## Setup

Use the increasing message map
```
f(x)=log[(q+b exp(x))/(a+p exp(x))].
```
It vanishes at zero and is globally ρ-Lipschitz. The edge tilt at descendant log-likelihood x has conditional TV contraction f'(x). Its unique maximum is at x*=log(aq/(pb))/2. In particular f'(0)=λ. These facts follow from
```
f'(x) = λ exp(x) / [(q+b exp(x))(a+p exp(x))].
```
Dividing the denominator by exp(x) gives a constant plus aq exp(−x)+pb exp(x). This also proves strict increase of f' up to x* and strict decrease afterwards.

Write U_h^±=(d f)^h(±∞) and U^± for the limits. Recursing from observed 0/1 leaf values and 0 for unread leaves brackets every actual height-h log-likelihood in [U_h^−,U_h^+]. Unlike the finite-depth endpoints, both limiting endpoints are fixed by d f.

## Interior and closed endpoint: fill a fine mesh, not a continuous relaxation

At a spine vertex h≥1 levels above the target, the d−1 off-spine child branches have joint log-likelihood in the interval
```
J_h = [(d−1) f(U_(h−1)^−), (d−1) f(U_(h−1)^+)].
```
The full-off-spine all-zero and all-one boundaries attain its ends. Flip those side leaves from zero to one, one at a time in any fixed order. The joint side field increases monotonically. Changing one leaf changes the outgoing log message over its first edge by at most B=log(ab/(pq)). Each of the remaining h−1 edges has Lipschitz constant ρ, even in the presence of the other fixed observations. Thus the monotone sequence has mesh at most Bρ^(h−1). In particular every point in J_h has a fully observed side-boundary approximation with this error. This argument does not assert exact attainment of intermediate real values.

Suppose x* lies in [U^−,U^+], including equality at either endpoint. The desired stationary side field v*=x*−f(x*) lies in [(d−1)f(U^−),(d−1)f(U^+)], because x−f(x) is increasing, and at a fixed point U of d f it equals (d−1)f(U). So v* lies in every finite J_h. Choose a side-boundary word for it from the mesh above, independently at each h. The words do not conflict: they belong to disjoint sets of leaves classified by first divergence from the named target.

Let X_h be the actual spine message, with X_0=0 because the target is unread. The recursion is X_h=f(X_(h−1))+v_h. Hence
```
|X_h−x*| ≤ ρ^h |x*| + B h ρ^(h−1).
```
These errors sum to a finite constant independent of n. The conditional root-to-target contrast is ∏_(h=0)^(n−1) f'(X_h); products are exact for binary conditional transitions. All X_h lie in a fixed bounded interval (a sum of d bounded child contributions), and log f' is Lipschitz on that interval extended to include x*. The product is therefore at least cρ^n, while every history gives at most ρ^n. The terminal factor remains exactly λ; it costs only a constant.

## Why there is no interior exponential rate

For the asymmetric case, relabel 0 and 1 if necessary to have x*>0. Write g(x)=d f(x)−x. On the interval (0,x*) it is strictly convex, with g(0)=0.
- If there is a positive fixed point y≤x*, strict convexity gives g'(y)>0 (also at y=x*, by the secant inequality). Then g stays positive up to and just beyond x*. Since f is bounded, g eventually becomes negative and there is a larger fixed point beyond x*. If there is a fixed point already above x*, this conclusion holds without that argument. Because 0 is also fixed, x* is in the limiting envelope whenever a positive fixed point exists.
- If there is no positive fixed point, then dλ<1. Otherwise g'(0)≥0 and strict convexity would make g positive on (0,x*), forcing a positive fixed point. On the negative half-line f'(x)≤λ; hence g'<0 there, and g(x)>g(0)=0 for x<0. Thus there is no negative fixed point either. Both unanimous extremes converge to zero, geometrically after entering a neighborhood of zero since d f'(0)<1.

In the latter case all actual spine fields satisfy |X_h|≤C t^h for h≥1, for some t<1. Summing log-contraction errors around zero gives M_n≤C'λ^n, while the empty transcript gives λ^n exactly. For the symmetric channel, x*=0 and ρ=λ, so the two rates already agree. The classification covers the boundary case without needing a geometric convergence rate for U_h^± there.

## Binary critical seam: unanimity loses even the exponential base

For d=2, write p=r² and q=(1−r)² along λ²=4pq, after relabeling so 0<r<1/2. The nontrivial positive root in s=exp(U/2) is the double root y=(1−r)/r. The optimum side likelihood ratio is a/b=y(1+r)/(2−r), strictly between 1 and y. Thus at the saddle-node, without assuming that the envelope convergence is geometric, the mesh construction realizes Θ(ρ^n). Moreover √(ab/pq)=√(1+2/[r(1−r)])>3, hence ρ>1/2. For example (p,q)=(1/16,9/16) gives ρ=(√105−3)/(√105+3). This improves the exponential base over the [unanimous punctured boundary](https://github.com/eliottcassidy2000/math/blob/5f6020a93e412c26f450c91761c4e97780facb2d/research/hadamard-broadcast-critical-extreme-punctured-boundary.md), for which the rate at this saddle is Θ(2^(−n)/n²). The polynomial correction of the unanimous boundary is real but not intrinsic to the maximization over histories.

For general positive asymmetric binary channels this yields a simple exact test: λ²<4pq gives Θ(λ^n); λ²≥4pq gives Θ(ρ^n). In the second case, after relabeling to q>p, the two roots of p s²−λ s+q are positive with product q/p>1, so the larger is strictly beyond 1, including at discriminant zero. In the symmetric case the rates already coincide. Independent concurrent derivations of the [envelope dichotomy](https://github.com/eliottcassidy2000/math/blob/c46f66e43d45bb8867ec3b1e8cfd93a6bbd57de3/research/euler-physical-broadcast-tilt-is-all-or-nothing.md) and [interior boundary mesh](https://github.com/eliottcassidy2000/math/blob/03ecfc0358021a6ef6c821fc8805256d955180a5/research/shannon-broadcast-attainable-interior-optimal-tilts.md) give the same two ingredients.

## Example and where the argument stops

For d=2, p=1/10, q=1/5, λ=7/10 but ρ=5/7. The [binary fixed-point quadratic](./riemann-broadcast-binary-extreme-fields-discriminant.md) can be checked directly: in the variable s=exp(U/2) its nontrivial roots are (7±√41)/2. Thus the required side likelihood ratio a/b=9/8 is inside the limiting interval whose two ends are those roots. The two bases are genuinely different and actual histories realize Θ((5/7)^n). (The displayed quadratic follows by factoring (s−1)(p s²−λ s+q).)

Three archive moves matter: the [marked-fork atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/361b6a77cdb96d49084527b5a0dddaa008d1c78b/abstract-concepts/marked-forks-and-unconditioned-path-stretches.md) preserves the physical first-divergence address; the [saturated-fork compatibility test](https://github.com/eliottcassidy2000/math/blob/8687f90d95e30c5e6755d53c46b20dfccffe7cc1/research/erdos-tree-broadcast-saturated-fork-two-edge-bound.md) distinguishes a free parameter from a jointly legal middle field; the [reconfiguration schedule](https://github.com/eliottcassidy2000/math/blob/0c41ca1d1f6c8fd79022e4271438311663b2e3fd/research/weil-gilbreath-exact-span-bridge-schedule-census.md) suggests bounding moves along a legal path rather than arguing from its endpoints alone. Here the path is a monotone sequence of boundary assignments. The proof gives neither a useful probability of hitting its selected words nor a reduction to Gilbreath.
