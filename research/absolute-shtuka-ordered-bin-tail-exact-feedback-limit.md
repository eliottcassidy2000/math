# Exact feedback value for a thick ordered-bin winner tail

Let V(a,A) be the remaining objective supremum in the [ordered-bin Gaussian construction](./absolute-shtuka-ordered-bin-tail-cubic-budget.md), with last width a and total A. If a/A→alpha>0 as A→∞, then the normalized deficit A³(1/A−V(a,A)) **converges** to F(alpha), not just to an interval of possible asymptotic values.

Here is a one-state recursion specifying the limit. Put F_0=1/3 on [0,1], and leave F_k(0)=1/3 at every stage. For alpha>0 let
```
F_(k+1)(alpha) = min_(0<=p<=1) [p²/alpha + (1-p)³ F_k(p)],
F(alpha) = lim F_k(alpha).
```
The reset p=0 is an ideal thin continuation, not a zero-width bin. Finite paths with positive p and then a thin tail realize the corresponding upper bounds. For alpha=1/2 a rational sequence gives F(1/2)<0.2094, improving the [one-switch coefficient 0.24839](https://github.com/eliottcassidy2000/math/blob/cfa6ae4b8627644e1f52f9f459d5104667385a33/research/absolute-shtuka-ordered-bin-tail-thick-prefix-one-switch.md). The precise numerical optimum is not claimed.

## Limit from both sides

At a state (a,A') with alpha'=a/A', appending a bin of fraction p of the new total incurs deficit A'^(-3) p²/(alpha'+p/A'^2). The next scale is A'/(1-p); hence (1-p)³ is the exact discount. The stopping deficit is A'^(-3)/(alpha'+A'^(-2)). With any fixed finite list of positive p<1, all integer-construction feasibility inequalities become true for sufficiently large starting A (choose rational p), so passing to the continuous stage costs and applying a thin tail proves the limsup bound. The option p=1 is never needed, as its cost alone is at least 1. By continuity of the input state the same reasoning works along a/A→alpha.

For the other direction put delta=A^-2 and 0<eta<1, and look at **any** finite exact continuation. Up to first entry to alpha'<=eta, the stage-cost ratio exact/continuous is at least 1/(1+delta/eta). On first entry there, the cubic potential of the preceding paper bounds the remaining normalized cost below by (1−eta−delta)_+³/3 >= 1/3−eta−delta. If the exact continuation terminates first, its stopping cost is at least 1/(1+delta), which exceeds 1/3 for large A. Replacing either endpoint by the ideal terminal cost 1/3 changes the lower bound by at most eta+delta, since the discount is at most one. Thus, for every exact continuation, its normalized cost is at least F(a/A)/(1+delta/eta)−eta−delta. Choose eta=1/A. This comparison is uniform in the number of stages, including paths with arbitrarily many tiny bins. Continuity of F below proves the liminf bound.

## Structural facts

Every F_k is nonincreasing in alpha and the sequence decreases pointwise in k, by monotonicity of the recursion and F_1<=F_0. Each is also 1-Lipschitz. Inductively the expression on the right cannot minimize at p>=alpha: the derivative there, almost everywhere, is at least 2p/alpha−(1-p)²−(1-p)³, positive on p>=alpha>0 and in a left neighborhood of alpha. This uses 0<=F_k<=1/3 and the inductive 1-Lipschitz bound; no differentiability of the optimizer is needed. At 0<a<b, using a minimizer p<=b for F_(k+1)(b) bounds the decrease by p²(1/a−1/b)<=(b/a)(b−a). Partitioning [a,b] and taking the mesh to zero proves the Lipschitz estimate there. At zero it extends by the lower bound F_k(alpha)>=(1−alpha)^3/3 from the cubic potential with delta=0 and terminal 1/3.

The pointwise limit is therefore continuous and convergence is uniform, by a finite mesh and the shared Lipschitz bound. The minimum equation passes to the limit. Because F(alpha)<=F_1(alpha)<1/3 for alpha>0, any optimal next fraction is positive. The preceding derivative bound applies to F as well and forces p<alpha. Iterating any choice of optimal p gives states strictly decreasing to zero: a positive limit would by continuity be an optimal next fraction equal to the current state. Unwinding the equation gives the exact limiting cost of this optimal feedback, with the remaining thin contribution evaluated as 1/3 at the limit (weighted by the cumulative discount). This does not assert that an infinite rational sequence of bins is itself a finite score-law construction.

There is also a sharp first derivative at the thin endpoint:
```
F(alpha) = 1/3 - alpha + o(alpha)   as alpha decreases to zero.
```
For fixed k, write F_k(alpha)=1/3−c_k alpha+O_k(alpha²). The expansion in the minimum is uniform for p<=alpha by the preceding properties. Its linear correction is p²/alpha−(1+c_k)p, so c_(k+1)=(1+c_k)^2/4 with c_0=0. These numbers increase to 1. Compare F<=F_k and then let k grow, using F>=(1−alpha)^3/3 for the reverse slope bound.

## Exact upper witness for a half-width state

Take successive p numerators with denominator 1800, followed by the thin terminal. The backward one-line update is exact.
```js
const path=[309,155,93,62,44,33,26,21,17,14,12,10,8,7,6,5,4,3,2,1].map(BigInt);
const D=1800n; let num=1n,den=3n;
for (let i=path.length-1;i>=0;i--) {
  const a=i?path[i-1]:900n,b=path[i];
  num=b*b*D*D*den+(D-b)**3n*num*a;
  den*=a*D**3n;
}
if(10000n*num>=2094n*den) throw "bound";
```
The recursion optimizes the tail of the specific ordered-bin covariance construction. It does not decide the best earlier prefix, the unrestricted winner quota, or an arithmetic gluing claim.
