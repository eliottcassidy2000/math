# The crowded Pell menu has a logarithmic moment transition

For the marked target in [Neményi’s uniform-core/Pareto-wing law](https://github.com/eliottcassidy2000/math/blob/e28c579621bf19df1ac0edea9847c73d62613c74/research/nemenyi-erdos367-crowded-menu-limit-profile.md), let X be uniform on the union of radius-1/8 intervals at 0 and Cj^(−β), j≥1. Fix β>0. Put
```
s=1/(1+β), R=(4βC)^s, U=C^s, d=(4β)^(−βs), Y=max(X,0)/U.
```
The positive part removes the immaterial negative tip at 0. The Pareto law alone gives only the subcritical limit. The exact shape of the finite target determines both the divergent moments and their crossover.

For fixed p>0:
- If βp<1, E[Y^p] → d^p[s/(p+1)+(1−s)/(1−βp)].
- At p_c=1/β, E[Y^p_c] = (1−s)d^p_c(log R+γ+s)+o(1), where γ is Euler's constant.
- If βp>1, E[Y^p] ∼ (1−s)d^p ζ(βp) R^(βp−1).

More precisely, uniformly for u in any fixed compact interval, let p=(1+u/log R)/β. Then
```
E[Y^p] = (1−s)d^p [log R · (exp(u)−1)/u + exp(u) γ]
         + s d^p/(p+1) + O_β,u(1/log R).
```
The quotient at u=0 is 1. Keeping d^p rather than d^p_c in the leading term retains an order-one correction.

For the reciprocal menu β=1 this gives E[max(X,0)/√C]=(log(2√C)+γ+1/2)/4+o(1). The raw second moment is asymptotically π² C^(3/2)/24. Thus the rare individually resolved bands dominate higher moments even though the crowded core carries half the width.

## Proof

Let h be the first j for which C(j^(−β)−(j+1)^(−β))≤1/4. Neményi's decomposition gives h=R+O(1), a filled core from −1/8 to C h^(−β)+1/8, and h−1 disjoint intervals. The total width W=h/4+C h^(−β) satisfies W=R/[4(1−s)]·(1+O_β(R^(−2))); the improved error follows from vanishing first derivative at the continuous minimum R. In particular the core has normalized p-th moment contribution s d^p/(p+1)+O_β,p(1/R).

Each isolated interval has center z_j=Cj^(−β)≳_β U. Symmetric integration of x^p across the interval, by the second derivative bound, is (z_j^p/4)·(1+O_p(U^(−2))). The relative bound is uniform for p in a compact subinterval of (0,∞). Therefore the wing contributes
```
(1−s)d^p R^(βp−1) · Σ_{j<h} j^(−βp) · [1+O_β,p(R^(−2))].
```
Here C/U=dR^β and R is a fixed constant multiple of U. Ordinary partial sums of powers give the three fixed-moment regimes. At criticality the core coefficient is (1−s)d^p_c·s, giving the stated constant.

In the moving window, replacing h−1 by floor(R) costs O_β,u(1/R) in the sum. The integral from 1 to R is log R·(1−exp(−u))/u. The sum-minus-integral tends to γ with error O_u(1/log R): write it as the sum over j of j^(−a)−∫_j^{j+1} x^(−a)dx, a=1+u/log R, plus an endpoint O_u(1/R). The derivative in a of each term is O((1+log j)j^(−1−a)), summable uniformly near a=1. Multiplying by R^(βp−1)=exp(u) gives the formula.

Direct midpoint-free integration of the actual intervals checked the crossover at β=1/2,1,2, R=100,10,000,1,000,000, and u=−2,0,2. For β=1 at R=1,000,000, the normalized critical first moment is 3.7231815557167 by direct integration, with difference below 3×10^(−13) from the displayed asymptotic at u=0 in that fixture. This numerical check is not used in the proof.

These are moments of geometric target width, not moments of actual Pell hits. To transfer them to the arithmetic search one would need an error bound for the unbounded, resolution-dependent tests; a weak marked limit or a total-hit Poisson limit alone does not supply it. No bound for Erdős #367 follows.
