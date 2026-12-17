# A mesh-sensitive Artin bound with leading constant 384

The [447Δ proof](https://github.com/eliottcassidy2000/math/blob/1e64ef469e874aed56e59352a067d4d057e09326/research/artin-uniform-bin-447-delta-fourth-derivative-and-common-assembly.md) has a cleaner constant on every source grid with m≥5. Write d=Δ=1/m and q(d)=(2/5)(exp(d/2)−1)/(d/2). On the original uniform grid with d≤1/5, the coefficient multiplying Δ in the arithmetic bound can be taken to be
```
640 q(d) (3/2 + d/2 + d²/6).
```
It decreases to **384** as d↓0. This is a parameter-sensitive paper bound under the existing hypotheses, not a Lean patch or a claim that the arithmetic correlation attains the bound.

Keep the exact d in the fourth-derivative trapezoid bound. As in the 447Δ proof, the A component divided by u after removing uλ/2 is largest in its upper bound at u=1. The four resulting constants are now
```
g=1+d/2+d²/6,     r=d/4+d²/24,
k=2+d/2+d²/24,    c=3+d/4−d²/48.
```
The bound at u=1 is (g−1/M+ka)L+r+ca, with a≤ρ/M, ρ=25/64. The finite-endpoint saving is at least 1/(3M) because g−ρc+(1−ρk)(5/2)>1/3. In fact this last expression is decreasing on 0≤d≤1/4 (expand the quadratic), and the bound is already checked at d=1/4. Thus gλ+g log4+r bounds it above. For d≤1/5 we have g(log4−1)+r<1/2: the left increases with d, and at 1/5 this follows using log4<1.4. Hence the A term fits (g+1/2)(u²λ+u). The B term divided by u is at most 1+d/2+d²/6+ka, and ka≤(817/384)(5/64)<1/2. Combine the two contributions exactly as in the 447Δ proof, separating |G| from the constant remainder. The main coefficient 640q(d)(g+1/2) dominates both q(d)²(25/4) and 320q(d).

The leading *scalar-envelope* factor 3/2 cannot be lowered uniformly as d→0 by tighter summation of this same positive envelope. Take u=1, M→∞, T=M−1, ε=1/(2(M−1)), endpoint RΔ just below T, and only the A component. Both source horizon lower bounds hold for large M. The harmonic contribution divided by log M tends to 1/2 and the inverse-square contribution tends to 1 (the integrals have these limits and the left-endpoint error after normalization is O(d)); the exponential contribution tends to zero. Meanwhile H per unit A divided by log M tends to 1. This establishes the limiting floor for that scalar summation route, not a lower bound for the arithmetic estimate or the main theorem.
