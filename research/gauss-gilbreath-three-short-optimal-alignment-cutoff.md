# The optimal alignment cutoff for the three-short two-equal-run sieve

In [Lagrange's three-short construction](https://github.com/eliottcassidy2000/math/blob/feb26949bb384bc770f9c906ceaa07a8aee19762/research/lagrange-gilbreath-three-short-unbalanced-runs-19-over-50.md), use arc lengths a,a,c with c=3−2a, and let p/M=x. For 9/8≤a<6/5 the optimal switch from forced alignment to the orthogonal tail sieve is **exactly α=a+c**. This is the optimum of the budget α/2 plus the integrated forbidden fraction, not a claim about every possible wheel construction. Solving the resulting one-variable equation improves the asymptotic upper coefficient for log B divided by depth to **0.37981185…**, along odd dyadic exponents. The rational bound 14243/37500≈0.37981334 follows without using a numerically specified run length. Nothing here proves actual consecutive-prime occurrence.

Let F_a(x) be the fraction of phases d mod x at which arcs of lengths a,a,c starting at 0,d,2d cover the x-circle. The existing tail formula gives F_a(x)≤1/2 for x≥α, with equality at α. The missing half of the optimization is that **F_a(x)≥1/2 throughout a≤x≤α**.

* For x≤4a/3 the first two arcs alone cover on phases d∈[x−a,a], a fraction (2a−x)/x≥1/2.
* For 4a/3≤x≤α, we have x≥2c (a≥9/8) and x<2a. On the negative half-circle write d=−e. If e≤c the final two arcs connect, and coverage is equivalent to e≥(x−a)/2. If e>c, the first reaches the last directly because x−a≤c. These pieces have total width a/2. On the positive side, e≤x/2<a, so the first two arcs connect and coverage is equivalent to e≥min(x−a,(x−c)/2). Its width is max(a−x/2,c/2). Thus the total forbidden width is at least (a+c)/2=α/2≥x/2.

Accordingly the derivative of the budget α'/2+∫_(α')^3 F_a(x) dx with respect to its cut α' is nonpositive before α and nonnegative after. At its minimizer, let q=a+2c=6−3a. The budget minus a is
```
T(a) = α/2 + (3α/2) log(q/α) − (q−α)
             + (3/2) log(3/q) − (3−q)/2 − a .
```
This is strictly decreasing: differentiating under the integral gives T'(a)=−1−(3/2)log(q/α). The sign changes between 1.13943554 and 1.13943556. The sign check can be done using the first 30 terms of 2Σ w^(2j+1)/(2j+1) for log z, w=(z−1)/(z+1), and error ≤2w^61/[61(1−w²)] in absolute value with |w| in the bound. The root a* is approximately 1.1394355495. Taking fixed a>a* then b>a sufficiently close, the existing CRT rounding argument applies unchanged; taking a and b down to a* gives coefficient a*/3. Alternatively a=14243/12500 makes T(a)<−0.0000066.

The useful structural point is the half-coverage boundary. Before it, forcing a common phase costs less than paying the orthogonal tail; after it, continue the sieve instead. This is the same distinction between local overlap and successful full gluing described in the [observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), but here both sides of the threshold are computed rather than extrapolated from the equal-run case.
