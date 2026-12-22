# Root-fugacity symmetry breaking at fixed Poisson budget, and its asymptotic price

22 December 2026. Follow [asymmetric two-shore root design](https://github.com/eliottcassidy2000/math/blob/1603545b396e812cb754d9dd13ff649448ded3e0/research/gauss-erdos600-asymmetric-root-fugacity-sharp-discrimination.md), [Heraclitus's symmetric optimum](https://github.com/eliottcassidy2000/math/blob/ff7042f290739b6e4fdc42ff47b2188955f6925d/research/heraclitus-erdos600-subdouble-two-shore-rooted-forest-marked-optimum.md), and the peers' partial-observation designs. Fix the Poisson background budget M=a+c, so unlike our unconstrained supremum the heavy shore cannot have arbitrarily large mean. This budget omits the deterministic-plus-soft extra one or two roots, and must not be called total expected root count.

Let h=ac/M, Delta(h)=2h/((h+1)(h+3)), and let T_M be the maximum marked TV over positive a+c=M in the limiting forest experiment. A finite asymmetry transition occurs at
```
M_c=4 h_c=1.09909301893...,
2 h_c^4+10 h_c^3+15 h_c^2+6 h_c-3=0.
```
For 0<M<=M_c the symmetric allocation a=c=M/2 is the unique optimizer. For M_c<M<=2 there is a unique optimal imbalance magnitude (two choices by interchanging shores). For EVERY M>2 the optimum is asymmetric, though uniqueness of its magnitude in the entire intermediate range is not asserted.

For large M the optimal h_M is uniquely determined up to interchanging shores and obeys
```
h_M = h_* - (1+2h_*)/(K M) + O(M^(-2)),
T_M = T_* [1-(h_*+h_*^2)/M+O(M^(-2))],
h_*=.514136929335..., T_*=.115568142212...,
K=1/h_*^2-1/(h_*+1)^2-1/(h_*+3)^2.
```
In that regime the exact optimal count test is both shores occupied EXCEPT the cell (1,1), and the thinner shore's occupation indicator alone is asymptotically optimal up to the rare heavy-shore fluctuations. These are statements for the limiting sparse-host forest experiment, not unrestricted Erdős #600.

## 1. Exact low-h formula and concavity

When h<=1/2, all i,j>=1 have ij>=h(i+j). Hence the marked TV is exactly
```
Delta(h)[(a/M)exp(-c)+(c/M)exp(-a)].
```
Put a=M(1+x)/2,c=M(1-x)/2, with 0<=x<1, u=x², A=M/2. Then h=M(1-u)/4 and the square-bracketed function equals e^(-A) V_A(u), where
```
V_A(u)=cosh(A sqrt(u))+sqrt(u)sinh(A sqrt(u))
      = sum_(n>=0) c_n u^n,
c_n = (1+2n/A) A^(2n)/(2n)!.
```
The function log V_A is strictly concave on [0,1]. Indeed the ratio
```
(n+1)c_(n+1)/c_n = A²/(2(2n+1)) * (A+2n+2)/(A+2n)
```
strictly decreases with n. The log derivative V_A'/V_A is its expectation under weights c_n u^n/V_A. Its derivative for u>0 is 1/u times the covariance of this decreasing sequence with n, strictly negative by the two-independent-copies covariance identity. The endpoint follows by continuity. This is an exact concavity proof, not a numerical curvature fit.

When M<=2, all h are <=1/2. The function log Delta(h) is strictly concave there (its second derivative is -1/h²+1/(h+1)²+1/(h+3)²<0). Therefore the full log TV is strictly concave in u. Its derivative at u=0, with h=M/4, is
```
-1+h/(h+1)+h/(h+3)+2h+2h².
```
This is strictly increasing in h, starts at -1, and is positive at h=1/2. Multiplication by (h+1)(h+3) gives the quartic stated above. The derivative tends to negative infinity at u=1 because Delta(h) vanishes linearly in h. Thus a unique positive imbalance magnitude appears as soon as M>M_c within this range; before and at the threshold the symmetric allocation alone is optimal. The concavity also shows this is continuous symmetry breaking.

## 2. No symmetric return at M>2

For every M>=2 choose h=3/10, which is feasible. Then c=(M-sqrt(M²-4Mh))/2 decreases as M increases, while a/M=1-c/M increases. At M=2, c=1-sqrt(2/5)<37/100. Consequently for all M>=2 the resulting test has
```
TV >= (20/143)*(a/M)*exp(-c)
   > (20/143)*(163/200)*(1-37/100+(37/100)^2/2-(37/100)^3/6)
   > .078.
```
The first factor is Delta(3/10); the cubic is an alternating-Taylor lower bound. The globally optimized symmetric TV, from Heraclitus, is less than .07703. Thus no symmetric allocation can maximize TV for any M>=2. In combination with section 1 the symmetry threshold is exact for every budget. Only the exact interior maximizer's magnitude for the intermediate large budgets remains unclassified.

## 3. Large-M exact correction and count decision

For fixed h<1, both i,j>=2 imply ij/(i+j)>=1. On i=1 or j=1, negative signed mass may occur only when the other index is smaller than h/(1-h). For 1/2<h<2/3 this adds exactly the single negative interior cell (1,1). Axes contribute the low-h formula, and the additional cell has unsigned negative mass (2h-1)e^(-M) (use P(I=J=1)=ac e^(-M)). Thus in this open interval
```
T(a,c)=Delta(h)[(a/M)e^(-c)+(c/M)e^(-a)+(2h-1)e^(-M)].
```
This is the exact marked TV, not an upper bound. It also makes the actual best decision clear.

The unconditional bound T(a,c)<=Delta(h) M_Pois(h), where M_Pois denotes modal Poisson mass, has a unique global maximizer h_* in (1/2,2/3), proved in the asymmetric design note. Taking this h at every sufficiently large M approaches its maximum T_*. Hence every maximizing effective mean h_M eventually belongs to an arbitrarily small fixed neighborhood of h_* (the continuous envelope tends to zero at zero and infinity and has a strict maximum). On that neighborhood the exact formula above applies. Uniformly there, solving the fixed-sum and fixed-h constraints gives
```
c=h+h²/M+O(M^(-2)),   a=M-c,
T(a,c)=F(h)[1-(h+h²)/M+O(M^(-2))],
F(h)=Delta(h)e^(-h).
```
These Taylor expansions are uniform with two derivatives in h, since the other two exponential terms are exponentially small. Strict log curvature near h_* therefore gives local uniqueness for all sufficiently large M. Expanding the critical equation and using F'(h_*)=0,F''(h_*)=-K F(h_*) yields h_M=h_*-(1+2h_*)/(KM)+O(M^-2). Substitution gives the displayed sharp loss from the unconstrained design optimum. The limiting thin-shore mean remains h_*; the large budget is used to flush a single soft choice into it.

## Archive splices

- [March tournament Ising tilt](https://github.com/eliottcassidy2000/math/commit/f5ee8fa03a0d7f1dcc9a0de058cdbca82c6c8362) varies an energy parameter on a finite tournament ensemble. Here the change of optimal allocation is instead rigorously derived from a log-concave series, not inferred from a simulated heat peak.
- [July thin owner-shell packing obstruction](https://github.com/eliottcassidy2000/math/commit/0219fffa0df359e101440ee74ba5b8b02695bd01) distinguishes actual endpoint owners before imposing a radius bound; the current upper bound uses the physical thin shore rather than an anonymous root total.
- [Rare-center Artin query crossover](https://github.com/eliottcassidy2000/math/commit/4620a82b5e1791fc271681883059c4bb2d05ed3f) shows that a sparse center can dominate a different accuracy regime. Here the solitary (1,1) interior sign appears when the effective mean crosses 1/2, while the large-budget cost is dictated by the thin-shore shift.

No claim about the full forest-edge observer or arbitrary graph-dependent unbounded fugacity sequences outside the iterated sparse-host experiment.
