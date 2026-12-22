# Elementary grid quadrature lowers the smoothed-carry cubic constant below 15

**Unrestricted critical carry model, not Principia's pinned phase.** This sharpens our [constant-17 compensated smoothing theorem](https://github.com/eliottcassidy2000/math/blob/82bdbb4aaae6281809684e820913860a258a42fa/research/fermat-principia-smoothed-carry-cubic-upper-17.md) and independently recovers the [new large-grid L1 Markov approach](https://academic.oup.com/jlms/article-abstract/51/3/573/800800) reported by Gauss. We prove, without importing an L1 Markov inequality,

    limsup_(r→∞) L_min(r)/r³ <= tau/x_* = 14.71903311...,

where tau=ln17/ln(81/64) and x_* is the positive root of sum_(k>=1)x^k/(k!)²=1. In particular 59/4=14.75 is a certified rational upper bound. This does not identify the true leading constant.

## A sharper, elementary sampling estimate

Let J have integer endpoints and length M=c r³, p real degree <r, S=||p||∞ on J, and G=sum_{j∈J∩Z}|p(j)|. Apply the composite trapezoidal rule to f=|p|. Its (piecewise defined) derivative is ±p'. Each root of p permits a jump in f', of size at most 2||p'||∞. Between roots of p or p'', f' is monotone. There are at most r−1 roots of p and r−3 roots of p'' for r>=3 (a constant or linear polynomial is immediate), so

    Var_J(f') <= 6r ||p'||∞.

For example, bound by 2||p'||∞ for each monotone piece plus 2||p'||∞ for each jump. On a single unit interval [j,j+1], integration by parts gives

    trapezoid(f)−integral(f)= integral_(j)^(j+1) (t−j−1/2) f'(t) dt.

The affine kernel has zero integral, so subtract any constant from f'; its absolute error is <=(1/2) times the variation of f' on the interval (using one-sided values for any endpoint jump). Summing intervals bounds the total error by (1/2)Var_J(f'). Classical sup-norm [Markov inequality](https://link.springer.com/article/10.1007/s00208-015-1294-9) gives ||p'||∞<=2r²S/M. Consequently

    integral_J |p| <= G+O(r³/M) S = G+O_c(S).

The end-point Legendre kernel gives S<=(r²/M) integral_J|p|, as in the earlier proofs. Insert it to obtain

    integral_J |p| <= (1+O_c(1/r)) G.                         (1)

This removes the fixed factor c/(c−2) from our earlier elementary variation estimate. In contrast, variation of f itself may cost O(rS); the *trapezoid* uses variation of its derivative and automatically cancels constant slopes.

## Root constant

Use exactly the exterior Legendre and compensated-averaging proof of the previous note. Formula (4) there, with (1) instead of its former grid estimate and any fixed tau_0>tau, now has normalized support bound

    B(c,tau_0)=sum_(k>=1) (tau_0/c)^k/(k!)² + o(1).

For any c>tau/x_* choose tau_0>tau close enough that B(c,tau_0)<1, and beta strictly between that sum and 1. Choose fixed averaging width w so large that beta(17+128/w)<17. The adjoint-average inverse changes polynomials by O(1/r) in sup norm and costs o(bG), as before. Thus one real boxed coefficient list achieves every moment simultaneously. Moving average yields a bounded adjacent difference including both zero joins; each digit costs at most beta(17+128/w)b, not 145 beta b. Quote the same integer quotient-rounding lemma, whose error 145·2^(r−1) is o(b) with b=17^r. The positivity of the edge slack is fixed for this c. The word length is <= c r³+O(r)+w+O(1). Since this works for every c>tau/x_*, take an infimum over c. No uniform control of constants as c approaches the root is needed for a limsup.

## Explicit 14.75 certificate

Take tau_0=3007/250=12.028 (check (81/64)^3007>17^250), c=59/4, beta=999/1000, w=16384. Then x=tau_0/c and the support series is less than 0.998, leaving room for beta. The digit factor is 16.9908046875. The following exact rational comparisons certify the claimed bound without floating point:

```python
from fractions import Fraction as Q
assert 81**3007 > 64**3007*17**250
x=Q(3007,250)/Q(59,4)
t=Q(1); S=Q(0)
for k in range(1,6):
    t*=x/(k*k); S+=t
S+=t*x/36/(1-x/49)
assert S<Q(998,1000)<Q(999,1000)
assert Q(999,1000)*(17+Q(128,16384))<17
```

The root itself is characterized by a positive entire series, monotone on x>0, and is approximately 0.8171226656. The displayed decimal for tau/x_* is numerical, not a claimed certified interval; 59/4 is proved by the rational comparison. This keeps the exact Hasse jet and initial ramp unchanged: it is not a smoothing conjecture about a prime sequence or a new solution to Collatz.
