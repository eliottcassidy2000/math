# When the hidden Hamilton bias can actually delete a Gram dimension

[Euler's Gram signature](https://github.com/eliottcassidy2000/math/commit/3ef3577c1a3dde082ae350651a0c8610cc2871ef) gives a potential saving of one point in the dimension bound. Here is an exact criterion for achieving that loss with *positive real weights*. It rules the loss out for every order **2 through 24** and every n≥4 with r<n, and for every r≥2 when n≥4r². The first-order equality case is different: it occurs precisely when n is a square. All statements concern the dimension bound, not its attainability by a bank with exactly that size.

## Discrete Gaussian quadrature criterion

Use signed sum s=sum X_i, with grid −n,−n+2,...,n. The degree-j elementary character sum is the Krawtchouk polynomial K_j(s), defined by the coefficient of z^j in

    (1+z)^((n+s)/2) (1−z)^((n−s)/2).

Its leading coefficient is 1/j!, and its parity is j. Define A_j(s)=K_j(s)+K_(j−2)(s)+..., with D_j=A_j(n). For 1≤r≤n/2, a bank reaches the positive bias bound α=1/sqrt(D_r D_(r−1)) if and only if the r roots of

    P_r(s) = r! [ A_r(s) − sqrt(D_r/D_(r−1)) A_(r−1)(s) ]

are all distinct points on the grid. The negative bias case follows by global bit reversal.

For necessity the Gram null vector is precisely the displayed polynomial before normalization, so every occupied shell is a root. On polynomials of degree at most r the evaluation Gram has exactly one null direction: the full degree-r Gram has only that kernel, and its sole kernel polynomial is symmetric. Hence a law on fewer than r shells is impossible.

For sufficiency, prescribe the truncated functional with fair even moments and common odd bias at the proposed boundary, then restrict it to the polynomials in s. Its Gram is positive semidefinite and positive definite on degrees at most r−1, with P_r orthogonal to all polynomials through degree r. If its r distinct roots lie on the grid, let l_i be their Lagrange basis polynomials. Weights w_i=E[l_i] are exactly E[l_i²]>0, since l_i²−l_i is divisible by P_r with quotient degree ≤r. Division by P_r shows that these weights reproduce the functional on every polynomial of degree ≤2r. The elementary expansion of s^k has coefficient (n)_k on the exchangeable squarefree moment of size k, and only lower degrees besides it; thus spreading each weight uniformly on its shell realizes the entire truncated cube functional.

## The integer root sum excludes the loss

The sum of the roots is r sqrt(D_r/D_(r−1)); it must be an integer of parity rn. By Pascal, D_j=sum_(k=0)^j binom(n−1,k). Multiplying binom(n−1,k) by n−1−k and moving it to the next binomial yields the exact identity

    r² D_r/D_(r−1)
      = r(n−r+1) + 2r · [sum_(k=0)^(r−2) (r−1−k) binom(n−1,k)] / D_(r−1).

For r≥2 the correction is positive. If t=(r−1)/(n−r+1)<1, consecutive ratios down from binom(n−1,r−1) are ≤t. Hence the correction is at most 2rt/(1−t)², strictly under 1 at n≥4r². The squared root sum then lies strictly between consecutive integers, so there is no rank loss. For example at r=2 the correction is 4/n, ruling out all n>4 immediately; n=4 gives squared root sum 7, not a square. At r=1 the sole root is sqrt(n), giving the stated square criterion and the actual positive law, uniform on that shell.

If 2r≥n and r<n, full moment recovery up to endpoints gives |α|≤2^(1−n) by nonnegativity at both endpoint words. Since D_r D_(r−1)<2^(2n−2) in this range, Gram equality is again impossible. For 2≤r≤24 the only remaining region is 2r≤n<4r². The following exact integer check finds no squared root sum of the right parity there (therefore no need to isolate any roots):

```python
from math import isqrt
for r in range(2, 25):
    for n in range(2*r, 4*r*r):
        b = d = 1
        for j in range(1, r+1):
            b = b*(n-j)//j
            before = d
            d += b
        q, rem = divmod(r*r*d, before)
        a = isqrt(q)
        assert rem or a*a != q or (a-r*n)%2
```

These are support obstructions even for irrational positive weights. They are stronger than ruling out equality merely when D_r D_(r−1) is nonsquare and equal weights are required.

Three archive lenses: [the Berggren complement](./kaczynski_berggren_projective_seam_all_ternary_levels_20261212.md) separates algebraic motion from existence on a specified integral grid; [Rule 30's signed pair transfer](./kaczynski_rule30_signed_pair_transfer_exact_mixed_period_drops_20261212.md) distinguishes candidate spectral loss from realizable cancellation; [the elliptic six-phase table](./kaczynski_elliptic_packet_addition_43_collision_ratios_20261212.md) reads a loss by identifying exactly when its algebraic collision belongs to the physical register. The present theorem is finite and does not claim any arithmetic-geometric descent bound.
