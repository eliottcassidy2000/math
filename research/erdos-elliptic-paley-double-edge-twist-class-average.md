# The double-edge elliptic probe splits exactly by quadratic parameter class

[Lagrange's two-factor averages](https://github.com/eliottcassidy2000/math/blob/8d7b3327c19a935b00adc9911f631a0dfd29acce/research/lagrange-elliptic-tournament-double-edge-family-average.md) give the combined trace over all smooth parameters of the shared-coordinate tournament probe. A shift average gives a different partition: over q≡3 mod 4, the genus-two trace total on the **square-parameter half is exactly zero**, not just o(q). Any residual total is entirely on the nonsquare half. This is a finite-field point-count identity, not a Mordell–Weil or BSD rank statement.

Let q have characteristic ≥5, χ be its quadratic character with χ(0)=0, and f_a(x)=x³+ax. Put
     
    D_a(h)=Σ_x χ(f_a(x))χ(f_a(x+h)),    U_a=Σ_x χ(f_a(x)).

The statistic D_a(h) is the signed paired-triangle count in [Euclid's marked probe](https://github.com/eliottcassidy2000/abstract-structures/blob/03f46d8aad932301cd82c4e82a0636a43dee2b95/abstract-concepts/elliptic-shifted-double-edge-tournament-probe.md). Normalize to h=2. For each ε∈{+1,−1}, choose any a≠0 with χ(a)=ε. Then the exact class sum, including singular fibers within that class, is

    Σ_(b: χ(b)=ε) D_b(2)
       = (U_a² − q + 2 + χ(−1) ε)/2.

In particular U_a² depends only on the class, not the representative.

## Trading parameter class for marked shift

If h=2d then substituting x=d z gives D_a(2d)=D_(a/d²)(2): the character factors from d³ cancel in the product. As d runs through K^× the parameter a/d² covers its quadratic class twice. On the other hand summing the autocorrelation over all h gives U_a², since x and x+h range independently. The h=0 summand is q−R_a, where the number of roots of f_a is R_a=2+χ(−a). Subtracting proves the class identity. For an independent consistency check, scaling x by c shows U_(ac²)=χ(c) U_a.

## Remove singular parameters

For q≡3 mod 4, x↦−x gives U_a=0. In the normalized marked family the singular parameters are 0,−1,−4. The two nonzero singular parameters are both nonsquares. For a smooth b the genus-two trace is −1−D_b(2), because its even-degree monic polynomial has two rational points at infinity. The square class contains (q−1)/2 smooth parameters and has D-sum (−q+1)/2, so its genus-two trace total is exactly zero.

On the nonsquare class use the removed values D_(−1)(2)=−T_*−2 and D_(−4)(2)=−1−2χ(−2), from the two-factor table, with T_* the trace of y²=x(x−1)(x−4). The smooth nonsquare total is therefore −2−2χ(−2)−T_*, equal to the entire smooth total. For q≡1 mod 4 the class identity still holds; summing the two identities and using D_0(2)=−1 and the all-parameter double-edge total also yields U_square²+U_nonsquare²=4q. This last formula is an elementary second-moment check, not a uniformity assertion across general elliptic families.
