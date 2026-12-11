# Growing critical window joins the broad and subcritical Kummer profiles

Extend the [critical arithmetic calculation](https://github.com/eliottcassidy2000/math/commit/8e70f3b554756f6f2bb1f0269288b484bf2a663f), the [fixed transition parameter model](https://github.com/eliottcassidy2000/math/commit/4cbcc1e933d6ed699ab7d057016fa54f2fc7121b), and the seminar's fixed-b arithmetic extension. Let L=log z, β=1/2+b/sqrt(L), α=β/L, with **|b|=o(L^(1/6))**, allowing b to diverge. Let u=S_α(z) and assume z^B=o(log log X) for a fixed B>4/sqrt(e); the sample is actual primes p≡5 mod 8 in [X,2X].

Write I(b)=integral_0∞ exp(−2by−3y²/4)dy. Uniformly in this growing window,

    log Pr(B_α≥u) =
      sum_(3≤q≤z) log(1/[q(q−1)])
      + (z/L)[(1/2)log L + log I(b) + o(1)].

For bounded b the weighted profile of y=log(q/z)/sqrt(L) tracks I(b)^(−1) exp(−2by−3y²/4) on the positive line after conditioning, as before. There are now overlap limits on both sides:
* If b→+∞, the weighted profile of b y tends to the exponential law of rate 2.
* If b→−∞, the weighted profile of y+4b/3 tends to the centered Gaussian of variance 2/3.
In both cases convergence of the random normalized budget measure is weak convergence in probability.

## Uniform saddle expansion

Use t₀=2e^β and t=t₀+e^β[−(1/2)log L−log I(b)+k]/L. Let g_β(j)=j[−1+2 exp(−β(j−1))], j=1+y/sqrt(L). Then g_β(1)=1, g'_β(1)=−2b/sqrt(L), and g''_β(1)=−3/2+O(|b|/sqrt(L)). Up to the common normalizing terms the positive exponent is

    −2by−3y²/4
      + O([(|b|+|y|)^3 + (1+|y|)log L]/sqrt(L))

on the relevant bands; the saddle correction includes log I(b)=O(1+log(2+|b|)+b²), absorbed here. On the negative-b side the dominant band is y=−4b/3+O(1); on the positive-b side it is y=O(1/(1+b)). The assumed cubic window makes the remainder o(1) on both, even after extending by a slowly diverging standardized radius. To discard the rest in the near region, g_β stays uniformly strictly concave in j around 1. Its perturbed maximum on the negative-b side is at y=−4b/3+o(1), so a Gaussian majorant works about that maximum. On the positive side the derivative at zero is −2b+o(1) and then decreases, giving an exponential majorant when b grows. Outside a fixed j-neighborhood use the strict gap from the isolated critical maximum and then the negative large-j exponent. This proves uniform relative Laplace estimates for the positive part.

For q≤z/L^4 the score bound gives a contribution O(z/L^4) to K and the same order bound for the weighted mean. From z/L^4 to z the odds are O(z/[q sqrt(L) I(b)]), since the additional b shift changes the exponent by o(1) over this short log range. Here 1/I(b)=O(1+max(b,0)), so those terms give o(z/L) in K and o(z) in K'. On the positive dominant bands the occupancy is sparse: log(q/z) is typically of order sqrt(L)/(1+b) or larger, and the microscopic transition where that log is O(log L) carries o(1) normalized mass. Thus independent mean and log moment are, for bounded k,

    K'(t)=(1+o(1))e^(−β) z e^k,  K(t)=(1+o(1))(z/L)e^k,
    K''(t)=O(z L).

The prime sums can be integrated using classical PNT error uniformly here: on the retained polynomial prime bands the positive smooth mean/moment summands have bounded logarithmic derivatives in log q (up to fixed weight factors), so partial summation incurs only an exponentially small factor in sqrt(L). This remains negligible after multiplying by powers of L. For indicators at the test endpoints use the corresponding endpoint partial summation; then truncate and approximate general compact continuous tests.

The target is u=e^(−β)z(1+β/L+o(1/L)) and the exact saddle has k=o(1). In K−tu, the unit term from K and the 2β term from t₀u cancel to o(z/L), because 2β→1. The remaining bracket is the stated transition gain.

## Arithmetic and hard conditioning

The [sharper moment transfer](https://github.com/eliottcassidy2000/math/commit/327ca77dbd9376246abe239cd31d16db9a493458) is uniform here: β→1/2 and t→2sqrt(e), and its maximal score exponent is strictly below the stipulated B. All bounded score perturbations needed for compact tests are supported in a fixed polynomial prime band. Center slightly above u by z^(2/3), as in the critical arithmetic proof. Untilting costs exp(o(z/L)), whereas fixed deviations of any compact weighted test from the indicated profile cost exp(−Ω(z/L)) under the tilt. This follows from the mean estimates on its standardized bands and a second-derivative bound O(z/L) for bounded test tilts with local scores f·w/L. The total normalized budget tends to one by the same Chernoff argument. This transfers both standardized profile limits and the hard-event expansion.
