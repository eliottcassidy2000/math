# A four-block equal-cut pair whose reliability curves cross exactly once

The [three-block noncrossing theorem](masked_matrix_three_block_reliability_product_order_20261213.md) stops at four blocks. Take the two symmetric marked multiplication masks with widths

    A=(1,4,6,10), B=(2,2,8,9).

Both have width 21 and 153 retained cells; all three cut ranks agree for any common inner width. For the equilateral two-error spectral rate, A is cheaper near zero error exponent and B is cheaper after one unique crossing. The crossing exponent is approximately 0.00273640814; this approximation is not needed for the proof.

## A single-crossing transform

Write Q_X(z)=product_i(z+x_i). Extending the [entropy integral](https://github.com/eliottcassidy2000/math/commit/6c812dae480ebdc1a4e36e88fb9a17d3e583ba57), for 1<v<2 the shared first moments give

    I(v)= integral_0^infinity z^(v-1) log(Q_A(z)/Q_B(z)) dz
        = -pi/(v sin(pi(v-1))) * (sum A_i^v - sum B_i^v).

Indeed integrate by parts and subtract the common constant and first moments in each term z^v/(z+x)=z^(v-1)-x*z^(v-2)+x^2*z^(v-2)/(z+x). The remaining integral is the beta integral. The common second moments ensure convergence also as v tends to 2 and give I(2)=(1/2) * (sum A_i^2 ln A_i - sum B_i^2 ln B_i).

Here Q_A-Q_B=8(z-6). Consequently I(v)/6^(v-1) is strictly increasing: its derivative has integrand consisting of log(Q_A/Q_B) times log(z/6), multiplied by a positive factor. At v=4/3 the power-sum difference is positive, so I<0. For an exact test, floor(10^4*cuberoot(x^4)) gives (10000,63496,109027,215443) and (25198,25198,160000,187207); the sum intervals are disjoint. At v=2, I>0: direct integer comparison gives product A_i^(2 A_i^2)>product B_i^(2 B_i^2). Thus there is one sign switch, with nonzero derivative at its zero.

## The optimization does not erase the crossing

Use the KL dual from the three-block note and put F_X(t)=(3/2+t)log_2(sum_i p_i^((1+t)/(3/2+t))) for p_i=x_i^2/153. The rate, minus the common log_2(j*153), is G_X(e)=min_{t>=0}(F_X(t)+2te) for e>0. The transform above shows F_A-F_B is positive below a unique t*, and negative above t*, with a nonzero derivative at t*. Each F_X is strictly convex at finite t, by differentiating the logarithmic partition function (its curvature is a positive factor times the variance of ln p_i), so the optimizer t_X(e) is unique and G_X'(e)=2t_X(e).

At any equality G_A(e)=G_B(e), comparing the two objectives at t_A and t_B forces t_A>=t*>=t_B. Both cannot equal t*, since t*>0 and F_A'-F_B' is nonzero there. Thus every crossing has positive derivative for G_A-G_B. There can be at most one. There is one by the opposite endpoint orders: the v=2 inequality implies lower Shannon entropy for A at e=0, and the v=4/3 inequality makes A larger after both curves have saturated at large e.

The shared ranks therefore do not determine even which mask is cheaper until the requested accuracy is also specified. This is within the local spectral precision model, not an assertion about arbitrary tensor approximation algorithms.
