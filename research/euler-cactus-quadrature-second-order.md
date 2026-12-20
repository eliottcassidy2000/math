# The unequal-weight quadrature bound has an explicit second-order term

For fixed K>1 set k=log K, f(x)=K^x and L=(K−1)/k. In the [finite cactus quadrature upper bound](https://github.com/eliottcassidy2000/math/blob/c375318570723e2562acd256a19c0437cd1aee4a/research/project11-cactus-finite-size-quadrature-and-uneven-clock.md), let Q_m be the largest left Riemann sum of f over m intervals of [0,1]. Then

    L−Q_m = 2(√K−1)²/(k m) − (√K−1)²/(3m²) + O_K(m^−3).

This is an expansion of the scalar upper envelope, not a claim that an unequal-weight cactus attains it. The optimal mesh is within relative O_K(1/m) of equal mass in the measure sqrt(f′) dx.

Proof. Let ℓ_i be the optimal interval lengths and y_i=kℓ_i. The known interior stationarity recursion is y_(i+1)=1−exp(−y_i). Since 1−exp(−y)≥y/(1+y), we have y_i≥y_1/[1+(i−1)y_1]. As their sum is k, comparison with the integral of this decreasing lower bound gives log(1+m y_1)≤k. Thus every y_i≤y_1=O_K(1/m).

Write a_i=∫_(I_i) sqrt(f′), A=Σa_i=2(√K−1)/sqrt(k). If I_i starts at x then a_i=2 sqrt(f(x)/k)(exp(y_i/2)−1). The stationarity recurrence gives

    a_(i+1)/a_i
      = exp(y_i/2) [exp((1−exp(−y_i))/2)−1]/[exp(y_i/2)−1]
      = 1+O(y_i²).

Consequently a_i=(A/m)(1+O_K(1/m)) uniformly across the mesh. The local loss is exactly f(x)/k times (2z+z²−2log(1+z)), with z=exp(y_i/2)−1. Expanding gives

    loss_i = a_i²/2 − b(x) a_i³ + O_K(a_i⁴),
    b(x)=sqrt(k)/(12 sqrt(f(x))).

Now Σa_i²=A²/m+O_K(m⁻³), since their deviations from A/m sum to zero. Also a_i³=(A/m)²a_i+O_K(m⁻⁴), and the sum Σb(x_i)a_i equals ∫ b(x)sqrt(f′(x)) dx + O_K(1/m)=k/12+O_K(1/m) by the mesh bound. Summing the local expansions gives A²/(2m)−kA²/(12m²)+O_K(m⁻³), as claimed. The calculation concerns a bounded-price selector, not an integral descent claim.
