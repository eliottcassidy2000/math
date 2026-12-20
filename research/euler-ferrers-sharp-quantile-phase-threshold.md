# Sharp phase threshold for the explicit Cantor transport formula

The [local tube transport reduction](https://github.com/eliottcassidy2000/math/blob/1c2723db74f674a270862e498258add901644aca/research/gilbreath-ferrers-nine-ticket-local-tube-transport.md) gives W_1/t = W_1(U_tau,nu)/tau, with tau in [5/72,5/9], where U_tau is uniform on [-tau/2,ell+tau/2], ell=2/9, and nu is the equal-weight ternary Cantor measure of ratio 1/8. The elementary signed-quantile formula is valid **exactly** when tau≥5/18 (rather than just tau≥4/9). Below threshold its error starts quadratically.

Write Q(s) for the Cantor quantile, a=ell+tau, and use the symmetric lower half of the quantiles. Their signed difference is a(1/2-u)−(ell/2−Q(u)). If 0≤u<1/3, write z=1/3−u. By the first-digit recursion and reflection the opposite difference is

    ell/2−Q(u)−a(1/2−u)
      = (1/2−a)/6 −a z + Q(3z)/8.

For 0<s≤1 the first nonzero ternary digit at position k+1 gives s≥3^(-k-1), and Q(s)≤ell·8^(-k). Hence Q(s)≤(2/3)s, and also Q(s)≤8ell s^beta with beta=log_3(8). In particular Q(3z)/8≤z/4. For a≥1/2 the opposite difference is thus never positive on the outer third. For a<1/2 it is strictly positive in a left neighborhood of u=1/3. On the rest of the lower half, an initial string of k≥1 middle digits scales the Cantor offset by 8^(-k) and the uniform offset by 3^(-k). The outer-third ratio is at most 1/2, so the required ratio in those inner bins is at most (1/2)(3/8)^k ≤3/16<a throughout the admissible phase. Endpoint conventions do not affect the integral. This proves the sharp threshold a=1/2, i.e. tau=5/18.

For epsilon=5/18−tau>0, the excess of W_1(U_tau,nu) over its signed expression a/4−14/207 is exactly

    4 ∫_0^(1/3) [epsilon/6−a z+Q(3z)/8]_+ dz.

The factor four accounts for reflecting the lower half and reversing the sign of a negative signed difference. Positivity is confined to z=O(epsilon) because a≥ell+5/72=7/24>1/4. Removing Q(3z)/8 changes the integral by O(epsilon^(beta+1)) from the bound above, while the remaining triangle has integral epsilon²/(18a), including the factor four. Thus the excess is epsilon²/(18a)+O(epsilon^(1+log_3 8)). Divide by tau to obtain the correction to the normalized tube transport coefficient. This is an exact kink threshold for the synthetic budget boundary, not a statement about primes.
