# An exact optimal-bin tape recovers the centered log-slope

The [third-order scalar calculation](https://github.com/eliottcassidy2000/math/blob/291de58eb17edf32ca4f9fb856eb9e65034909a7/research/artin-adaptive-bin-envelope-second-third-order-wall.md) gives an explicit near-optimal grid. Here the *actual minimizing grid*, recorded in mass coordinates, yields a pointwise inverse observable, not just an integrated variance.

Let f be positive, nonincreasing and C^4 on a fixed [0,X], X>0. Set s(x)=∫_0^x sqrt(f), L=s(X), H=s^{-1}, b=(log H')', and mu=L^{-1}∫_0^L b. For any exact minimum of the left-sampled objective sum f(x_i)(x_(i+1)−x_i)^2 with R intervals, set a=L/R and k_i=s_(i+1)−s_i. Uniformly in the cell index, as R→∞,

    (a−k_i)/a² = b(s_i)−mu + O(a).

Consequently a tape of optimal *mass-coordinate* lengths for arbitrarily fine meshes recovers b−mu uniformly (extend each cell's reported value as a step function). Given X, L, and one additional scalar, the second-order endpoint coefficient ∫b or equivalently the ratio f(0)/f(X), it reconstructs the entire scalar envelope.

## Pointwise proof

The previous coercivity bound gives sum (k_i−a)^2=O(a^3). In particular all cells of a minimizer are positive for fine meshes, so every internal cut satisfies the first variation. For C(s,k)=((H(s+k)−H(s))/H'(s))², differentiated Taylor expansions give

    C_k(s,k)=2k+3b(s)k²+O(k³),
    C_s(s,k)=b'(s)k³+O(k⁴).

The stationarity equation at each internal cut is C_k(s_i,k_i)−C_k(s_(i−1),k_(i−1))=C_s(s_i,k_i). Since each k_i=O(a), telescoping over at most L/a cuts shows that all values of C_k differ by O(a²), hence so do all k_i. Their mean is a, so k_i=a+O(a²). Now the right side equals a²[b(s_i)−b(s_(i−1))]+O(a⁴), by Taylor expansion and the improved k_i bound. Telescoping again gives C_k(s_i,k_i)=K+a² b(s_i)+O(a³) for a common K. Substituting the expansion of C_k gives k_i=K/2−a² b(s_i)+O(a³). The mean of the b(s_i) is mu+O(a), by a left Riemann sum and k_i=a+O(a²). Averaging establishes the claim.

## What the tape forgets

Recover b by adding the observed mean mu. Then H'(s)=c exp(∫_0^s b), with c determined uniquely and positively by ∫_0^L H'(s)ds=X. Integrate once with H(0)=0 and use f(H(s))=H'(s)^−2. By contrast even having **every** optimal mass-coordinate tape does not in general remove the need for the scalar mark. For each q≥0 take H_q'(s)=c_q exp(qs) with ∫H_q'=X. The objective in mass coordinates is exactly sum ((exp(q k_i)−1)/q)^2 (sum k_i² at q=0), uniquely minimized by the same equal-mass tape at every R by strict convexity. But f_q(0)/f_q(X)=exp(2qL), and the f_q differ. This counterexample concerns mass-coordinate tapes, not observed physical x-cut locations or the entire numerical cost.

The distinction is a concrete instance of the [common-grid versus fresh-chart dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/common-grid-peak-versus-parity-balance.md): changing grid coordinates preserves some optimization information while discarding a marked datum. Here the loss and its repair are exact for the scalar inverse problem. No substitution into the arithmetic correlation proof or reconstruction of a geometric shtuka follows.
