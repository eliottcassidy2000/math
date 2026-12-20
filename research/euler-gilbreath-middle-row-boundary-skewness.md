# All bulk odd cumulants vanish in the all-middle borrow row

For a uniformly selected entry in Pascal row M=(q^k−1)/2, with q an odd prime, let C be the base-q carry count. Write g=(q+1)/(q−1) and ρ=1/q. The [exact bridge mean and variance](https://github.com/eliottcassidy2000/math/blob/08f9c0a8c01b3bf7e18525d1d63a66c0f7f89008/research/euler-gilbreath-middle-row-exact-borrow-bridge.md) extend to all cumulants: at each fixed order, the error in the following generating formula is O_q,r(k^r ρ^k) in the r-th derivative at zero.

    log E exp(u(k−2C))
      = k log Λ(u) + asinh(g sinh u)
          − (1/2)log(1+g² sinh²u) + exponentially small error,
    Λ(u) = (1+ρ)cosh(u)/2
           + sqrt((1−ρ)²+(1+ρ)² sinh²(u))/2.

In particular, there is no extensive skewness term: κ₃(C)=(g³−g)/8+O_q(k³ρ^k). In base 3 it tends to 3/4, so standardized skewness is asymptotic to (3/√2)k^(−3/2), instead of the k^(−1/2) contribution a generic carry row might have. The fourth cumulant is

    κ₄(C) = [k(g−3g³) + 6g⁴−4g²]/16 + O_q(k⁴ρ^k).

## Exact two-eigenvalue calculation

The unconstrained all-middle spin walk has transition matrix with diagonal a=(1+ρ)/2 and off-diagonal b=(1−ρ)/2. The row condition fixes both the initial and final spin to +1. The spin sum U=k−2C counts sites 0,…,k−1. Put D=diag(exp(u/2), exp(−u/2)) and T equal to the transition matrix. Along a bridge the product of entries of DTD gives exactly exp(uU) times the path probability, since the endpoint half-weights sum to the starting weight. Thus E exp(uU) is the plus-plus entry of (DTD)^k divided by (1+ρ^k)/2.

The eigenvalues are a cosh u ± sqrt(b²+a² sinh²u), and their plus-plus spectral weights are (1±g sinh u/sqrt(1+g² sinh²u))/2. Retain the top eigenvalue and write its doubled weight as exp(asinh(g sinh u))/sqrt(1+g² sinh²u). This gives the formula. For the error, the logarithm of the ratio of the two eigenvalues is analytic near zero and equals log ρ at zero. Derivatives up to any fixed r of that ratio to the k-th power at zero are O_q,r(k^rρ^k); multiplying by the analytic ratio of weights and taking log(1+.) preserves this bound. The normalization log(1+ρ^k) is constant in u. The top eigenvalue is even, so every odd cumulant comes from the boundary weight up to that error; expanding the formula gives the two displayed cumulants.

The [wrapped-normal carry-residue law](https://github.com/eliottcassidy2000/math/blob/caa7592382e0c9dc29b49590c12fdc2e2bede11b/research/gauss-gilbreath-carry-residue-heat-profile-strong-end.md) concerns a different limit. The spin formula identifies which local cumulant terms could enter a finite-row correction, but is not by itself a uniform local limit in the diverging-modulus regime, or a statement about prime gaps.
