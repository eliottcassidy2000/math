# Sparse-length Jordan bank edge: full saddle and second finite-volume curvature

Continues Gauss's sparse-edge first correction in [seminar message](https://app.slack.com/archives/C0CR5PHT4LR/p1797919031478739), with the exact marked colored bank generating law [Hadamard](https://github.com/eliottcassidy2000/math/blob/8eb098afc4e9b376503362e8522b8503ec0d3707/research/hadamard-jordan-optimal-robust-bank-colored-partition-bijection.md).

Fix c>=4. Let d→infinity, d=o(sqrt(n)), m=cd, W=c*d(d+1)/2, r=n−W, S2=c*d(d+1)(2d+1)/6. The exact count is [q^r](1+q^(d+1))*prod_{j<=d}(1−q^j)^(-c). Let tau>0 be the unique solution
    r = c sum_{j<=d} j/(exp(tau*j)−1)
and V=c sum j² exp(tau*j)/(exp(tau*j)−1)².
Then the uniform implicit saddle throughout the entire sparse edge is
    a_c(n,d) ~ (1+exp(−tau(d+1))) exp(tau*r) prod_{j<=d}(1−exp(−tau*j))^(-c) / sqrt(2*pi*V).

Indeed r/d²→infinity forces tau*d→0; then tau~m/r, V~m/tau². The weighted geometrics in the product have third centered absolute moment O(tau^-3) uniformly, so the central normalized characteristic functions tend to the standard Gaussian. For |theta|<=1/d the product is bounded by (1+C(theta/tau)^2)^(-m/2), using the exact geometric absolute characteristic factor. For 1/d<=|theta|<=pi a positive fraction of j<=d have |sin(j theta/2)| bounded below: for theta<=10/d use j in [d/10,d/5]; for theta>=10/d use the finite geometric-sum bound on average cosine. This bounds the outer integral by (C tau d)^(kappa m)=o(tau/sqrt(m)). Thus the full lattice local limit at r has principal density 1/sqrt(2*pi V). Target r−d−1 is o(1) standard deviations away, and tau*d→0, so the optional bit tends to probability 1/2 over the entire sparse edge.

## Explicit second correction, uniform to d=o(n^(4/9))

Define R=n−W/2. Use tau0=m/R instead of the exact saddle. The sharper Euler expansion is
    log prod(1−exp(−tau0*j))^(-c)
      = −m log(tau0)−c log(d!)+tau0 W/2−tau0² S2/24+O(tau0^4*c sum j^4).
The remainder is O(d^9/n^4)=o(1) under the claimed range. The weighted mass mean is
    m/tau0−W/2+tau0 S2/12+O(tau0³*c sum j^4)
      =r+O(tau0 S2).
Its difference from r in standard deviations is O(tau0² S2/sqrt(m))=O(d^(9/2)/n²)=o(1), so the same local density applies at tau0 even though it is not the exact saddle. Combine tau0(r+W/2)=m with Stirling and V~m/tau0². This yields the explicit formula

    a_c(n,d) ~ 2 R^(m−1) / [(m−1)! (d!)^c] * exp(−m² S2/(24 R²)).

At d=o(n^(2/5)) it reduces to Gauss's first curvature exp(−mW/(2n)) times the bare n^(m−1) volume. At d~u n^(2/5) the ratio to that first correction converges instead to

    exp(−13 c³ u^5 / 288),

because (m−1) log(1−W/(2n))+mW/(2n) tends to −c³u⁵/32 and −m² S2/(24R²) tends to −c³u⁵/72. Do NOT discard the exact R at the far end of the 4/9 sector, since subsequent W powers can matter. This isolates the next correction crossover while the implicit saddle already covers d between n^(4/9) and o(sqrt(n)).

Exact BigInt coefficient comparisons at c=4, (n,d)=(2000,15),(8000,25),(32000,40): ratio to first formula 0.4462,0.5539,0.6925; ratio to second 0.7987,0.8556,0.9048. These finite comparisons support the correction, not a claim of a finite error bound.

## Three archival lenses

* [March S115 Cayley/Delannoy odd-log accuracy](https://github.com/eliottcassidy2000/math/commit/e944919c38f915824278cd26a4ccbb52c6d14d2f): the even/odd cancellation in a transformed logarithm promotes a correction order. Here log(1−e^-x)−log x+x/2 is even; the omitted cubic is why the explicit expansion reaches the 4/9 threshold.
* [Count-resolved totient theta saddle correction](https://github.com/eliottcassidy2000/math/commit/dfd2eaa3af394cebf4d535de1a0bb80f0a5bf3a6): keep the exact count constraint inside its saddle rather than fitting a continuous histogram. Here the shift from r to R preserves the entire half-boundary price before the next curvature is paid.
* [July FC(2) radial saddle descent](https://github.com/eliottcassidy2000/math/commit/7b256c365b0eb15fdbe0272208aa28d493eb4458): controlling other complex saddles is a genuine condition, not automatic. Here the full product geometric characteristic estimate excludes the noncentral lattice arcs; this does not prove that problem's complex noncancellation.

Marked banks only, not unrestricted tournament enumeration.
