# The MRB Legendre fourth-power budget costs r² log r, not r³

[Hardy's Gaussian replacement lemma](https://github.com/eliottcassidy2000/math/blob/d93c470dc12697627019c3300f753652a2a164a3/research/hardy-mrb-smoothed-tv-square-root-noise-window.md) gives a total variation error O(H/σ²), where H is the sum of fourth powers of the probe increment norms. Its uniform evaluation bound estimates H by O(r³ log P/P). On the log-squared window r=O((log P)²), a Christoffel edge calculation gives instead
`H=O(r² log(2r) log P/P)`.
Consequently the same exact [smoothed TV profile](https://github.com/eliottcassidy2000/math/blob/59279ca589889300f5e7b75ca6a46f513777066c/research/erdos-mrb-log-squared-smoothed-tv-profile.md) holds for noise standard deviation
`σ ≫ r √(log(2r) log P/P)`, provided √r σ²→0. Here ≫ means the ratio tends to infinity. This saves √(r/log(2r)) in the sufficient noise scale, not a claim of optimality or of an unsmoothed upper bound.

## The edge, with discrete primes retained

Set L=log P and K_r(u,u)=Σ_(0≤j<r)L_j(u)² for the normalized shifted Legendre polynomials. The increment at p>P satisfies
`||v_p||⁴=(PL)² p^(-4) K_r(P/p,P/p)²`.
We use both K_r≤r² and the [Bernstein bound](https://dlmf.nist.gov/18.14) K_r≤C r/√(u(1−u)), also used in [Gauss’s covariance threshold](https://github.com/eliottcassidy2000/math/blob/a089e76dddf6f360c4239cf074c46178eef945d2/research/gauss-mrb-exact-gaussian-threshold-log-squared.md).

For p≥2P we have u=P/p≤1/2, hence K_r²≤C r²/u. The contribution is at most C P L² r² Σ_(p≥2P)p^(-3)=O(r²L/P), by ordinary prime-counting partial summation.

For P<p<2P put δ=1−P/p. The edge strip δ≤r^(-2) has O(P/(r²L)) primes. Each dyadic slab a≤δ≤2a with a≥r^(-2) has O(Pa/L) primes. Indeed the corresponding p interval has length O(Pa), and the bound θ(x)=x+O(η(P)x) for x≥P, as in [Hardy’s prime-bank estimate](https://github.com/eliottcassidy2000/math/blob/4092d3beac3f6d9c220dc30091a406396aa53f49/research/hardy-mrb-growing-legendre-prime-tail-window.md), has η(P)=o(r^(-2)) throughout this window. The endpoint strip uses K_r²≤r⁴, so it contributes O(r²L/P). Each other slab uses K_r²≤C r²/a, and contributes the same O(r²L/P). There are O(log(2r)) slabs. This discrete count avoids any unproved approximation of the outermost prime interval by a continuum density.

Under the stated σ condition Hardy’s comparison error tends to zero. The additional covariance σ²I has Hilbert–Schmidt norm √r σ²=o(1), so the Gaussian likelihood profile is unchanged. The logarithm comes from the individual edge slabs spending comparable fourth-power mass, not from a uniform penalty on all Legendre legs.
