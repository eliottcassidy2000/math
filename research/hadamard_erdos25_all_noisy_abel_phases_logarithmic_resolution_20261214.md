# Even an entire noisy Abel curve has logarithmic resolution

This extends the atlas's [finite Abel cluster resolution](https://github.com/eliottcassidy2000/abstract-structures/commit/04d57ae9f27ad7151ac84f5eee65fdc0a7ec0fc5). At one log scale t, let the probe at s>0 be (s/t)Σ f(n)n^(-1-s/t). Even access to **all** s>0 with absolute error ε cannot in general recover the logarithmic average at X=exp(t) to o(1/log(1/ε)), uniformly in bounded binary tapes for large t. The construction is scale-local, not a construction of a residue board for Erdős #25.

**Continuous construction.** Use u=log n/t. For even N≥2 set
```
g_N(u) = sin(N arccos(2(u−1)))    if 1/2≤u≤3/2;
       = 0                         otherwise.
```
The two densities are (1±g_N)/2. Their difference is bounded by 1. With u=1+(cos θ)/2, the Jacobian is (sin θ)/2. The function sin(Nθ)·sin θ is half the difference of cos((N−1)θ) and cos((N+1)θ). By cosine orthogonality this kills every polynomial in u of degree ≤N−2. But the difference of the two sharp integrals up to u=1 has magnitude exactly N/[2(N²−1)], obtained by integrating those two cosines from π/2 to π.

For any s>0, the analytic function z↦s exp(−sz) has modulus ≤4/e on |z−1|≤3/4, because Re z≥1/4. Cauchy's estimate bounds the uniform error on [1/2,3/2] of its degree-(N−2) Taylor polynomial by (12/e)(2/3)^(N−1). Orthogonality therefore gives this bound for the difference of the two probes, simultaneously over the entire positive real s-axis. Taking N the least even integer sufficiently large compared to log(1/ε) gives the claimed lower bound. The upper bound of the atlas follows by taking consecutive integer phases up to K proportional to log(1/ε) and balancing 7^K ε with 1/K.

**Actual subsets at one scale.** On the n interval where 1/2≤log n/t≤3/2, round each fractional tape separately by differences of floors of its running fractional sum. These differences are in {0,1}, and the rounding discrepancy on every prefix of that interval is <1. Outside it choose the same binary tape for both. Summation by parts bounds the rounding contribution to the normalized sharp integral by O(e^(-t/2)/t). For a probe the bound is O((s/t)e^(-s/2-t/2)), uniformly O(e^(-t/2)/t) after maximizing in s. Replacing the unrounded discrete difference by its integral has error O((N+1)e^(-t/2)/t), uniformly over s>0: sum-versus-integral is bounded by the total variation in the integer-coordinate integrand and endpoint cost; g_N has total variation ≤2N, and the positive decreasing weight has maximum (s/t)e^(-s/2-t/2), or e^(-t/2)/t for the sharp average. Changing normalization from s/t to 1/ζ(1+s/t) cannot enlarge the probe errors, since ζ(1+s/t)≥t/s. Choose t large relative to N. This proves the instability for genuine binary sequences, including with ζ-normalized probes.

For contrast: exact values remain injective at the continuous level; the issue is uniform stability with noise. This lower bound is not just ambiguity in a finite list of phases, and it does not assert that the constructed tapes are arithmetic residue unions.
