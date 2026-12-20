# The critical 6/7-dimensional measure of the CRT score fiber is zero

[Gauss's cover](https://github.com/eliottcassidy2000/math/blob/e27ae7cd2c2f26286381e37b95d500c5975c8612/research/gauss-gilbreath-crt-mass-fiber-score-dimension.md) gives dimension at most 6/7 for the entire fixed-mass, cube-spaced prime-bank score fiber. Its critical measure is actually zero, even for the strictly larger gauges

    g_c(r) = r^(6/7) exp(c (log log(1/r))²),
    0 < c < 1/(2 log(4/3)).

Only prime sparsity in a single interval is needed; no lower prime-density estimate or probabilistic model is assumed.

Use the same cylinders, with residual mass s, successor residual at most A s^(4/3), and score diameter at most K s^(7/3). As in Gauss's proof, possible shifted prime denominators lie inside one interval of length at most B s^(-2/3). Enlarge to that full length if necessary. [Montgomery–Vaughan's Brun–Titchmarsh inequality](https://doi.org/10.1112/S0025579300004708), at modulus one, bounds the number of children by a constant times s^(-2/3)/log(1/s). This is the one place where counting genuine primes, rather than lattice positions, matters.

Write alpha=4/3, beta=7/3, gamma=6/7, and L=log(1/s). A parent has allowance g_c(K s^beta). Each child has allowance at most g_c(K A^beta s^(alpha beta)), by monotonicity of the gauge at small radii. The ratio of the total children's allowance to the parent allowance is bounded by

    O( s^(beta gamma (alpha−1)−2/3)
        L^(2c log alpha−1) ).

Indeed log log(1/(K A^beta s^(alpha beta))) differs from log log(1/(K s^beta)) by log alpha+O(1/L), and the power of s cancels exactly. Because 2c log alpha−1<0, the total allowance contracts by at least a factor of two at every sufficiently deep level, uniformly over branches. The diameters also tend uniformly to zero. Finite tails form a countable set and contribute zero for these gauges. This proves the assertion.

The same logic works for fixed spacing exponent 1<alpha<2 with beta=1+alpha and gamma=(2−alpha)/(beta(alpha−1)); it does not apply to arbitrary tails without the spacing hypothesis. The prime thinning does not by itself lower the dimension exponent, but it improves the critical measure strictly. This covers fixed-carrier scores and does not assert actual consecutive-prime realizations.
