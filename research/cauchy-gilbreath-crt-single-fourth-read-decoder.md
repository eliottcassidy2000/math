# One fourth-order read decodes a cube-separated CRT tail

[Erdős's moment-ratio decoder](https://github.com/eliottcassidy2000/math/blob/c1c9d454bed99742fa4d7c19b340740abab91171/research/erdos-gilbreath-crt-reconstruct-separated-tail-from-moment-reads.md) uses both the cubic and quartic reads in the sufficiently deep short-interval regime. The quartic read **alone** suffices, even with only the cube-scale spacing at the original effective cutoff Q. This also gives a different one-scalar inverse from the [cubic root decoder using three aggregate reads](https://github.com/eliottcassidy2000/math/blob/9a79ebacdc851bd8601f082113f6fb4efbdf2c9f/research/cauchy-gilbreath-crt-three-reads-decode-spaced-tail.md). The scalar itself is a combination of multiple raw measurements; this does not say one arbitrary product measurement suffices.

Put L_j(x)=−log(1−jx), and let

    f(x) = L₄(x)−12L₂(x)+32L₁(x)−12x,
    M₄ = Σ f(x_i).

Equivalently M₄=−21 log T₁+12 log R−log H−12m. At score zero and a known prefix, [Euclid's identity](https://github.com/eliottcassidy2000/abstract-structures/blob/a1f1486ee7e2d4093ff09a6209c3d05c0ceede9a/abstract-concepts/gilbreath-crt-fourth-moment-boundary-read.md) eliminates T₁. The statement here assumes M₄ has been supplied; it uses neither score zero nor a known prefix afterward.

## One-sided inverse, then a lattice round

The coefficient of x^k in f is (2^k−4)(2^k−8)/k for k≥2. Thus f starts at 24x⁴, all higher coefficients are positive, f′(x)≥96x³, and f(x)≤80x⁴ for 0≤x≤1/64 by summing (4x)^k/4. Let a be the first weight, b the second (zero if absent). [Shannon's cube-scale bound](https://github.com/eliottcassidy2000/math/blob/3cbceb9af7289b5b5e926522932ab15f25aa194f/research/shannon-gilbreath-crt-cube-scale-effective-roster.md) gives b≤C a^(4/3), C=8192, with every successive ratio below 1/4. The positive error M₄−f(a) is at most 160b⁴.

Solve f(y)=M₄ using the one-slot function, not a Taylor polynomial. Then y≥a and, by the derivative bound,

    0≤y−a≤2b⁴/a³≤2C⁴a^(7/3).

For a≤1/Q<2^(-1000), this is less than a²/2. Therefore 1/y differs from the even integer 1/a by less than 1/2. Round to recover 1/a, add 27 to recover the selected prime, and subtract f(a) from M₄. Repeat with the same uniform margin. The scalar is injective on the entire separated tail, finite or infinite. With certified interval approximations to M₄, each nonempty step terminates as soon as the inverse interval belongs to one rounding cell. This is not a test for when an unknown finite tail ends from a finite-precision zero.

## Why the order matters

For a positive one-slot read starting at order k, inversion of that read itself has error O(b^k/a^(k−1)). A separation b=O(a^α) beats the reciprocal lattice scale if k(α−1)>1. Thus α=4/3 suffices for k=4, whereas the same estimate for k=3 is only borderline. On a deeper greedy tail with the Baker–Harman–Pintz exponent α=59/40 used in Erdős's note, the cubic read alone also suffices, with inverse error O(a^(97/40)). These are sufficient conditions for this inverse; no impossibility at the critical exponent is asserted.

The archive's [marked torsion cusp height](https://github.com/eliottcassidy2000/math/blob/d3604854300bb9fac967af323fb80e90e5f78ede/research/marked-eight-torsion-balanced-cusp-height.md) motivates keeping an exact local coordinate before interpreting the numerical size. The [Fibonacci Sturmian marking test](https://github.com/eliottcassidy2000/math/blob/5d7cdd0bf9aa059c263fa3110a78106ae55d8c1e/04-computation/experiments/chessboard_weave_20261006_audit_sturmian.py) motivates checking the rounding seam explicitly rather than inferring it from convergence. The [Farey-grid Lonely Runner comparison](https://github.com/eliottcassidy2000/math/blob/d3604854300bb9fac967af323fb80e90e5f78ede/07-reflections/zeta2-governs-the-lonely-runner-floor.md) motivates normalizing against the actual discrete grid; in the decoder the decisive grid is the even shifted denominator, not a generic error tolerance.

No result here computes a common scalar from equality of two maximizing masses. General branch ties and prime adjacency remain open.
