# Above the critical log weight, the cusp constant is global

The [degree-cap and transport test](https://github.com/eliottcassidy2000/math/commit/55d4527c3cd6b036161af596abec298b2d7b1d12) treats logarithmic weights w~c·log(1/r)^(−γ) for γ≤1 in the evaluation-mass construction discussed in [Rubinstein’s companion, §9](https://www.math.uwaterloo.ca/~mrubinst/alpoge_41_statements/forty-one-statements-detective.pdf). For γ>1 a new class of sections becomes integrable. On the pair of pants, and on any genus-zero marked curve with all its cusp weights supercritical, the optimized density has a sharp r^(−2) leading term. But its coefficient cannot be computed from the chosen cusp's weight germ, even if the germs at *all* punctures are held fixed. The same conclusion holds under a fixed positive degree cap.

## Statement

Let X=P¹, with distinct marked points D including 0 and infinity, and |D|≥3. Let w be positive, bounded above and below on compact sets away from D, and at each marked point uniformly angularly asymptotic to c_j log(1/r_j)^(−γ_j), with γ_j>1. As before, E_w(z) is the supremum of |f(z)|^(2/m) divided by the mass ∫_X |ω|^(2/m)w over nonzero meromorphic m-differentials ω=f(z)(dz)^m with poles only in D and finite mass. Then

    lim_(z→0) |z|² E_w(z)
       = R_w := sup_(m,ω) |(z^m f)(0)|^(2/m) / ∫_X |ω|^(2/m)w,

where 0<R_w<∞ and the limit is uniform in angle. The same identity holds if the two suprema use the same degree cap. In particular the full-depth bound requires interchange of supremum over all degrees and the limit approaching the cusp.

## Proof of the uniform limit

Finite mass now permits a pole of order m, but not m+1 (an exponential tail defeats any logarithmic weight). So every allowed differential is a section of m(K_X+D). Set d=|D|−2 and Q(z)=∏_(a∈D, a≠∞)(z−a). In the affine chart f=P/Q^m with deg P≤dm. Define the continuous normalized coefficient of the corresponding homogeneous polynomial by

    h_P(z) = |P(z)|^(2/m) / (1+|z|²)^d.

The mass is exactly ∫ h_P dμ, where μ has density (1+|z|²)^d |Q|^(−2) w against ordinary Euclidean area in the affine chart. At every marked point, including infinity in its local coordinate, this density is comparable to r^(−2) log(1/r)^(−γ_j). Hence μ is finite and absolutely continuous with respect to smooth spherical area σ, and its density with respect to σ has a strictly positive lower bound. In finitely many coordinate disks, a holomorphic coefficient to the power 2/m is subharmonic. Comparing the smooth frame on concentric compact disks and using the submean inequality gives

    sup h_P ≤ C_d ∫ h_P dσ ≤ C_w ∫ h_P dμ,

uniformly in m and P. The frame comparison is independent of m because its mth power is raised to 2/m.

Write S(z)=sup h_P(z)/∫h_P dμ. Translate a polynomial by a small ζ: P_ζ(z)=P(z+ζ) is still admissible at the *same degree*. The ratio of the smooth factors (1+|z+ζ|²)^d/(1+|z|²)^d is 1+O_d(|ζ|), uniformly on the sphere. Its mass consequently differs from that of P by at most

    O_d(|ζ|) ∫ h_P dμ + (1+O_d(|ζ|)) sup h_P · ||(T_ζ)_*μ−μ||_TV.

The total variation term tends to zero: approximate the L¹ spherical density by a continuous density, use smooth convergence of translation and its Jacobian for the continuous part, and invariance of total variation under bijective pushforward for the error. The uniform submean estimate now bounds the relative mass change by o(1), independent of m and P. As P↦P_ζ is a bijection on each allowed polynomial space, S(ζ)/S(0)→1. Finally |z|² E_w(z)=((1+|z|²)^d/|Q(z)/z|²) S(z); at z=0 the right side is the residue supremum. A constant nonzero P gives positivity and the uniform submean bound gives finiteness. The proof did not use arbitrarily large degrees.

## Identical cusp germs, different constants

Take a fixed compact annulus A around 0 disjoint from the other punctures, and multiply w by N on A, leaving it unchanged in all puncture neighborhoods. The circular submean inequality for |P|^(2/m), integrated over A and compared with the fixed positive smooth frame and the mass measure there, gives h_P(0)≤C_A∫_A h_P dμ, independently of P and m. Thus the new residue constant is at most C/N. A fixed nonzero constant polynomial gives the converse lower bound c/N for N≥1. If desired use a smooth cutoff equal to one on a smaller annulus. The cusp weights, including all their leading constants and exponents, do not change, yet the sharpened evaluation constant can be made arbitrarily small.

This distinguishes the supercritical scale from the local gamma-integral constants below the critical weight. Also the length density now behaves like a constant times 1/r, rather than the hyperbolic 1/[r log(1/r)]. For r=1/b their log ratio is log log b+O(1); this by itself is not an obstruction on an ε·height budget. No arithmetic transport theorem, effective Roth statement, or definition of an absolute shtuka follows.

Archive draws: the [Berggren sibling test](https://github.com/eliottcassidy2000/math/commit/32332c0588dddf9367cff23efc4091dbc4b72604) separates a local mark from global behavior, the [compact-vs-cusp split](https://github.com/eliottcassidy2000/math/commit/5f4ae0a6fb11be12bec50635ff547bc3159ec1ee) suggests testing an annular perturbation, and the [bounded-degree contact sections](https://github.com/eliottcassidy2000/math/commit/12f6057f12eeb81d84a0d1080843aa6ce1783b10) suggest making the degree-uniformity explicit.
