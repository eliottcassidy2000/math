# Skolem positivity: a quadratic witness around a stationary torus minimum

## Source ledger

The reading-edition [#1154 main snapshot](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/ec7d4a3024773785c58f0df750c826f779a2b979/Guides/SkolemPositivity.md) traces the stability/torus implication. In the [coded Project 03 original, M34456](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-03/src/P/M34456.lean), `w934369` first kills torsion, obtains a saturated relation lattice and bounds approximation of all marked monomials simultaneously (lines 162–290, especially the invocation of `w537813`). The `w379103` proof (lines 449–489) takes a negative point of the Laurent form, a coefficient total M, and a precision integer greater than M divided by its depth below zero; a triangle inequality then finds a negative orbit value. The original uses this qualitatively. The following strengthens this **particular witness transfer**, not the checked positivity theorem or any global shtuka reconstruction.

## Exact curvature transfer without changing the orbit

Let B contain integral row generators for the saturated relation lattice among the torsion-killed phases, and let b be the largest row l1 norm (zero if no rows). The relation torus H consists precisely of points in (S¹)^n satisfying x^r=1 for each row r of B. By saturation, H is connected and is the image of the monomial parametrization built from integral kernel vectors, as in the proof used by the source. Equivalently, Smith form completes a basis of the relation lattice to an integral basis of Z^n.

At fixed real x, residue and parity, write the real first-half Laurent expression as f(z)=Re Σ c_i z_i on H. Let z* be a minimum, f(z*)=−η<0, and M=Σ|c_i|. Suppose w∈H and max_i|w_i−z*_i|<δ≤2, with bδ<4 if b>0. Choose principal angles θ_i with w_i=z*_i exp(iθ_i). The chord bound implies |θ_i|≤(π/2)|w_i−z*_i|<πδ/2. Every row gives r·θ∈2πZ, but |r·θ|≤b‖θ‖∞<2π, so Bθ=0. Thus s↦z*exp(isθ) stays on the **same relation torus**, and the derivative of f at s=0 vanishes. Along this path the second derivative has magnitude at most Σ|c_i|θ_i². Two integrations give

    f(w) − f(z*) ≤ (1/2)Σ |c_i| θ_i² < (π²/8) M δ².

As a result, it is sufficient to ask the source's simultaneous approximation for integer a satisfying a≥1, a>b/4 and a>π sqrt(M/(8η)), with δ=1/a. The approximant w is the original torsion-killed orbit power, not an altered collection of independent phases. With the source's Fourier frequency cutoff g=16(n+1)²a⁴, the small-margin dependence for fixed relations drops from order (M/η)^4 in the displayed triangle witness to (M/η)^2. This also reduces the **logarithm of the Liouville separation parameter** through its linear dependence on g; it is not a claim that the overall runtime or convergence threshold drops by a square root. If the computed relation norm is large, the separate requirement a>b/4 must be retained.

The exponent two is sharp in this universal local method: on a rank-one full circle take f(z)=−Re(z)+1−η, whose unique minimum is at 1 and whose excess is exactly |z−1|²/2. Without satisfying the same lattice relations, first-order variation can reappear: on H={(z,z)}, f(z₁,z₂)=−η+Im(z₁−z₂) is constant, but varying the first coordinate alone gives a linear change. This is why independent phase receipts, such as residues without a shared exponent, cannot be substituted for the linked approximation.

The argument fixes the polynomial evaluation point x and measures the negative margin there. It neither supplies a uniform lower bound for that margin as x→∞ nor replaces the global effective Skolem inputs. The new argument was checked on paper; no new Lean kernel run is claimed.
