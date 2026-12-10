# A Brownian clock and exact silent-cycle test for sparse cyclotomic masks

[Hadamard’s boundary forecast](https://github.com/eliottcassidy2000/math/blob/4fc807747cc6e44df60b4800ad0b5acb1a877a2a/05-knowledge/results/fixed_ray_angular_prefix_brownian_energy_clock_20261210.md) and [Euler’s change of base](https://app.slack.com/archives/C0CR5PHT4LR/p1796941478615899) use the full digit block. [Euler’s simultaneous coprime views](https://app.slack.com/archives/C0CR5PHT4LR/p1796941507575709) and [digit shift](https://app.slack.com/archives/C0CR5PHT4LR/p1796941527138679) give the ingredients for the following extension. Every fixed cyclotomic digit polynomial has a finite matrix clock. A finite directed graph decides exactly whether growing run count forces that clock to diverge.

## Finite convolution and covariance

Fix any integer b≥2. Let P(z)=∏_k(1−z^k)^{c_k}, with finite integer tap list c_k, be a polynomial with P(0)=1. This covers all normalized finite products of cyclotomic polynomials, including those with sparse 0/1 coefficients. Put F_x(z)=∏_{j≥0}P(z^{b^j})^{x_j} for any finitely supported binary word x. Write k=b^a u with b not dividing u. For each such u the finite tap polynomial is p_u(t)=Σ_a c_{b^a u}t^a. Let e_{u,j}=Σ_a c_{b^a u} x_{j−a}. The log modulus on the boundary is exactly Σ_j e_j·G(T^jθ), where Tθ=bθ mod 1, and G_u(θ)=log|1−exp(2πiuθ)|. Enlarge the finite channel set by repeatedly adjoining u/gcd(u,b).

With L the transfer operator adjoint to T, Fourier series give LG=MG, where M has one entry gcd(u,b)/b in row u, in column u/gcd(u,b). Because b does not divide u this row sum is at most 1/2. Define H=G−(MG)∘T. Then LH=0. If Q_{uv}=(π²/12)gcd(u,v)²/(uv), the exact innovation matrix is

    K = Q − M Q Mᵀ.

It is positive definite: each H_u is exactly G_u with the Fourier frequencies divisible by b deleted. In any nonzero linear combination take the smallest u with a nonzero coefficient. Frequency u survives deletion and cannot come from any larger index. For coprime rails M=I/b, recovering Euler’s covariance.

Compute w_j=e_j+Mᵀw_{j−1}, w_{−1}=0. Orthogonality of reverse martingale increments and telescoping give

    log|F_x(exp(2πiθ))| = Σ_{j≥0} w_j·H(T^jθ)   in L²,
    E_x = Var(log|F_x|) = Σ_j w_jᵀK w_j.

The w_j are uniformly bounded in every placement because the matrix geometric series converges absolutely. Also E_x is comparable, with constants depending only on b,P, to Σ_j ||e_j||²: use geometric convolution in one direction and e_j=w_j−Mᵀw_{j−1} in the other. Hence E_x is comparable to the number of nonzero outgoing tap packets.

## Exact criterion in terms of runs

Shift all tap polynomials down by their smallest common initial delay. Let D be the largest remaining tap degree. On the usual 2^D states of the last D bits, allow an edge if the appended bit makes every outgoing tap coefficient zero at that position. At least one tap has nonzero constant coefficient, so the appended bit on a zero edge is unique if it exists.

If there is a directed cycle with a nonconstant appended word, repeat that periodic word on longer finite intervals and pad by zeros. All outputs except those within D of the ends vanish, so E_x=O(1) while the number of runs tends to infinity. Conversely, if the zero-edge graph has no nonconstant cycle, a zero-output block has at most 2^D+O(1) bit changes: the deterministic path either stops, or reaches a constant loop from which it cannot exit on zero edges. Cutting at all nonzero outputs bounds the number of runs by O(E_x+1), uniformly over placements. Equivalently, a silent nonconstant periodic word exists exactly when its discrete Fourier support lies among the common roots of the tap polynomials at its period’s roots of unity. The graph works even when the common zeros alone do not support any binary periodic word.

Example, b=2: the genuinely sparse 0/1 polynomial

    P(z)=(1+z+z²+z³)(1+z^5+z^10+z^15)

has two rails u=1,5, both with tap polynomial t²−1. Mark every other position from 0 through 2L−2. There are L runs, but both rails telescope to two endpoint marks each. In fact the boundary product is exactly (1−z^(2^(2L)))(1−z^(5·2^(2L)))/[(1−z)(1−z^5)]. The whole clock stays bounded, despite a growing number of runs. A one-step derivative would have reported the opposite.

## Brownian law whenever actual energy diverges

For any sequence of finite placements with E_x→∞, reveal the first J base-b digits and read the conditional mean of the boundary log modulus. Normalize by √E_x and use the deterministic clock A_J=Σ_{j<J}w_jᵀK w_j/E_x. The resulting path converges to standard Brownian motion. The same holds for the radial log modulus at radius exp(−b^(−J)). No run spacing is required. The proof below is included to handle placements whose digit range grows arbitrarily faster than the energy.

1. The reverse differences are centered with respect to the tail σ-field at j+1, with conditional covariance V(T^(j+1)θ), where V=L(H Hᵀ) and ∫V=K. Approximate V in L¹ by its conditional mean on the first m digits. The error in any normalized accumulated bracket is O(||V−V_m||₁) in L¹, uniformly even when taking the largest absolute partial error, since Σ||w_j||²=O(E_x). For fixed m the centered approximate terms are m-dependent, and their summed variances on any interval are O_m(Σ||w_j||⁴)=O_m(E_x). Thus the normalized bracket converges to its deterministic clock at every fixed clock time, uniformly in probability by monotonicity and a finite clock mesh. Bounded w_j and H in L⁴ give Lindeberg via Σ E|w_j·H|⁴/E_x²=O(1/E_x). One may truncate the geometric post-support tail with bounded L² cost. Apply the bracket form of the [martingale FCLT](https://arxiv.org/abs/0712.1929) in reverse index order, then reverse Brownian time by subtracting from the endpoint. Deterministic maximal clock mesh is O(1/E_x).

2. For each channel the L⁴ error of projection onto m digits is O(ρ^m), ρ<1; the same holds for H. For an elementary estimate, truncate the logarithm at distance ε^(1/2) from each of its finitely many zeros, with ε=b^(−m). The untruncated part on those neighborhoods has L⁴ norm O(ε^(1/8)|log ε|). The clipped function has Lipschitz constant O(ε^(−1/2)), so its mesh-ε projection error is O(ε^(1/2)). For j≥J the conditional mean of H(T^jθ) on the first J digits is exactly zero. For j<J the L⁴ errors are bounded by the convolution of ||w_j|| with a geometric kernel in J−j. Taking ℓ⁴ norms in J, the fourth power is O(Σ||w_j||⁴)=O(E_x). This bounds the fourth moment of the maximum over all prefixes, so the error is o_P(√E_x).

3. For the radial claim, compare the radial readout to Σ_{j<J} e_j·G(T^jθ). Before J the L⁴ radial-to-boundary error has geometric decay with J−j: at fixed u, the same clipping estimate near zeros bounds the norm by O((1−r)^η) for some η>0 at radius r tending to 1. This uses |1−r e^(2πit)| comparable to (1−r)+dist(t,Z) for r near 1. For j≥J use |log|1−r e^(2πit)||≪r at r≤exp(−1), giving doubly exponential decay. The exact comparison of truncated boundary tap sum to Σ_{j<J} w_j·H(T^jθ) has only the endpoint term w_{J−1}·MG(T^Jθ). The same ℓ⁴ estimate for e and w bounds the maximum fourth moment by O(E_x). This yields the same path limit and handles all J at once.

For a finite bank of different masks or comparison views, polarize the matrix clock: exact increment covariance is w_j^(a)ᵀK w_j^(c). If the normalized cumulative covariance clocks converge uniformly to deterministic continuous functions, the same proof gives a joint continuous Gaussian path with independent increments and those clocks. In general a single scalar clock cannot force the matrix curve to be proportional to time; the lag-one view is the simplest example.
