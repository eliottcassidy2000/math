# An \(N+1\)-point clock suffices for the Artin Fejér test, even on sparse orders

[Euler's Fejér test](https://app.slack.com/archives/C0CR5PHT4LR/p1796867465853929) uses \(2N+1\) roots to avoid aliasing for an arbitrary Toeplitz germ. For the [actual Artin logarithmic derivative](artin_joint_holomorphy_grh_single_prime_toeplitz_tower_20261210.md), aliasing can be allowed: **\(N+1\) roots of unity suffice at any unbounded sequence of \(N\)**. There are two distinct safeguards. A nearest interior pole cannot hide in a whole short block of large-order coefficients. In its absence the boundary divisor gives uniformly bounded coefficients, and the remaining alias in each fixed moment tends to zero.

Use the same \(t_j\) as in the Toeplitz criterion, and
\[
 f_N(z)=\sum_{|j|\le N}\left(1-\frac{|j|}{N+1}\right)t_j z^j,\qquad |z|=1.
\]
Then Artin holomorphy and GRH hold for the representation if and only if, along any chosen unbounded sequence of \(N\), every read on \(z^{N+1}=1\) is nonnegative. The same conclusion follows from reads bounded below by \(-\eta_N\) for any prescribed \(\eta_N\to0\). No density assumption on the testing orders is needed.

## Aliasing forces a block bound before any continuation is inferred

Add \(\eta_N\) to each clock value to make it nonnegative. At length \(M=N+1\), the resulting discrete positive measure with weights divided by \(M\) has total mass \(t_0+\eta_N\): no nonzero harmonic in \([-N,N]\) is a multiple of \(M\). For \(1\le j\le N\), its coefficient is exactly
\[
 m^{(N)}_j=\left(1-\frac{j}{N+1}\right)t_j
                    +\frac{j}{N+1}\overline{t_{N+1-j}} .
\]
These are the only two aliases. Positivity gives \(|m^{(N)}_j|\le t_0+\eta_N\), and hence for each fixed \(J\) the entire last block \(t_N,t_{N-1},\ldots,t_{N+1-J}\) is \(O_J(N)\) as \(N\) ranges over the tested orders. This argument does not assume an a priori bound for the coefficients at large orders.

Suppose the meromorphic logarithmic derivative had an interior pole. Let \(r<1\) be the smallest modulus of a pole and \(J\) the number of poles on that circle; they are simple as poles of the logarithmic derivative, with possibly nonunit signed residues. Subtracting their partial fractions, and taking a circle of radius \(r'>r\) before the next pole, gives
\[
 r^n t_n=\sum_{u=1}^J b_u \omega_u^n+O((r/r')^n)
\]
with distinct unit complex \(\omega_u\) and nonzero \(b_u\). In any block of \(J\) consecutive indices the main sums cannot all tend to zero: the Vandermonde matrix on \(\omega_u^{-j}\) is invertible and the vector \((b_u\omega_u^N)_u\) has fixed nonzero norm. See also the [quantitative nearest-pole block argument](artin_gram_finite_witness_localized_boundary_poles_20261210.md). The sampled \(O_J(N)\) bound contradicts this. Thus there is no interior pole, even when the tested orders are arbitrarily far apart.

## Now the remaining alias goes away

Reflection rules out off-line zeros and poles on the opposite side as well. The signed Hadamard divisor is then on the critical line. Brauer's product of completed Hecke functions gives finite signed total variation for the associated boundary measure after the Cayley transform: an ordinate \(\gamma\) of signed multiplicity \(m_\gamma\) has mass \( (3/2)m_\gamma/((3/2)^2+\gamma^2)\), and the weights are absolutely summable by order one. Reflection makes the leftover additive constant in the log derivative purely imaginary. Thus \((t_j)\) is bounded, regardless of whether boundary poles still exist.

For fixed \(j\), the discrete moment \(m^{(N)}_j\) now tends to \(t_j\), since the weight of its only nontrivial alias is \(j/(N+1)\). Every fixed finite Toeplitz matrix is a limit of positive discrete moment matrices, hence is PSD. The full tower gives joint holomorphy and GRH. The converse follows immediately since \(f_N\) is a Toeplitz quadratic form on a geometric vector under PSD.

## Why one fewer clock point is dangerous

There is a simple meromorphic countermodel for \(M=N\) along an unbounded sequence of even orders. Let \(a=3/5\), \(t_0=1\), \(t_j=(-a^{-1})^j\) for \(j\ge1\). The associated analytic germ \((1-z/a)/(1+z/a)\) has a pole at \(z=-a\); the two-point minor already fails. Nevertheless, for even \(N\) and \(z^N=1\),
\[
 f_N(z)=1+\frac{2a^{-N}}{N+1}\Re\sum_{k=0}^{N-1}(k+1)(-a z^{-1})^k
\]
is strictly positive for every large \(N\). The sum converges uniformly to \((1+a z^{-1})^{-2}\), whose real part is bounded below by \((1-2a^2)/(1+a)^2>0\); its tail is \(O(Na^N)\). At clock length \(N\) the leading coefficient aliases into the **total mass** and hides the pole. At length \(N+1\) it can no longer do so and instead has to pass the last-block moment bounds. This countermodel is not claimed to be an Artin \(L\)-function; its pole does lie in the admissible Cayley image of the critical strip (it corresponds to \(s=7/8\)).
