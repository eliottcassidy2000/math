# Artin Fejér clocks: sparse \(N+1\)-point tests and a mass-gated two-thirds clock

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


## A mass check permits a two-thirds clock

There is a smaller deterministic clock if one keeps the total mass as a separate check. Use **every** sufficiently large integer \(M\), and set \(N=\lfloor3M/2-\sqrt M\rfloor\). Read \(f_N\) at the \(M\)-th roots, require all reads to be \(\ge-\eta_M\), and also require their average to be at most
\[
 t_0\left(1+2\left(1-\frac M{N+1}\right)\right)+\eta_M,
 \qquad \eta_M\longrightarrow0.
\]
Under PSD both checks hold: the only nonzero terms aliasing into the mean are \(\pm M\), and \(|t_M|\le t_0\). The same theorem works with \(M/N\to c\) for any \(2/3<c<1\), still with \(M\) running through the integers. Thus the reduction is asymptotically from \(2N+1\) down to \(2N/3\) clock sites, with a mean constraint computed from those very same reads.

Put \(\Delta=N-M\). After adding \(\eta_M\) to the reads, the positive discrete measure has bounded total mass by the additional check. To exclude a nearest pole with \(J\) tied points, take discrete coefficient indices \(j=\Delta+1,\ldots,\Delta+J\). Because \(j+M>N\) and \(2M-j>N\), only \(j\) and \(j-M\) contribute to each of these coefficients. In particular
\[
 |t_{M-j}|\ll N(1+|t_j|).
\]
If the nearest pole radius were \(r<1\), the same partial fractions as above give \(|t_j|\ll r^{-j}\). Multiplying the last display by \(r^{M-j}\) makes this whole block tend to zero: \(M-2j=3M-2N-O(J)\ge 2\sqrt M-O(J)\). The nearest-pole Vandermonde again contradicts that block. The mass cap matters here; otherwise an aliased \(t_M\) could give an unbounded positive mean.

With no interior poles the signed boundary measure is finite and has **no atom at \(z=1\)**, which is the infinite ordinate, not an actual critical-line zero or pole. The bounded coefficients therefore have
\[
 \frac1H\sum_{M=1}^H t_{M+j}\longrightarrow0,\qquad
 \frac1H\sum_{M=1}^H \overline{t_{M-j}}\longrightarrow0
\]
for every fixed \(j\); this follows by geometric summation at each atom and dominated convergence. On any fixed moment index \(j\), there are now at most three aliases, \(j\), \(j+M\) and \(j-M\). The first has weight tending to one; the other weights tend to \(1-c\) (here \(c=2/3\)), so their **Cesàro averages** tend to zero. This holds also for the mean, and the vanishing error buffer disappears upon averaging. Every fixed target Toeplitz block is a limit of averages of positive discrete moment matrices. This proves the same criterion with the shorter clocks. Unlike the \(N+1\) theorem, this Cesàro version uses a consecutive \(M\)-sequence; an arbitrary sparse sequence could lock onto one of the genuine boundary phases.
