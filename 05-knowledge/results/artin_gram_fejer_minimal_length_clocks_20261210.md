# Artin Gram positivity needs only N+1 clock sites at order N

The [finite-clock Fejér criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1796867465853929) avoids determinants by a no-aliasing clock of length \(2N+1\). For the Artin logarithmic-derivative tower one can use the shorter clock **\(M=N+1\)**, even when the examined orders \(N\) are arbitrarily sparse. More generally any \(M_N\ge N+1\) works. This is not a conclusion for arbitrary formal Toeplitz sequences: it uses the singularity geometry of the Artin germ.

Let \(t_j\) be the [prime-side Artin moments](artin_joint_holomorphy_grh_single_prime_toeplitz_tower_20261210.md) and
\[
f_N(z)=\sum_{|j|\le N}\left(1-\frac{|j|}{N+1}\right)t_j z^j.
\]
If on an unbounded sequence of orders these readings are nonnegative at all \(M_N\)-th roots, or bounded below by \(-\epsilon_N\) with certified \(\epsilon_N\to0\), the whole Toeplitz tower is PSD. The converse follows by positive evaluation on geometric vectors, for any clock length at all.

## The aliases first rule out off-line singularities

For each tested order the nonnegative discrete weight \(f_N+\epsilon_N\) has mean \(t_0+\epsilon_N\): since \(M_N>N\), there is no alias at zero. Its every discrete Fourier coefficient has modulus at most that mean. If \(M_N-N\) is unbounded along a subsequence, pass to one where it tends to infinity. For each fixed moment eventually there is no alias, and the usual discrete-measure limit immediately gives PSD.

Otherwise there is an unbounded subsequence with \(M_N-N=K\) fixed, \(K\ge1\). For each fixed \(\ell\ge0\) use the discrete coefficient at index \(j=K+\ell\). For large \(N\) it is exactly
\[
\left(1-\frac j{N+1}\right)t_j+
\frac{\ell+1}{N+1}\,\overline{t_{N-\ell}},
\]
since the only alias is the negative index \(j-M_N=-N+\ell\). Thus \(t_{N-\ell}=O_{K,\ell}(N)\) on the tested subsequence.

If the Cayley germ had an interior pole, let \(J\) be the number of poles of smallest modulus. The [nearest-pole Vandermonde argument](artin_gram_finite_witness_localized_boundary_poles_20261210.md) says every sufficiently late block of \(J\) consecutive coefficients contains one of exponential size. The preceding bounds for \(\ell=0,\ldots,J-1\) contradict this, even on arbitrarily sparse orders. Reflection rules out left-side singularities too.

## Once on the line, aliases vanish in every fixed moment

With no off-line zeros or poles the signed atomic boundary representation gives a finite-total-variation measure. In particular \(t_j\) is uniformly bounded, even if some signed masses are negative. For each fixed \(j\), any alias has weight \(O_j(1/N)\) on the \(K\)-subsequence. The discrete positive weights therefore have moments tending to \(t_j\). Their finite PSD moment matrices converge to each target block. This proves PSD and hence the joint Artin holomorphy/GRH criterion, now with a clock of only \(N+1\) samples.

For comparison, at a fixed buffer \(K\) an unrestricted formal sequence can fool every such clock: set \(t_0=1\), \(t_j=i(j-K+1)_+\) for \(j>0\), and \(t_{-j}=\overline{t_j}\). The two terms in each possible alias cancel exactly, leaving all clock values equal to one even though the two-point Gram bound fails for large \(j\). The Artin geometry eliminates this fake through its boundary summability after the off-line poles have been ruled out.
