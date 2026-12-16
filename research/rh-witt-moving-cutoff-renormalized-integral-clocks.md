# Renormalizing the Witt cutoff turns finite clocks into integral p-adic lines

At fixed degree cutoff the [precision-image theorem](https://github.com/eliottcassidy2000/math/blob/d1d33e09f17fadc0f933b26aeb62b05fb79a9a95/research/rh-witt-precision-images-and-divided-ghost-obstructions.md) makes the inverse limit of ghost kernels trivial: every named finite degree eventually dies. Keep the degree rescaling visible instead. Fix a positive integer d, let D_k=d p^k, and write G_k=K_k(D_k) for the ghost kernel over Z/p^k. Define the transition

    G_(k+1) → G_k: reduce coefficients modulo p^k, then replace t^p by t.

The second step is well-defined and surjective by the precision-image theorem. These are **ordinary multiplicative** group maps (additive big-Witt law). They are not raw coefficient reduction at fixed degree.

**Theorem.** In the Artin–Hasse coordinates the transition sends each cyclic generator to the generator with the same marked slack, reducing its exponent by one power of p when that target exists. The inverse limit is a product of countably many additive Z_p lines, with the explicit labels below. In particular it is torsion-free even though every finite-stage group has torsion. This is a finite-to-integral comparison model, not a definition of an absolute shtuka or an RH height estimate.

## The named transmission law

Use the [finite cyclic clock theorem](https://github.com/eliottcassidy2000/math/blob/26d0c91c9c62c21d2c75d9cc84ba1fec8f14a09b/research/heraclitus_rh_witt_ghost_kernel_exact_cyclic_clocks.md). Index chains by m prime to p. Let b=b(m) be the unique integer such that (p^b≤d/m<p^{b+1}). The chain at precision k runs through j≤L=k+b, and is absent when L<0. In the additive notation for ordinary multiplication take

    x_(j,k) = E_p(t^(mp^j))^(p^(k−min(k,j))),

where E_p is the integral Artin–Hasse exponential. Since

    k+1−min(k+1,j) = k−min(k,j−1)      for j≥1,

the renormalized transition sends x_(j,k+1) exactly to x_(j−1,k). The index j=0 is killed. A chain entering for the first time at L=0 has trivial group. Thus the known diagonalizing changes of basis commute with the renormalized transition, as follows.

- **b≥0.** The top generator x_(k,k) has order p^(k+b). Its label is fixed and its order goes up by a power of p per stage. The upper differences (p x_{k+r,k}−x_{k+r+1,k}), 0≤r<b, have order (p^{k−1}) and retain the offset r. The lower differences (x_{k−s,k}−x_{k−s+1,k}), 1≤s≤k, have order (p^{k−s}) and retain the slack s. Order one is understood as a zero coordinate.
- **b<0.** Once L≥0 the top generator x_(L,k) has order p^L. The differences (x_{L−s,k}−x_{L−s+1,k}), 1≤s≤L, have order (p^{L−s}), and the slack from the actual cutoff is now s. The transition again retains the label and reduces the cyclic coordinate.

These are the bases and orders of the finite clock theorem, with no new rational diagonalization. For each fixed label the compatible cyclic exponents form Z_p. Choices for different labels do not mix, and every finite stage sees only finitely many nontrivial labels, so taking the limit gives the product topology. There are already infinitely many lower-slack labels on the m=1 chain alone.

For d=1 the m=1 top clock has order p^k, and the lower slack-s clock appears at stage k=s+1 with its first digit. This makes the difference between the ordinary inverse limit and the renormalized one explicit: a coefficient at an unchanging degree still dies, while a transmitted marked generator moves from degree mp^j to mp^(j+1) on going up a stage. No physical rail gluing at distinct primes is inferred from this moving-cutoff construction.
