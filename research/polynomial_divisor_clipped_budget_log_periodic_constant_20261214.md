# The sharp clipped divisor budget has an explicit logarithmic oscillation

Use the independent marked model of the [clipped first-moment theorem](https://github.com/eliottcassidy2000/math/blob/171a46f163b372e2b8ec2014ccea08ac9695ec57/research/linear_scale_polynomial_divisor_sparsity_and_sharp_clipped_budget_20261214.md), with fixed A>0 and good primes p≤z (one may omit any fixed finite initial segment). Let \(L=\sum h_p/p\), \(E_p=1+h_p/(p-1)\), \(b=\log 2\), \(t=-\log b/b\), and \(\delta=1+t-2^t\). Put \(s_z=\log A-\sum_{p\le z}\log E_p\). There is a strictly positive continuous b-periodic function \(\mathcal P\) such that
$$
U_z(A)=\frac{\mathcal C\,e^{-\delta L}}{\sqrt{2\pi\,2^t L}}\big[\mathcal P(s_z)+o(1)\big].
$$
The product \(\mathcal C=A^t\prod_p[\mathbf E(1+V_p)^t\,E_p^{-t}\exp(\delta h_p/p)]\) converges to a strictly positive limit. This refines the previous order bound in mark depth only; no passage to growing input-height moduli is made.

Tilt the independent \(V_p\) by \((1+V_p)^t\). Under the tilted law define a correction \(J_p=0\) for \(V_p\le1\), and \(J_p=\log(1+V_p)\) when \(V_p\ge2\). The sum \(J=\sum_p J_p\) is almost surely finite by the summable \(O_F(p^{-2})\) exceptional probabilities. Put \(K(x)=e^{-tx}\) for x≥0 and \(e^{(1-t)x}\) for x<0. Then
$$
\mathcal P(s)=\mathbf E\sum_{j\in\mathbb Z}K(s+J+jb).
$$
This uses the actual higher-valuation corrections instead of smoothing them into the tilt.

Indeed condition on the entire set and values of the exceptional \(V_p\ge2\), using the coupling to the infinite independent family. Eventually these are a fixed finite set. The other primes are Bernoulli with probabilities \(q_p=2^t h_p/p+O_F(p^{-2})\). Their count has mean \(2^t L+O(1)\) and variance \(2^t L+O(1)\), with \(s_z+b\,2^t L=O(1)\). The Fourier local limit argument in the previous note gives the central Gaussian atom uniformly at bounded distance from this mean, so after multiplying by \(\sqrt{2\pi\,2^t L}\) the kernel expectation tends to its full translated lattice sum, with error tending to zero uniformly in the translated lattice phase for each fixed exceptional configuration. For justification of averaging the error, when the removed variance is at most half the full variance the Fourier maximum-atom bound gives a uniform constant times the bounded lattice sum. The complementary configurations contribute \(O(1/L)\) to the *unscaled* expectation since the expected removed variance is \(O(1)\); after scaling this is \(o(1)\). Dominated convergence proves the formula. The tilt normalizer is exactly the finite partial product in \(\mathcal C\) times \(e^{-\delta L}\).

The periodic function is not a constant, for example if the fixed initial exclusion makes the sum of exceptional probabilities <1/2. In that case \(\Pr(J=0)>1/2\), so the Fourier coefficient of its law at every integer frequency has nonzero modulus by the triangle inequality. The periodized kernel has nonzero Fourier coefficient at every frequency: its real-line transform is \(1/(t+i\xi)+1/(1-t-i\xi)\), with numerator 1. Thus \(\mathcal P\) is nonconstant and every harmonic survives. The phases \(s_z\bmod b\) wind arbitrarily often with steps tending to zero, since the sum of log \(E_p\) diverges and its increments tend to zero. Hence the normalized clipped budget has distinct subsequential limits in this version of the marked model, not one universal prefactor.

The structural transfer is a two-scale read: normal deviations govern the \(L^{-1/2}\) envelope; the rare higher valuations translate the surviving binary lattice before the final readout. No information about actual co-occurrence of distinct linear-scale divisors is recovered by this refinement.
