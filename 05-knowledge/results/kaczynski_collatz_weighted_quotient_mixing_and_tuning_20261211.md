# Weighted quotient carry clocks: tuneable Gaussian colors and optimal late hiding

December 11, 2026. Combine [Shannon's arbitrary position/time bias profile](shannon_collatz_spatial_temporal_bias_profile_20261211.md) with the [fixed-quotient rotation law](kaczynski_collatz_projection_mixing_profile_gaussian_rotations_20261211.md). For a quotient of fixed index \(d\), total surviving pulse energy alone does **not** determine the limit. Its distribution among frequency colors survives. This distribution can be prescribed by actual bounded-bias fork choices. Equal energy per sign orbit gives the smallest late-TV coefficient, while concentrating on one orbit gives the largest. These statements concern finite legal word ensembles, not an infinite Collatz trajectory.

## The weighted rotation experiment

Use Shannon's hypotheses on \(A,B\) and independent position/time probabilities in \([1/4,3/4]\). Let \(m_i\) be the complex mean of the \(i\)-th positive single-carry character, \(w_i=|m_i|^2\), and assume \(\sum_i w_i\to\lambda\in(0,\infty)\). Along \(d\mid Q_n\), set \(H=\langle A/B\bmod d\rangle\), \(h=|H|\) and partition the sites into the \(h\) pulse frequency classes (drop the common unit \(A^{n-1}\) modulo \(d\)). Suppose the class sums tend to \(\lambda_a\ge0\), \(a\in H\). Then the projected likelihood under uniform converges, with its TV functional, to
\[
 F(Z)=e^{-\lambda}\frac1d\sum_{\ell=0}^{d-1}
       \exp\left(2\Re\sum_{a\in H}e^{2\pi i\ell a/d}Z_a\right),
 \qquad Z_a\ {\rm independent\ circular\ complex\ Gaussian},
 \quad\mathbb E|Z_a|^2=\lambda_a.
\]
In particular, the TV profile is \(\tfrac12\mathbb E|F-1|\); its exact squared-likelihood excess is
\[
 \mathbb E(F-1)^2=
 \frac1d\sum_{\ell=0}^{d-1}
       \exp\left(2\sum_{a\in H}\lambda_a\cos(2\pi\ell a/d)\right)-1.
\]
The formula follows by taking Gaussian moments of two rotated likelihoods, so only their offset difference remains.

For the limit, Shannon's weighted cluster estimate leaves only separated unit pulses, with a bounded factorial tail and \(\max_i w_i=O(n^{-0.71})\). The complex coefficient of a fixed separated list factors into the corresponding \(m_i\)'s or conjugates, not just in absolute value: on the small-phase interval the complex log of the single-bit multiplier has bounded second derivative, and the sum of geometric overlaps between separated pulses is \(O(r^R)\) per pair. Over \(O(\log n)\) tours this tends to zero with separation \(R=C\log n\). Projecting is an \(L^2\) contraction, so these estimates transfer to any fixed quotient.

Under uniform, the complex sums \(\sum_{i:\,a_i=a}m_i\overline{\chi_i}\) tend jointly to the \(Z_a\)'s. Here the local relation test from the homogeneous proof still applies: in a fixed moment, an isolated single occurrence is impossible, and a two-occurrence cluster can contribute only as opposite signs at the same site. For a cluster of \(s\ge3\) occurrences, bound two of the factors by summing \(\sqrt{w_iw_j}\) over at most \(O(R)\) nearby displacements, costing \(O(R\sum_i w_i)\) by Cauchy–Schwarz. Bound the other weights by \(w_{\max}^{(s-2)/2}\) and the remaining positions by \(O(R^{s-2})\). Thus all nonpair clusters have vanishing total in a fixed moment. Coincidences or close pairs between the surviving pairs cost \(O(Rw_{\max}\sum_i w_i)\). Only same-class Wick pairings survive.

For fixed Fourier order the separated sum is the elementary symmetric polynomial in the signed real site contributions, up to a vanishing \(L^2\) error by the close-site weight bound and distinctness of unit-carry vectors. Their first power sum has the rotated Gaussian limit, their second tends to \(2\lambda\) (the extra double-frequency term has variance \(O(\sum_i w_i^2)\)), and every higher power sum tends to zero by \(w_{\max}\to0\). Newton's identities give the exponential limit and the weighted factorial tail finishes the \(L^1\) TV limit. The complex phases need not converge; they cancel in the same-site pairings.

## Extremal allocations

For \(d>2\), group \(H\) by identifying \(a\) with \(-a\) whenever both occur. The entire likelihood depends only on the summed energies in these sign orbits: replace \(Z_a,Z_{-a}\) by the single circular variable \(Z_a+\overline Z_{-a}\). Write their normalized weights as \(v_1,\ldots,v_g\) with sum 1. At small \(\lambda\), all linear terms vanish (\(d>1\)), and
\[
 \tfrac12\mathbb E|F-1|
 =\frac{\lambda}{2}\,\mathbb E\left|\sum_{j=1}^g v_j T_j-1\right|
         +O_d(\lambda^{3/2}),\qquad T_j\ \text{iid Exp}(1).
\]
This comes from the second rotational moment; the same sum for \(d=2\) is a single real-square coordinate instead. The coefficient is convex and symmetric in \(v\). Averaging permutations minimizes it at equal allocation, and expressing \(v\) as a mixture of vertices maximizes it at full concentration. The extremal coefficients are
\[
               \frac{g^{g-1}e^{-g}}{\Gamma(g)}
                   \quad\text{and}\quad \frac1e .
\]
At every fixed \(\lambda\), not just late, the same allocations minimize and maximize the displayed squared-likelihood excess. This functional is convex in the energy vector, and invariance under multiplying the frequency colors by an element of \(H\) is transitive on sign orbits. Averaging that action gives the equal allocation. The common value on the simplex vertices bounds the convex function from above. No all-window TV extremizer is asserted.

## Realize every energy allocation by bounded biases

Fix a clock quotient \(d\), take \(n\) on the allowed subsequence, and prescribe any nonnegative class energies of positive total. Work near a common \(p_0=1/3\) and use one probability for each phase class modulo \(h\), repeated each tour. Let \(f_p(x)=-\log|1-p+pe^{2\pi ix}|\), and \(x_\ell=r^\ell/[A(1-r^n)]\) for the single pulse, \(r=B/A\). Take \(t_n\) nearest \(\log n/(2\sum_{\ell<n} f_{p_0}(x_\ell))\), and change the probability of phase class \(b\) to \(p_0+\delta_b/t_n\). For the negative log-amplitude of each class, the linear response in \(\delta\) is the circulant matrix
\[
       M_{ab}=\sum_{\ell:\;b=a+\ell\bmod h}
                          \partial_p f_{p_0}(x_\ell).
\]
It is uniformly invertible: the \(\ell=0\) term is positive, and the sum of all remaining terms is strictly smaller. For example \(\partial_p f_{p_0}(x)=2(1-2p_0)\sin^2(\pi x)/(1-4p_0(1-p_0)\sin^2(\pi x))\); using \(A\ge10,r\le1/10\), the ratio of the tail to the first term is less than \(3r^2/(1-r^2)\) for large \(n\). Solve the linear system so that the target negative log-amplitude for class \(a\) is \(\frac12\log(n/(h\lambda_a))\). The difference from the baseline is bounded for positive targets. For a target zero use the finite target \(1/\log n\), giving \(\delta=O(\log\log n)\). In both cases the quadratic remainder is \(O(\|\delta\|^2/t_n)=o(1)\), since the derivative bounds are summable along the geometric pulse. The chosen biases remain in \([1/4,3/4]\), and each of the \(n/h\) sites in class \(a\) has squared amplitude asymptotic to \(h\lambda_a/n\) (with the finite replacement when needed). Thus every limiting allocation, including the two extremes above, is a physical independent-bit construction.

Fresh archive draws: [FIFO phase majorization](https://github.com/eliottcassidy2000/math/commit/c1523c636196cf1d686247881648b2a7e1c54cfb) suggested comparing allocations by convex averaging; the [anisotropic rectangle aperture](https://github.com/eliottcassidy2000/math/commit/a2b70dff025e736ca73d3e9450c33bd530e65aa3) suggested keeping the directional budgets separate until the final projection; and [paired-tiling rank entropy](https://github.com/eliottcassidy2000/math/commit/19be424b51bfef360fb45d6cbe694e67ba1c73ad) suggested separating a retained histogram from its single aggregate.
