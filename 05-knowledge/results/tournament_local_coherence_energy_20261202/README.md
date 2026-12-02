# A local coherence energy for marked tournaments

2026-12-02. A finite counterpart of the supplied automorphic local-energy argument, not an automorphic criterion or a Chan–Pak proof. Analytic background: [Lagarias, Li coefficients for automorphic L-functions](https://www.numdam.org/articles/10.5802/aif.2311/). Combinatorial background: [pointing the tiling polynomial](../tournament_pointing_derivative_20261202/README.md), [panel holonomy](../tournament_tensor_holonomy_20261202/README.md), [Moore marked neighborhoods](../moore_chanpak_inverse_20261129/NEIGHBORHOODS.md), and the older [Collatz coherence distinction](../collatz_coherence_20260930_trichotomy_hexagon_motifs.md). The transfer is of the proof mechanism: sweep a real probe parameter, distinguish modes by their poles, then use phase cancellation in energy rather than in the original count.

## A finite two-regime theorem

Let \(\mathcal F\) be a nonempty finite family of distinct subsets of a ground set E, with nonzero complex coefficients \(c_S\). Choose distinct real tags \(\gamma_e\). Let a>0 and take b_e>0 for each e. Define, for real τ,
\[
w_e(\tau)=\frac{\tau-\gamma_e-i b_e}{\tau-\gamma_e+i a},
\quad W_S=\prod_{e\in S} w_e,\quad
C_{\ell}(\tau)=\sum_{S\in\mathcal F}c_SW_S(\tau)^\ell,\qquad
\mathcal E_\ell(I)=|I|^{-1}\int_I|C_\ell(\tau)|^2d\tau
\]
for any bounded interval of positive length. Then
\[
\lim_{\ell\to\infty}\mathcal E_\ell(I)^{1/\ell}=\max_{S,\tau\in\bar I}|W_S(\tau)|^2.
\]
If all b_e=a (neutral probes), then the stronger identity
\[
\lim_{\ell\to\infty}\mathcal E_\ell(I)=\sum_S|c_S|^2
\]
holds. Global vertex labels, if used to assign edge tags, are only fixtures for the probe; this scalar limit is independent of their choice. If a family has repeated subsets, combine coefficients before applying the result.

Proof of the neutral identity: \(w_e\) has unit modulus, with phase derivative \(2a/[(\tau-\gamma_e)^2+a^2]\). Two different subsets have a phase-derivative difference that is a nonzero rational function: the pole at \(\gamma_e+ia\) for any edge in the symmetric difference cannot be canceled by another edge. Each off-diagonal phase therefore has only finitely many stationary points on a bounded interval. Omit small neighborhoods of them, integrate by parts on the complement, then shrink the neighborhoods. The diagonal remains. Quantitatively, if the symmetric difference has t edges, the numerator of the derivative has degree at most 2t−2, so outside ε-neighborhoods of the zeros the derivative magnitude is at least constant times ε^(2t−2) for ε≤1. Split further into finitely many intervals of monotonic derivative. The integration-by-parts bound is O(ε + 1/[\ell ε^(2t−2)]), giving O(\ell^(-1/(2t−1))) with constants depending on the probe and interval.

Proof of the exponential identity: group the subsets by their footprint on the tilted edges, those where b_e≠a. Distinct footprints have distinct squared-modulus rational functions: a tilted denominator pole at \(\gamma_e+ia\) cannot be canceled by its numerator or another tag. Thus all ties of distinct footprints occur at finitely many real points on a compact interval. For any r below the largest modulus R>0, there is a closed subinterval J on which a single footprint has modulus >r and all others are smaller by a uniform ratio <1. Factor the leading footprint's product out of \(C_\ell\) on J. Its remaining neutral sum has a positive limiting normalized energy by the first part; the contributions of the other footprints tend uniformly to zero after division by the leading product. This gives a positive constant times \(r^{2\ell}\) as a lower bound, while the triangle inequality gives the upper bound O(\(R^{2\ell}\)). Take r up to R. If there is only one footprint, use the same proof without any error term. The argument allows positive and negative or complex coefficients.

## A tournament flip can change five paths without changing the count

Apply neutral tags to oriented arcs, and let the footprint of a spanning directed path be its set of arcs. This is injective on directed paths. Assign coefficient +1 for paths of a tournament T and −1 for paths of T' on the same labelled vertices, combining duplicates. Then the limiting normalized energy of the difference is \(|\operatorname{Ham}(T)\triangle\operatorname{Ham}(T')|\), not the square of the difference in their counts. Similarly the limiting inner product of the two neutral probes counts surviving paths. These are local-in-τ identities on **any** interval of positive length.

A replay enumerates the five-vertex tournaments with arc-mask bits indexed by pairs \((i,j)\), \(i<j\), in lexicographic order, with bit 1 meaning i→j. The masks 8 and 24 differ only at (1,2). Both have nine paths, but the one flip loses five and creates five: only four survive. Their signed-comparison energy tends to 10, while the difference of ordinary counts is 0. The replay verifies this is the greatest turnover of a count-preserving flip on five labelled vertices. This doesn't rely on any statement about whether the endpoints are isomorphic.

For a **single** flip one may even use unoriented tags when there are at least three vertices. Two spanning paths with the same undirected edge set are equal or reverses; reverses across two boards require that all edges of the path were flipped, impossible with a single flip when the path has at least two edges. That simplification fails for a converse comparison, where every unoriented footprint survives even if no oriented one does.

A tilted probe can ask whether a designated arc occurs at all, without assuming the signs of other channels agree. Take b_e>a only on one arc e and keep the other probes neutral. The energy grows exponentially precisely when some footprint with nonzero coefficient contains e, and otherwise converges to the neutral value. More generally the exponent picks the largest tilted footprint, while the phase average keeps multiplicity within each footprint from being lost. The statement is an exact filter, not an efficient Hamiltonian-path counting algorithm.

## Moore version: coherent minus incoherent energy counts collisions

For an undirected d-regular graph on N=d²+1 sites, fix distinct endpoints u,v. Let the modes be the direct route and the two-step routes from u to v that actually exist, each with coefficient one. Tag undirected edges. For fixed endpoints the route footprints are distinct. At ℓ=0 the energy of this channel is M_uv², where \(M_{uv}=(A+A²)_{uv}\); at the neutral limit it is M_uv. The difference counts ordered pairs of distinct routes to the same endpoint.

The sum over ordered distinct endpoints gives an exact nonnegative defect:
\[
\sum_{u\ne v}(M_{uv}^{2}-M_{uv})
=\sum_{u\ne v}(M_{uv}-1)^2
=12\,\#C_3+8\,\#C_4.
\]
The first equality uses the radius-two budget \(\sum_{u\ne v}M_{uv}=Nd²=N(N-1)\). For the second, a collision is either a direct edge versus the other two edges of a triangle (six ordered endpoint choices times two route orders), or two different two-step routes forming a square (four ordered opposing endpoint choices times two route orders). Thus the very same probe distinguishes unobserved route collisions even when separate row totals have their required values. A row has zero defect exactly when its local board closes up; global zero is equivalent to the Moore condition in this regular order. The replay compares the pentagon with a ten-site cubic impostor (a decagon plus opposite edges): the latter has all 90 route slots filled counting multiplicity, yet has five squares and defect 40.

Neither calculation produces a new realized absolute odd target or settles degree 57. The lesson is about the observer: retain a local address through the sum if you want to tell two equal totals apart. Run node replay.js for the finite path/route audits; the limit proofs above are analytic, not an extrapolation of numerical oscillations.
