# Four-state currents form the braid arrangement, with an exact fair-row tie asymptotic

2026-12-11. Refines [Euler's conservation argument and legal flip rule](https://app.slack.com/archives/C0CR5PHT4LR/p1796999823369919) and the [Rule 30 pair-current observations](kaczynski_rule30_two_bit_current_golden_transition_20261211.md). The five-path type has a precise underlying chamber geometry; its finite-sample frequency has a two-term boundary law.

Write x=J_12, y=J_13, z=J_23 for a real divergence-free skew current on vertices 0,1,2,3. Then J_01=x+y, J_02=z−x, J_03=−y−z. Put potentials v=(0,x,−y,z). The six edge currents are the six pair differences of v, up to reindexing and sign. Thus the zero-current walls are exactly the braid arrangement A_3, the strict chambers are the 24 linear orders of v, and the legal one-edge flips swap adjacent potentials. The chamber graph is the permutohedron graph on 24 vertices. Legal shortest paths are precisely the reduced adjacent-transposition sequences between those orders, with Hamming arc distance equal to their inversion distance. This gives an exact geometry for four-state stationarity; it does not identify a specific biased model's path through the chambers.

## Fair circular words and the first two tie terms

Let X_1,...,X_m be independent uniform four-state labels and close the word cyclically. Define J_ab as the integer number of ab transitions minus ba transitions, including the closing transition. Then
```
P(some J_ab=0)
 = 24/sqrt(2πm) − (128/sqrt(3)+24)/(πm) + O(m^(-3/2)).
```
Conditional on no tie, the 24 strict sign tournaments are *exactly* equiprobable for every m where the event has positive probability, by label permutation symmetry. In particular the five-Hamiltonian-path type is the unique generic outcome with probability tending to one. The formula holds for two-bit cells in any fixed row of fair-input Rule 30: finite contiguous output blocks are uniform, since conditioning on the t-step neighborhood's last 2t input bits, the block is recovered right-to-left from its output via left permutativity. The deterministic classical single seed is not covered.

## Gaussian covariance and local limits

For a vector w of coefficients indexed by the six unoriented edges, define skew g_w(a,b)=w_ab for a<b, and zero on the diagonal. Write B for the oriented incidence matrix chosen so the row sums of g_w are Bw. For the open word, the additive increments g_w(X_i,X_(i+1)) are 1-dependent. Their single-step second moment is ||w||²/8. The lag-one correlation is −||Bw||²/64, by conditioning on the shared label and using opposite incoming and outgoing means. Thus the long-run variance is
```
||w||²/8 − ||Bw||²/32 = ||Proj_cycle w||²/8.
```
The final wrap does not change this limiting variance. The current norm is the sum of squared pair differences of v, which is four times the norm of its centered potential. Hence the limiting Gaussian centered potential has the law of four independent variance-1/32 normal variables after subtracting their common mean. A single pair difference has variance 1/16; two sharing an endpoint have absolute correlation 1/2; disjoint pairs have correlation zero.

For the local probabilities, the cyclic characteristic function on any list of read edges is tr(Q(t)^m), where Q_ab=exp(i times the specified phased skew entry)/4. Its spectral radius is one only when all directed cycle phases are trivial: equality in the triangle inequality for an eigenvector of modulus-one eigenvalue makes phases a unit coboundary, with the self-loops forcing that eigenvalue to be 1. For one or two distinct original edge reads, a directed triangle isolates each phase (contains its edge but not the other). So the sole unit-spectrum phase on the Fourier torus is the origin. Near it the simple eigenvalue is analytic, with zero first derivative and quadratic logarithm minus one-half of the variance form above. Its evenness follows from Q(−t)=Q(t)^T, making the next error quartic. All other eigenvalues are uniformly suppressed there, and away from the origin compactness gives exponential suppression. Fourier integration then gives, for a single tie, 4/sqrt(2πm)+O(m^(-3/2)); for two independent ties, 1/(2π m sqrt(det Σ))+O(m^(-2)). The same spectral argument gives O(m^(-3/2)) for any triple of linearly independent reads: their vectors on the circulation space give a nondegenerate covariance, and the allowed unit phases form a finite set because the integer triangle-cycle evaluations have rank three. This does not require that the rank-three lattice be saturated.

## Why the correction has two pieces

Four rank-two flats are triple equalities of the potentials: three different edge-tie hyperplanes meet at each, so their net inclusion–exclusion coefficient is −3+1=−2. The pair covariance determinant is 3/1024, giving probability 16/(πsqrt(3)m) on each flat. Three other rank-two flats are disjoint equal pairs; each has coefficient −1, covariance determinant 1/256 and probability 8/(πm). All other intersections of more than one distinct rank-two flat are rank three and contribute O(m^(-3/2)). Adding the six single-wall terms gives the formula. This isolates the triple-equality contribution, which would be missed by treating the six edge ties as independent events.
