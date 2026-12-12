# Arbitrary-time heat traces: a sharp count when finite multiplicity is known

**Exact finite spectral model; not a resolution of Selberg.** Fix a known total multiplicity $n\ge1$. A multiset of $n$ real eigenvalues, allowing repeated eigenvalues, is determined by its raw heat trace at **any $n$ distinct positive times**. With only $n-1$ distinct positive times there are two simple spectra of size $n$, all multiplicities one, with identical sampled raw traces, for which exactly one spectrum has an eigenvalue below $1/4$. The exceptional eigenvalue can be arbitrarily close to $1/4$. In particular the lower bound does not rely on commensurability of the heat times or on varying integer multiplicities.

This complements [Ramanujan's exact Chebyshev bound for arbitrary positive masses and equally spaced reads](https://github.com/eliottcassidy2000/math/commit/3ec394987b7792d34044c956b50bf80dda1f88d9). Here the finite counting measure and its total size are assumed known, not weighted by an initial heat normalization.

## The cumulative signed count allows at most n minus one sign changes

Subtract $1/4$ from each eigenvalue and put $x=\exp(1/4-\lambda)>0$. The heat read at time $t$ is $\exp(-t/4)\sum_i x_i^t$. Let $\mu=\sum_i\delta_{x_i}-\sum_i\delta_{y_i}$ for two competing lists and $F(x)=\mu((0,x])$. Cancel common atoms first. The nonzero signs of $F$, ignoring its zero intervals, can change at most $n-1$ times: expand each jump of integer size into steps of size one. Because the walk starts and ends at zero, every excursion away from zero uses at least one positive and one negative step; there are at most $n$ excursions. Observing the walk only after complete jumps cannot increase its sign changes.

If the reads are equal, integration by parts gives, for every sampled time,
$$
\int_0^\infty F(x)\,t x^{t-1}\,dx=0.
$$
If $F$ is not zero, let $k\le n-1$ be its number of sign changes. Choose one point between each pair of consecutive opposite-sign runs, allowing a single boundary point when there is no zero interval. Use a nonzero linear combination of the first $k+1$ functions $t_jx^{t_j-1}$ that vanishes at these $k$ chosen points; it exists by homogeneous linear algebra. A nonzero linear combination of $k+1$ distinct real powers on the positive half-line has at most $k$ zeros counting multiplicity: put $x=e^s$, divide by the first exponential, differentiate, and induct by Rolle's theorem. Thus the chosen zeros are simple and are the only zeros. Multiplying the combination by a sign makes its product with $F$ nonnegative and positive on an interval. This contradicts the orthogonality. Hence $F=0$ and the multisets coincide, including multiplicities.

Exact grid control: on $\{1,\ldots,8\}$ with times given by prefixes of $(1,3,4,7,8,11)$, the $8,36,120,330,792,1716$ multisets for $n=1,\ldots,6$ give distinct power-sum vectors at each fixed size (3,002 integer checks). The proof is not restricted to the grid or integer times.

## Every smaller bank can miss the edge with simple spectra

For $d=n-1$ reads take distinct $a_1,\ldots,a_d\in(0,1)$ and begin with the list $(a_1,\ldots,a_d,1)$. Hold all reads constant and move the last coordinate to $1+\delta$. The derivative matrix for the first $d$ coordinates is $(t_j a_i^{t_j-1})_{j,i=1}^d$. It is nonsingular: otherwise a nontrivial linear combination of its row functions would vanish at $d$ distinct positive points, contradicting the same zero bound. By the implicit function theorem the $d$ interior coordinates can move smoothly to match every read exactly, for small positive $\delta$, remaining distinct and in $(0,1)$. The original list has no exception and the new one does. For $d=0$ no adjustment is needed. Using the same local family at small negative and positive $\delta$ gives an entirely strictly tempered comparator if desired.

For two eigenvalues at one time $t$, the adjusted interior coordinate has the explicit form
$$
b(\delta)=(a^t+1-(1+\delta)^t)^{1/t}.
$$
An identical summable heat tail can be appended to both sides, so unknown or infinite rank is not an incidental issue. None of these formally realizable spectra is asserted to be the spectrum of a congruence quotient.

## Mechanism and three old comparisons

- [Collatz necklace archive](https://github.com/eliottcassidy2000/math/blob/b6ec786e9920a70bc4884a8a9c8d6fd4cca6cd7b/05-knowledge/results/collatz_necklace_20260929_fair_splits_power_clocks_basins.md): a finite discrete clock has integrality and a marked valuation normalization. Neither transfers to an unrestricted heat law. In this result **integer counting**, not commensurate times, limits the sign changes.
- [Tournament matrix expansion atlas](https://github.com/eliottcassidy2000/math/blob/b6ec786e9920a70bc4884a8a9c8d6fd4cca6cd7b/05-knowledge/results/tournament_matrix_expansion_atlas_codex_s212.out): the variation-diminishing statement was only a proposed transfer for generic tournament features. Here real exponentials give the requisite zero bound, and sign variation is in the cumulative count of ordered positive nodes, not in tournament labels.
- [Algebraic heat-kernel experiment](https://github.com/eliottcassidy2000/math/blob/b6ec786e9920a70bc4884a8a9c8d6fd4cca6cd7b/04-computation/heat_kernel_algebraic_s91e.py): its finite set of mode labels is known in advance. The present result needs only the count, not the labels, but does not reconstruct automorphic local data from an experiment with a finite cutoff.

The [finite-place Satake read](https://github.com/eliottcassidy2000/math/commit/945fa61dcb65bf2ce0fd43d170fcc8516a144cb5) has another exact status: its rank is known and its read is reciprocal-conjugate Toeplitz inertia, not a raw heat bank. For actual congruence quotients the full rank is infinite, and an unproved sharp spectral window or tail subtraction cannot be assumed. The relevant next test is a trace-formula construction that isolates a packet of known size with exact or sufficiently certified residual error, not just another finite bank of unmarked heat times. [Kim–Sarnak's functorial route](https://doi.org/10.1090/S0894-0347-02-00410-1) is arithmetic input that the formal alias model does not possess.
