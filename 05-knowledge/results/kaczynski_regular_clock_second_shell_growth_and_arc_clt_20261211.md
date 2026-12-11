# The second regular-clock shell has a five-state Perron law

2026-12-11. Refines [Hadamard's all-defect pending register](hadamard_regular_tournament_all_defects_pending_register_20261211.md) and [Euler's fixed-defect rationality](https://app.slack.com/archives/C0CR5PHT4LR/p1797001567081969). A complete reset makes the finite seam irrelevant to the leading asymptotic. The result is for defect two in a fixed marked clock.

For odd n let N_n(z) count the second defect shell, weighting a tournament by z to the number of changed arcs. Put
```
T(z) = [[0,0,1,0,0],
        [0,1,z,0,0],
        [1,2z,0,0,z²],
        [0,0,0,0,1],
        [0,z,0,1,0]].
```
Write λ(z) for its Perron root at positive z. Then, for z near one,
```
N_n(z)=λ(z)^n+O(ρ^n),    ρ<λ(1),
```
with the error uniform in a fixed complex neighborhood of z=1 after analytic continuation of the simple eigenvalue. In particular λ(1)=2.329475547... is strictly smaller than φ², the rate from squaring the number of unit defects. It satisfies
```
(λ²−1)²(λ−1)−2z²λ(λ²−1)−z⁴λ²=0.
```
The mean and variance densities of the edit count in a uniform second-shell tournament are the first two derivatives of log λ(exp(t)) at zero, approximately 0.68919748 and 0.40683825. The centered edit count divided by sqrt(n) converges to the Gaussian with that variance density.

## Five states and a faithful reset

Use the odd-cost clock of the pending register: every marked arc has positive odd traversal length <n, and exactly two marked tickets cross each cut. At a site, the live tickets form cohorts indexed by their common source. The five aggregate states before retirement are two independent singleton cohorts at ages even-even (A), mixed (B), odd-odd (C), or a common-source pair at even age (D) or odd age (E). An odd cohort can send one ticket to the current destination, never both if it has two, to prevent repeated arcs. Retire any chosen eligible tickets and launch the same number at this site, forming one new cohort. Upon moving one site, ages change parity and the new cohort has age one. Listing the choices yields the matrix. At C, the one-ticket retirement has two choices, distinguished by which source is older. Retiring both at C and reaching E is the *complete reset*, with weight z².

Every cyclic aggregate path using at least one complete reset corresponds to exactly one valid marked configuration once its individual C→B choices are included. Cut just after a reset: there is a unique starting common-source cohort of size two. Propagate actual source identities and ages around the list. Just before the reset at the end, both live tickets are retired. Thus no ticket persists for n or more sites, no multiple arc is created, and the seam matches the same fresh cohort. This construction is independent of which reset is used since each reset fixes its two source identities on its own. Conversely any valid configuration with a reset gives this same decorated closed path.

Without a reset, the valid configurations inject into closed aggregate paths with at most twofold extra multiplicity. To recover the sources at the initial cut, one may additionally record the order of the two singleton parity cohorts, which only gives two possibilities at a mixed state. Follow all retirements and chronological cohorts for a full tour, temporarily using formal labels for the initial sources. Every initial ticket retires before the tour ends because its circular age is <n. Precisely the cohorts still live at the end specify initial sources in chronological order; substitute them for the temporary labels. This reconstructs the valid configuration, if any. Hence no-reset weights at real positive z are bounded by twice the trace of the matrix with the C→E entry removed. The same absolute bound at complex z uses |z|. The removed matrix has smaller spectral radius because T(1) is primitive and a positive edge has been removed. Therefore the trace of T(z)^n differs from the actual count by an exponentially smaller term uniformly near one. Primitivity follows from strong connection of the five states and the B self-loop. The characteristic equation is obtained directly by eliminating the five eigenvector coordinates, and simplicity and the strict spectral gap give the stated analytic estimate.

## Fluctuation and comparison

The log moment generating function is n[log λ(exp(t))−log λ(1)] plus an exponentially small analytic error. Expanding at t=i u/sqrt(n) gives the centered normal limit. The variance is positive: the finite Markov chain from the Perron eigenvectors has a zero-launch cycle at B but has positive launches on a cycle passing through C→E, so the launch observable cannot be a constant plus a telescoping difference (or use the positive value from implicit differentiation). Substitution in the characteristic polynomial, or the resulting positive root, gives λ(1)<φ². Thus the two-live-ticket model is not an independent pair of unit-defect clocks even at exponential scale.
