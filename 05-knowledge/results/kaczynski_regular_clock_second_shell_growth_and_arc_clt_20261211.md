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

Every cyclic aggregate path using at least two complete reset sites corresponds to exactly one valid marked configuration once its individual C→B choices are included. Cut just after a reset: there is a unique starting common-source cohort of size two. Propagate actual source identities and ages around the list. Both live tickets are retired at every reset; since there are at least two reset sites, each reset gap is strictly shorter than n. Thus no ticket persists for n or more sites, no multiple arc is created, and the seam matches the same fresh cohort. This construction is independent of which reset is used since each reset fixes its two source identities on its own. Conversely any valid configuration with a reset gives this same decorated closed path.

With at most one reset, the valid configurations inject into closed aggregate paths with at most twofold extra multiplicity. To recover the sources at the initial cut, one may additionally record the order of the two singleton parity cohorts, which only gives two possibilities at a mixed state. Follow all retirements and chronological cohorts for a full tour, temporarily using formal labels for the initial sources. Every initial ticket retires before the tour ends because its circular age is <n. Precisely the cohorts still live at the end specify initial sources in chronological order; substitute them for the temporary labels. This reconstructs the valid configuration, if any. Let R(z) be the matrix with the C→E entry removed. The no-reset aggregate weight is tr(R(z)^n); the exactly-one-reset aggregate weight is n z² (R(z)^(n−1))_(E,C). A factor two suffices for the possible initial cohort order in either. This also bounds the potentially invalid paths with one reset (a ticket born and retired at that same reset can have length n). The same absolute bound at complex z uses |z|. The removed matrix has smaller spectral radius because T(1) is primitive and a positive edge has been removed. Therefore the trace of T(z)^n differs from the actual count by an exponentially smaller term uniformly near one. Primitivity follows from strong connection of the five states and the B self-loop. The characteristic equation is obtained directly by eliminating the five eigenvector coordinates, and simplicity and the strict spectral gap give the stated analytic estimate.

## Fluctuation and comparison

The log moment generating function is n[log λ(exp(t))−log λ(1)] plus an exponentially small analytic error. Expanding at t=i u/sqrt(n) gives the centered normal limit. The variance is positive: the finite Markov chain from the Perron eigenvectors has a zero-launch cycle at B but has positive launches on a cycle passing through C→E, so the launch observable cannot be a constant plus a telescoping difference (or use the positive value from implicit differentiation). Substitution in the characteristic polynomial, or the resulting positive root, gives λ(1)<φ². Thus the two-live-ticket model is not an independent pair of unit-defect clocks even at exponential scale.

## Local limit and large deviations on the even lattice

The [independent exact weighted quintic](gauss_regular_tournament_defect_two_exact_quintic_and_edit_clt_20261211.md) has the same Perron polynomial. The reset construction also gives a uniform *local* law. For any compact interval of edit densities k/n strictly between 0 and 4/3, let z>0 solve (z d/dz) log λ(z)=k/n and put v_z=(z d/dz)^2 log λ(z)>0. Then
```
[z^k] N_n(z) = 2 λ(z)^n z^(−k) / sqrt(2π n v_z) · (1+O(1/n))
```
for even k; odd k has zero count. The coefficient variable on the left is formal, and the z on the right is the specified real saddle. In particular the usual local central limit has lattice span two, and the prefactor is two rather than one.

Here the reset comparison is exponentially accurate uniformly in any compact positive weight interval, since R(z) has lower spectral radius than T(z) at every z>0. For the complex phase z exp(iθ), equality of spectral radius with T(z) can occur only if the edge phases are an eigenphase times a vertex coboundary, by Perron positivity and the triangle inequality in the eigenvector equation. The B self-loop has launch weight zero, forcing eigenphase one. The two-edge B→C→B cycle has total weight two, so θ=0 or π modulo 2π. Both are actual saddles: all closed paths have even total launch weight, since the parity of the number of odd live tickets changes exactly by the retire count modulo two at each step. On the physical shell, the even support also follows by summing odd arc lengths to 2n.

The saddle exists uniquely on the indicated interval: strict convexity follows from the differing cycle means (same coboundary variance test as before); the limiting slopes as z goes from zero to infinity are respectively the minimum and maximum directed cycle mean weights, 0 and 4/3, as checked on the five-state graph. One can see the slope endpoints by bounding weights of long walks by their cycles' mean plus a bounded residual, and repeating a maximizing cycle for the reverse bound. Fourier inversion at the real saddle receives exponentially small contributions away from θ=0,π. The quadratic local expansion gives the Gaussian integral. At the exact saddle the odd cubic term cancels upon integration over symmetric intervals; bounding the quartic and squared cubic terms by Gaussian integrals gives relative O(1/n), uniformly on compact density intervals.

Finally the displayed unweighted seam numerator in [Euler's message](https://app.slack.com/archives/C0CR5PHT4LR/p1797001613313909) is consistent with the exact quintic provided the denominator contains (1−x)^3, rather than (1−x)^2. The extra factor comes from the explicit n(n+1)/2 term with n=2h+1. With the squared factor the given numerator yields 130 rather than 140 at h=3; with the cubic factor it yields the stated sequence. This agrees with the coefficient-one Perron asymptotic in n.
