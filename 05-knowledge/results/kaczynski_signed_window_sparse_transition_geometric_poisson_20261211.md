# Sparse signed windows: a geometric/Poisson minimum and a stopped process

Extend [the fixed-bias signed-window law](kaczynski_signed_window_fibers_random_sumset_and_reflection_components_20261211.md). At conductor F+1, include each of 1,...,F−1 in the cumulative support independently with probability p_F, include 0 and all positions beyond F, and exclude F. Let Z_F be the number of legal positive windows smaller than the conductor, and p_F→0. Then:

* If Fp_F→λ∈[0,∞), Z_F converges to min(G,P_λ), with G geometric on {0,1,...} having tail P(G≥k)=2^(−k), and P_λ an independent Poisson(λ).
* If Fp_F→∞, Z_F converges to G. More precisely the reflected legal windows, multiplied by p_F, converge to an independent rate-one Poisson process stopped at an independent Exp(1) time, with no point at that time.

The same counts hold as p_F→1 by reciprocal complementation with 1−p_F in place of p_F. In the critical finite regime the mean tends to 1−e^(−λ/2), and the probability of ordinary windows tends to (1+e^(−λ))/2. Thus the mean-one fixed-bias law requires a genuinely populated fringe; it is not uniform all the way to an almost empty degree/Frobenius block.

## Finite rare regime: the minimum and the upper fringe

When Fp_F is bounded, with probability 1−o(1) no two positive included positions have their sum in the random internal support. Distinct summands cost O(F² p_F³) and a doubled summand costs O(F p_F²), both o(1). Hence, if L is the smallest positive included position, an included N<F is legal iff N+L>F. Indeed if N+L≤F, that sum itself is an absent witness (including the forced hole F); if it exceeds F then so does every subsequent sum. No early window occurs if the internal support is empty.

The included positions divided by F converge to the Poisson process of rate λ on [0,1]. Conditional on its first point t, all subsequent points are independent Poisson; the candidate windows are precisely its points above 1−t. If t≤1/2 their count is Poisson(λt), while if t>1/2 it is 1+Poisson(λ(1−t)), since then the first point itself qualifies. The atom for no internal point is e^(−λ). Thus the probability generating function, for 0≤s≤1, is

    G_λ(s) = [1+(1−s) exp(−λ(1−s/2))]/(2−s).

Indeed integrate the two conditional generating functions against λe^(−λt)dt. Rewriting (1−G_λ(s))/(1−s) as ∫_0^(λ/2) exp(−(2−s)u)du and comparing coefficients gives

    P(Z≥k) = 2^(−k) P(Poisson(λ)≥k),   k≥1.

This is the independent minimum law. Its mean follows by s→1, and its zero probability by s=0. For positive λ, the probability that a continuous limiting endpoint is exactly at the moving threshold 1−t is zero, so the window criterion transfers under point-process convergence.

## Populated rare regime: improve the fringe coupling uniformly in p

In the independent-window model of the preceding note, let A have rare positive digits of probability p, and B have complementary positive digits of probability 1−p, both containing zero. Let L be the first positive point of A. For d<L, a missing sum is exactly a missing B point. Therefore the mean number of missing sums strictly before L is p E(L−1)=1−p. The full expected number of missing sums is exactly one, and L itself is covered. Consequently the chance of any missing sum after L is at most p. Before L the count has the exact generating function

    p Σ_(j≥0) (1−p)^j (1−p+ps)^j = 1/[1+(1−p)(1−s)],

the geometric law of mean 1−p. In the scaled process pL→Exp(1), and the missing positive B positions, independent of L, converge on bounded sets to rate-one Poisson points when multiplied by p. This proves the stopped-process claim in the independent model.

To transfer it to the finite support, couple its two disjoint endpoint blocks through floor((F−1)/2) exactly as before. The previous tail bound can be made uniform as p→0 without a 1/p loss. For a reflected precursor d in the remaining tail, legality of N=F−d forces T(N)=1 and T(d)=0 (from t=0 and t=d). If N=d that is impossible. Otherwise these have probability p(1−p). Exclude all internal witness pairs incident to either of the two forced cells (at most four), then take a matching from the remaining directed shift paths. This supplies at least floor((d−5)/2) further independent pairs, yielding for d≥5

    P(N legal) ≤ p(1−p)[1−p(1−p)]^floor((d−5)/2).

Geometric summation cancels the prefactor. The probability of any tail discrepancy is thus O(exp(−c Fp(1−p))), uniformly for p≤1/2 once Fp→∞. In the infinite missing-sum model the tail has the same bound immediately from its exact geometric one-point law. This gives the claimed crossover without a redundant log(1/p) condition on the size of the finite fringe.

## Archive lenses

* [Marked random erasure clocks](harmonic_erdos50_marked_random_erasure_clocks_20261210.md): retain the *actual* first clock separately from the marked point process.
* [Totient switch log coupling](totient_switch_log_coupling_20261210.md): a coupled error tail preserves a whole process, not only the expected number of switches. Here keep the shared two-end fringe until a uniform tail estimate takes over.
* [Digit rotations and repunits](procgen_repunit_20260924_digits_rotation_repunits.md): distinguish a memoryless law of digit reads from an integer orbit assertion; the present endpoint law is explicitly for random supports.
