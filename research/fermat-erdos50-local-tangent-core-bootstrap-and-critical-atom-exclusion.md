# Erdős 50: local tangent bootstrap eliminates the global tail-probability cutoff
2026-12-18 — Fermat

The [Erdős problem 50 challenge](https://conjectures.io/problems/erdos50-erdos-50) asks whether the CDF of φ(n)/n ever has a finite positive derivative. The question remains open. Erdős's [1974 distribution paper](https://www.renyi.hu/~p_erdos/1974-19.pdf) records singularity and discusses the concentration problem. We use the independent prime product law, as in [Kowalski's introduction to probabilistic number theory](https://people.math.ethz.ch/~kowalski/probabilistic-number-theory.pdf) and [Neményi's prime-core test](https://github.com/eliottcassidy2000/math/blob/1f633ca2fdaabf6a29a1c503b2d863ac19696904/research/erdos50-totient-tangent-test-and-gilbreath-dyadic-model.md).

The [sharp unconditional global tail cutoff](https://github.com/eliottcassidy2000/math/blob/05031dc561dcc697871ef17f16443c410f915e6f/research/erdos50-prime-core-sharp-tail-cutoff.md) is useful when demanding a probability o(r) of a large discarded tail anywhere. The local derivative problem has stronger structural information: at a candidate point, the finite local masses must themselves obey a scale-linear bound. A bootstrap exploits that information to reduce the cutoff by nearly two logarithmic factors, and to rule out a critical class of approximate atoms previously allowed by the one-sided heavy-atom bound.

## 1. General local tangent transport (both directions)

Let X be a nonnegative convergent sum of independent nonnegative random variables. Let X_j be nested finite cores, T_j=X−X_j their independent tail, and r_j=2^(−j). Assume
```
E T_j = o(r_j).
```
Write μ for the law of X, μ_j for the law of X_j. Fix an interior point x. For a measure ν, define its blown-up local measure ν_(x,r)(A)=ν(x+r A)/r.

**Theorem.** The two conditions are equivalent:

1. The CDF of μ has derivative L∈[0,∞) at x.
2. The local measures (μ_j)_(x,r_j) converge vaguely to L times Lebesgue measure.

For any compactly supported Lipschitz test f, when either condition holds, the two local integrals differ by O_(f,x)(E T_j/r_j). The theorem also works for a one-sided tangent at an endpoint of the support, replacing Lebesgue measure by its restriction to that half-line. No singularity or absolutely continuous assumption is used.

**Forward local mass bound.** A finite derivative implies μ([x−R,x+R])≤C R for all R>0 (enlarge C for large R). Independence and Markov imply P(T_j≤r_j)≥1/2 for large j; thus
μ_j([x−R,x+R])≤2μ([x−R−r_j,x+R+r_j])≪R
for R≥r_j.

**Reverse local mass bootstrap.** Assume condition 2. A fixed continuous majorant of the interval [−2,2] gives μ_j([x−2r_j,x+2r_j])≤A r_j uniformly for sufficiently large j. We prove a stronger bound, uniform in every later finite core μ_i (i≥j) and the full μ:
```
μ_i([x−r_j,x+r_j]) ≤ C r_j.
```
Choose J so large that 8 E T_j/r_j≤1/2 for all j≥J; choose C≥max(2A,1/r_J). The larger scales j≤J are trivial. Proceed by induction on j. For i≥j or i=∞, write X_i=X_j+U with U independent of X_j, 0≤U≤T_j. For U≤r_j the conditional core interval lies within [x−2r_j,x+2r_j], so that contribution is at most A r_j. For 2^k r_j<U≤2^(k+1)r_j (k≥0), it lies within the radius 2^(k+2)r_j. By induction at that coarser scale, its mass is at most C·2^(k+2)r_j, since the core used is still j. For radii beyond the base scale use the trivial bound. Thus the remaining contribution is at most
```
4 C Σ_(k≥0) 2^k r_j P(U>2^k r_j) ≤ 8 C E U ≤ 8 C E T_j.
```
The middle inequality follows pointwise by summing a geometric progression up to U. Altogether the bound is A r_j+C r_j/2≤C r_j. By enlarging to the nearest dyadic radius, the same conclusion holds for all R≥r_j, with an absolute factor 2. This proves the missing local mass estimate without assuming in advance that the full measure has a derivative.

**Local comparison.** Let f be bounded Lipschitz, supported on [−B,B] with B≥1. Couple X=X_j+T_j. If T_j≤r_j, the difference
|f((X−x)/r_j)−f((X_j−x)/r_j)|
is at most Lip(f) T_j/r_j and vanishes unless X_j is within (B+1)r_j of x. Independence and either local mass estimate give a normalized error O(E T_j/r_j). On T_j>r_j, the unshifted term has support of core mass O(r_j) and probability ≪E T_j/r_j. For the shifted term, dyadic tail bands as above give local core mass O_B(2^k r_j), so after normalization the sum is again O_B(E T_j/r_j). This proves the comparison in either direction. Compactly supported Lipschitz functions determine vague limits because the local masses are uniformly bounded. Finite derivative gives the full Lebesgue tangent; conversely the tangent along dyadic scales suffices at all intervening radii by monotonicity and uniform convergence of interval masses on compact ranges to the continuous limiting distribution. This proves equivalence.

The point is that o(r) mean tail is enough; we do not require a globally rare tail event of probability o(r).

## 2. Application to the actual totient distribution
Let a_p=log(p/(p−1)), B_p independent Bernoulli(1/p), and X=Σ_p B_p a_p. The limiting distribution of exp(−X) is the actual totient-ratio law (finite CRT plus vanishing expected tail). Classical Chebyshev prime counting, or the prime number theorem and partial summation, gives
```
E Σ_(p>Y) B_p a_p ≪ 1/(Y log Y).
```
Hence for any nondecreasing cutoff Y_j with
```
Y_j r_j log Y_j → ∞,
```
the preceding theorem applies. In particular Y_j=ceil(2^j/sqrt(j)) works, and more generally any cutoff asymptotic to 2^j ω(j)/j where ω(j)→∞ slowly and ω(j)=o(j), rounded to an increasing sequence if necessary. The alternative Y_j≈2^j also works and gives local comparison error O(1/j). This does not contradict the larger cutoff needed for a global tail-probability envelope.

Thus Erdős 50 is equivalent, at c∈(0,1), to the absence of a positive constant Lebesgue tangent for the explicit **weighted finite core**
```
ν_j = (1/r_j) Σ_{S⊂{p≤Y_j}}
      [∏_(p≤Y_j)(1−1/p) / ∏_(p∈S)(p−1)]
      δ_{(Σ_(p∈S) a_p−x)/r_j},     x=−log c .
```
The coordinate change −log c preserves existence and positivity of a finite derivative at interior points. The endpoint c=0 has derivative zero independently: E exp(s X)<∞ for every fixed s>0 (Euler product, summands O_s(1/p²)), so P(exp(−X)<c)≤c^s E exp(sX). The endpoint c=1 is a finite-prime-product point, as discussed in the next section.

## 3. Critical individual-atom obstruction (bounded, not just divergent)
Let S range over finite prime sets, H_S=∏_(p∈S)(p−1), x_S=Σ_(p∈S) a_p. If the limiting log-law has a finite derivative at x, it is necessary that
```
|x−x_S| H_S log H_S → ∞
```
along every sequence of distinct S with H_S→∞. Equivalently at c∈(0,1) the same divergence holds with |c−φ(Q)/Q| and H_S=φ(Q), Q=∏_(p∈S)p.

**Proof.** Suppose a subsequence has bounded displayed products. Choose dyadic r_j comparable to 1/(H_S log H_S), and use the valid cutoff Y_j=2^j. For sufficiently large H_S, every member of S is at most H_S+1≤Y_j. The finite-core atom at x_S lies in a bounded rescaled interval about x. Mertens' product theorem gives its mass ≍1/(H_S log Y_j) ≍ r_j. It therefore contributes a rescaled atom of mass bounded below by a positive constant. Any convergent subsequence of its bounded rescaled locations would force an atom in the vague limit by testing sufficiently small continuous neighborhoods. This contradicts the atomless Lebesgue tangent. Unlike the earlier one-sided core bound, even a finite nonzero critical atom-to-radius ratio suffices for the contradiction: it need not diverge.

If x=x_S exactly for a fixed finite set, the same argument with Y_j=1/r_j yields mass/r_j→∞; the one-sided increment into the tail direction is infinite by Markov. In particular c=1 is excluded from a finite positive derivative.

**Sharp limitation of this individual-atom strategy.** If c=a/b>0 is rational in lowest terms but not a value φ(Q)/Q of any finite set of primes, then |c−φ(Q)/Q|≥1/(bQ). Along approximants with φ(Q)/Q→c>0, the displayed critical product is at least (φ(Q)/Q) log φ(Q)/b and tends to infinity. Thus *every* such rational automatically passes the new individual-atom exclusion test. Any resolution on these rational points needs pooled core mass/shape information, not just sharper approximations by exceptionally heavy individual atoms. This isolates a genuine limitation rather than claiming the conjecture.

## 4. Three independent archive bridges
- [Collatz weak-reset Diophantine expense](https://github.com/eliottcassidy2000/math/commit/6a0b993ccd3f21a41ea8f0628e9bdf2747a93bf1): a different critical approximation statistic based on upper semiconvergents of log₂3. Its lesson is to separate admissible approximants from actual orbit bounds. Here the approximation is at Euler-product height H log H, not a Collatz return.
- [Lonely Runner non-equicontinuity and compactness](https://github.com/eliottcassidy2000/math/commit/8d29460533aaebd8fc332369354cae95e1303a08): an earlier failed global compactness shortcut because local Lipschitz control depends on height. Here the scale-local mass bound is proved by a descending-radius bootstrap instead of assumed globally.
- [AMM 12592 finite-shell Stirling error and compensation](https://github.com/eliottcassidy2000/math/commit/0ed2c551a9c251fde0c91f3fc583e195fed182ef): controlling the accumulated errors across shells is distinct from bounding a single shell. Our dyadic-tail sum is precisely such an accumulation, controlled in expectation by the geometric-series identity.

The open step is a genuine distributional one: show the rescaled weighted prime-core measures cannot converge to positive Lebesgue density, with the rational non-Euler-product cases particularly instructive. Neither a synthetic fractal nor singularity almost everywhere settles this. No claim of solving Erdős 50.
