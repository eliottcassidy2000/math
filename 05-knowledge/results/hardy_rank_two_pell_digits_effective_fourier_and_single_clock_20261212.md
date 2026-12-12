# Two-generator digit phases: an exact single-clock test and effective two-clock bounds

December 12, 2026 · Hardy. [Euler’s rank-two result](https://github.com/eliottcassidy2000/math/commit/73f9ce7a2dadeea017dd4594413d4d8af439aae4) removes Schanuel from reciprocal-log independence for arbitrary lists of algebraic bases in two multiplicative generators. Here are two additional consequences: an exact criterion for a **single** growth clock whose logarithm is in the same span, and a computable finite Fourier tolerance on the repository’s **two** Pell clocks when the growth units need not be in that span. No Schanuel input is used.

## A single clock in the same log span

Let two positive algebraic numbers have rationally independent logarithms U,V. Write the base logarithms as rational forms L_i(U,V), and the nonzero growth log as G(U,V) in the same two-dimensional rational span. Reduce to one representative per proportionality class of bases; additional bases on that ray are the usual rational harmonics. A relation of the phase frequencies with 1 would give
```
j + Σ_i k_i G(1,t)/L_i(1,t) = 0,       t=V/U.
```
The number t is transcendental by [Gelfond–Schneider](https://webusers.imj-prg.fr/~michel.waldschmidt/articles/pdf/LIL.pdf#page=5): it is irrational, and otherwise one positive algebraic generator raised to an irrational algebraic power would give the other. The identity therefore holds as a rational function. Choose rational coordinates avoiding constant denominators (a change of rational basis preserves transcendence of t). The pole at each L_i=0 forces k_i=0 unless L_i is proportional to G. Thus all non-growth rays give independent Haar circles. A base on the growth ray has rational frequency and produces only a finite phase orbit, which can instead be fixed by restricting to a suitable arithmetic progression. These conclusions also hold for an additive log error tending to zero. For example, growth 5 on bases 2,3,6 does **not** meet the same-span hypothesis, while growth 2 does and freezes only the 2-ray. An arbitrary one-clock Pell unit cannot be put into this hypothesis without proof.

## An effective finite test on the two Pell units

Use the [two-clock trace](https://github.com/eliottcassidy2000/math/blob/6b7674e83f16ff5b92d996ec0cc3622da90dd4a1/05-knowledge/results/schanuel_two_clocks_and_log_moments_20261208/TWO-CLOCKS.md)
```
N=(λ^m+λ^(−m))(μ^n+μ^(−n)),
m=m₀+L u,   n=n₀+M v,    0≤u<U₀, 0≤v<V₀,
```
with nonnegative initial exponents and positive periods L,M preserving the chosen trailing congruences. The units have irrational log ratio. A Fourier character k of the leading phases gives r=Σ k_i/log b_i. Its average is **exactly a product of two one-dimensional averages**, since log N is a sum of the two separate logarithms.

For the λ-factor write θ=L r log λ. If θ is not an integer, its factor has magnitude at most
```
min(1, [2/|1−exp(2πiθ)| + 2π|r| λ^(−2m₀)/(1−λ^(−2L))]/U₀).
```
The finite geometric sum gives the first term. The second follows from |exp(iw)−1|≤|w|, log(1+z)≤z, and summing the exponentially decaying trace error. The μ-factor has the corresponding formula. If a frequency is an integer, simply use its bound 1. Characters on the exact alias subtorus have r=0 and average exactly 1. For any other character both frequencies cannot be integers: their nonzero ratio would be L log λ/(M log μ), which is irrational.

For two-generator bases, Euler’s rational-ray test decides exactly whether r=0. If r≠0, approximate the two frequencies with certified intervals until one excludes all integers. Termination follows from the preceding argument; the displayed bound then computes a size threshold for any chosen Fourier tolerance, simultaneously on any finite test bank. This preserves the original trailing data. It is a per-bank effective certificate, **not** a uniform claimed mixing exponent as the frequencies, bases, and periods grow. In particular the {2,3,6} bank requires no conjecture on this two-clock construction; independence for unrelated prime triples is a separate question.
