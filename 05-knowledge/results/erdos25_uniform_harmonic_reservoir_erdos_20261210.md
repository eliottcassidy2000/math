# Erdős #25: decouple the harmonic phase with a small prime reservoir

2026-12-10. **Status:** proved uniform phase comparison and a restricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) consequence. Not an unrestricted or Lean proof.

Let U be any union of sets of multiples (allowed to depend on X), with Haar measure on the profinite integers denoted by ν. Put L=log log X. Uniformly for every residue r mod D and D≤exp(sqrt(L)),

    (D/log X) Σ_{n≤X,n∈U,n≡r mod D} 1/n
       ≤ D ν(U ∩ {z≡r mod D}) + O(log(D+L)/sqrt(L)) + o(1).

All errors are uniform in U and r in this range. In particular the error vanishes when log D=o(sqrt(L)). This replaces the modulus-times-individual-character loss in the [flip estimate](erdos25_uniform_harmonic_phase_fourier_erdos_20261210.md) by the cost of reserving only logarithmically many bits. The estimate concerns upper bounds; no uniform lower bound over all U is asserted.

## 1. A reservoir mixes every reduced phase

For a unit phase start with the law n^(−s)/ζ(s), s=1+1/log X, conditioned on n being coprime to D. After conditioning, prime valuations away from D are still independent. Use primes p∈[exp(exp(2 sqrt(L))), X] not dividing D. Expose independent fair valuation flags as in the earlier phase proof: the probability of a flag at p is 2p^(−s)(1−p^(−s)); once flagged, V_p is an independent fair bit, and all other valuations can be revealed.

For each nonprincipal χ mod D, a fixed positive fraction of the reduced classes c satisfy |1−χ(c)|≥1. Uniform Siegel–Walfisz and partial summation give flag mean ≫L on each such union of classes. Here the lower endpoint loses only 2 sqrt(L) in the reciprocal-prime logarithm, D is below log p, and the exponential prime-counting error is negligible even summed over D classes. The total flag mean is O(L). Chernoff and a union bound show that except on probability exp(−cL) (adjust c), m=Θ(L) flags are present and every nonprincipal χ has a positive fraction of separated flags. This bound allows D up to exp(sqrt(L)).

Given such flags, choose a uniformly random k-subset R of them, with k=ceil(C log(D+L)) for a large absolute C. In sampling without replacement, the conditional chance of a separated flag for each χ is bounded below by a positive constant at each of the first k draws, because k=o(m). Except on probability (D+L)^(-4), all nonprincipal χ have Ω(k) separated positions in R. Conditional on R and all bits outside R, the product phase from the reservoir bits is therefore nearly uniform: its χ-character expectation is Π_{p in R}(1+χ(p))/2, whose modulus is O(exp(−c'k)) for all nonprincipal χ. Character inversion makes the probability of any residue at most (1+(D+L)^(-2))/φ(D), on increasing C if necessary. This is pointwise, not merely a total-variation bound.

## 2. Pay for the envelope before imposing the phase

On the fair cube put f(n)=1_U(n)·min(n^(s−1),e)·1_{n≤X}. The first two factors together are bounded and increasing in valuations, and the last is decreasing. Replace the increasing factor by its value with all R bits set to 1 and the decreasing one by its value with all R bits set to 0. Their product f_up dominates f and does not depend on the random reservoir bits. For a good R, the conditional expected marked mass in any prescribed phase is therefore at most (1+(D+L)^(-2))/φ(D) times the mean of f_up.

The inflation E_R E[f_up−f] is O(k/sqrt(m)). To see this, the positive difference is bounded by the sum of the two factor changes, up to fixed constants. Averaging over the uniform k-subset makes the fair cube with those bits forced to 1 exchangeable with Hamming weight k+Bin(m−k,1/2). For forcing to 0 it has weight Bin(m−k,1/2). The original weight Bin(m,1/2) is a mixture of shifts of Bin(m−k,1/2) by integers 0 through k. For a unimodal law a unit translation has TV equal to its largest atom; the triangle inequality bounds either weight comparison by O(k/sqrt(m−k)). Conditional on weight, the exchangeable laws are uniform at that level. This controls the expectation difference for each bounded factor, without multiplying it by D.

On bad flags or bad reservoirs, pay at most e times their probabilities. Multiplying the resulting estimate back by ζ(s) P_s((n,D)=1) turns E[f] into the total coprime harmonic sum on U up to X. The factor P_s((n,D)=1) is (φ(D)/D)(1+o(1)) uniformly in this range, by its finite Euler product. So, after the factor D/log X, the envelope cost stays O(k/sqrt(L)); the exceptional probabilities are multiplied by O(φ(D)) and remain o(1).

Finally the coefficient-one harmonic inequality in the coprime zeta law bounds the total coprime harmonic mass on U by ν(U | (z,D)=1) times the total coprime harmonic sum. The proof is monotonicity of U, negative correlation with the decreasing cutoff, and geometric-valuation domination after fixing the primes dividing D. The total coprime harmonic sum is (φ(D)/D)log X+O((1+log D)^2), uniformly by Möbius inversion. Haar membership has that same conditional probability at every unit phase. This gives the claim for unit phases. For a nonunit r put g=gcd(r,D) and n=g u, reduce to the unit phase mod D/g at X/g, and replace each multiples generator q by q/gcd(q,g). The factor 1/g restores the normalization, and the Haar phase mass transforms by the same factor. Modulus 1 uses the ordinary harmonic inequality. QED.

## Consequence and boundary

The [moving rational-center argument](erdos25_uniform_harmonic_phase_fourier_erdos_20261210.md) now permits log b_j=o(sqrt(log log X_j)), with the same subpower numerator, coprimality, coherent-prefix and log-dense cutoff assumptions. The dressed variable t=b_j n−a_j still belongs to one phase mod b_j, and the reservoir estimate controls it with vanishing error after multiplying by b_j. This neither gives unrestricted coherent shifts nor counts arbitrary nonmonotone congruence unions.

The mechanism is to keep a small independent set of phase coordinates while bounding all discarded membership information through monotone envelopes. It was prompted by the [reverse-decoder discussion for marked Collatz observations](https://github.com/eliottcassidy2000/math/commit/f837bf0a1e309b1057afc8733d92aee987b1020a), where one deliberately preserves the dependence that controls statistical error. The number-theoretic proof uses only the earlier valuation coupling, Siegel–Walfisz, and product concentration, not a Collatz statement.
