# Erdős #25: a relative hard-cutoff phase bound

2026-12-10. **Status: proved** phase inequality and restricted block consequence for [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25). No general solution or Lean claim.

Let U be any union of multiples sets, even one that varies with X. Let r be a unit modulo D, let w be the Haar probability of U conditional on being a unit modulo D, and write L=log log X, h=log(2/w), K=log(D+L). Haar membership in U depends only on prime valuations, so w equals the Haar probability conditional on the particular phase r. There are absolute constants c,C>0 such that for X sufficiently large, D≤exp(sqrt(L)), and w>0,

    (D/log X) Σ_{n≤X, n∈U, n≡r mod D} 1/n
        ≤ (1+o(1)) w exp(C[K sqrt(h/L)+K²/L]) + exp(−cL).

The o(1) is uniform in U,D,r. Thus if K²h=o(L), the coefficient is 1+o(1) relative to w, and if K²h=O(L), the left side is O(w). In both consequences the exponential error is o(w), since K tends to infinity. If w=0 then U is empty. A nonunit phase reduces by g=gcd(r,D), X→X/g, D→D/g, r→r/g, and each multiples generator q→q/gcd(q,g); use the corresponding reduced parameters and conditional Haar mass. In particular this gives the same limiting coefficient under log(D+L)² log(2/w)=o(L) with w the conditional Haar mass of the original phase.

## 1. Keep the product of the selected primes small

Work with the zeta law n^(−s)/ζ(s), s=1+1/log X, conditioned on (n,D)=1. In the [prime reservoir argument](erdos25_uniform_harmonic_reservoir_erdos_20261210.md), restrict the flagged primes further to

    exp(exp(2 sqrt(L))) ≤ p ≤ exp(log X / L²),   p ∤ D.

The upper endpoint removes only 2 log L from the reciprocal-prime logarithm relative to X. The Siegel–Walfisz, fair valuation flag, and concentration estimates of that argument still hold: except for conditional probability exp(−c₀L), one has m≍L fair bits, and every nonprincipal character has a positive fraction of flags with |1−χ(p)|≥1. Fix the flags, all other valuations, and a uniform k-subset R of the m flags, where k=ceil(C₀ log(D+L)). Call R good when each nonprincipal character has a fixed positive fraction of its selected flags separated in this sense. At least 1−(D+L)^(−4) of the subsets are good for a sufficiently large absolute C₀. Conditional on any particular good R and the bits outside it, the product of the R bits sends any given phase to probability at most (1+(D+L)^(−2))/φ(D), by the character product and inversion. For D=1 there is no phase restriction and the claim follows directly from the harmonic inequality below.

The probability of bad subsets is not charged as an error term on U. For good flags, choose R *conditioned on being good*, a distribution independent of the valuation bits. The cost is only the reciprocal of the good-subset fraction in bounding the expectation of a nonnegative envelope.

## 2. Force upward and enlarge the cutoff once

Let F_T(n)=1_U(n) n^(s−1) 1_{n≤T}. Set X'=X^(1+k/L²). For each R write n_R^+ for n with all R valuation bits set to 1. Whenever n≤X, monotonicity of U gives 1_U(n)≤1_U(n_R^+), and n≤n_R^+≤X' by the prime cap. Therefore F_X(n)≤F_X'(n_R^+) for all n, including n>X where the left side vanishes. The right side is independent of the random bits in R. This is where the hard cutoff is handled; it is unnecessary to drop it or to bound a thin boundary layer separately.

On good flags, apply phase mixing to this envelope with a good R, average, then bound the average over good subsets by the unrestricted average divided by their fraction. The resulting factor is (1+o(1))/φ(D) times the uniform-k-subset forced average of F_X'. Bad flags contribute at most e exp(−c₀L) before normalization.

## 3. A relative charge after forcing

On m fair bits let S count the ones. The density of the law that forces a uniform k-subset to 1 relative to the original fair cube is

    R_m(S)=2^k(S)_k/(m)_k ≤ exp(k(2S−m)/m).

The ratio formula follows by counting the k-subsets of the S ones, and the inequality uses (S−i)/(m−i)≤S/m. The fair-binomial moment generating function gives (E[R_m^p])^(1/p)≤exp(p k²/(2m)), for p≥2. Apply Hölder to the nonnegative variable F_X', bounded by e², and write u=E[F_X' | flags and other valuations]. The forced conditional mean is at most

    (e²)^(1/p) u^(1−1/p) exp(p k²/(2m)).

On good flags m≳L, average this inequality and use concavity of the power of u (extending by zero on bad flags). For the unforced mean μ=E[F_X'] we have μ≤(1+o(1))w: indeed the coprime harmonic inequality gives

    Σ_{n≤T, (n,D)=1, n∈U} 1/n ≤ w Σ_{n≤T, (n,D)=1} 1/n.

For completeness, under the coprime zeta law at any exponent σ>1, the increasing multiples indicator and the decreasing cutoff indicator are negatively correlated by product association; geometric valuations are stochastically dominated by their Haar versions. Divide by the cutoff probability and let σ↓1 in the finite sums. At T=X', Möbius inversion bounds the unrestricted coprime harmonic sum by (φ(D)/D)log X'+O((1+log D)²). The normalizer at s is ζ(s)∏_{p|D}(1−p^(−s))=(1+o(1))(φ(D)/D)log X uniformly, and log X'/log X=1+k/L². These prove the bound for μ without a soft-cutoff factor.

Choose p=max(2,sqrt(Lh)/k). The cost divided by w is at most (1+o(1))exp(O(k sqrt(h/L)+k²/L)). Finally undo the zeta normalization on the marked expectation: the good term cancels φ(D), while the bad-flag term is multiplied by O(φ(D))≤exp(O(sqrt(L))) and remains exponentially small in L. For nonunits the change n=g u divides the harmonic sum by g and changes log X to log(X/g)=(1+o(1))log X in the stated range. This proves the comparison.

## Block consequence and boundary

In the [growing rational-block theorem](erdos25_relative_soft_phase_bound_erdos_20261210.md), keep the private coprimality, core and shift hypotheses and the same definition of first activation m_B. The denominator condition can now be replaced by

    [log(b_B+log log m_B)]² log(2/w_B) = O(log log m_B).

For X≥m_B apply the phase estimate at Y=(1+θ)b_B X. The ratio log(b_B+L)²/L decreases for L sufficiently large (differentiate), so the same boundedness condition holds there. Coprimality of every private generator to b_B makes the reduced conditional Haar mass w_B for every phase. The existing weight change and stopping cut therefore still give O(w_B log X/d_B) for the whole-block cost. For example phases with b_B polynomial in L_B=log log m_B and w_B≥exp(−L_B^0.9) now satisfy even the vanishing-relative-error condition at the phase step. The unrestricted conjecture is still open; arbitrary shifted congruence unions need not be monotone after one change of variable.

The algebraic inspiration is to retain the data that would otherwise be lost in reduction: the recent [dyadic two-chart lift calculation](https://github.com/eliottcassidy2000/math/commit/92ad97a91f6daef13ee05511281e4a33bd8f8a17) keeps a difference before reduction, while the historical [signed Collatz reservoir](https://github.com/eliottcassidy2000/math/commit/f32f4841b115a394339ec0f76781c24b2c9730f7) lets independent switches vary inside an exact size envelope. Here the switch is a prime valuation bit and the retained envelope is X'. Neither source is a mathematical dependency. The forced-cube rare-event bound is the Hölder comparison suggested by Parmenides; the changes are conditioning away bad reservoirs and preserving the hard cutoff at relative cost o(1). The dependence on rarity cannot simply be dropped from the cube step: the monotone event that all m bits equal 1 has its mass multiplied by exactly 2^k after forcing.
