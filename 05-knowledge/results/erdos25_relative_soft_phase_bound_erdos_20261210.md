# Erdős #25: relative soft phase comparison and unbounded rational blocks

2026-12-10. **Status:** proved restricted logarithmic approximation. Not a solution to [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25), an ordinary-density theorem, or a Lean claim.

## A relative phase bound for not-too-rare multiples unions

Let U be any union of sets of multiples, with Haar mass w>0, and assume each generating modulus is coprime to D. For Y large put L=log log Y. There is an absolute η>0 such that, whenever D² log(2/w)≤η L, every residue r satisfies

    Σ_{n≤Y, n∈U, n≡r mod D} 1/n ≪ (w/D) log Y.

Unlike the [absolute hard-cutoff phase bound](erdos25_uniform_harmonic_phase_fourier_erdos_20261210.md), this comparison is relative to the mass of a possibly small block. It does not retain leading constant one.

### Rare-event flip bound without a hard cutoff

Use s=1+1/log Y and prime valuations under n^(−s)/ζ(s). For a nonprincipal χ and D≤sqrt(L), expose fair bits at primes with |1−χ(p)|≥1 as in the linked phase proof. Their number m is a sum of independent flags, with mean ≫L uniformly by Siegel–Walfisz. The probability of m<cL is at most exp(−c' L) for constants c,c'>0 (the elementary exponential Markov bound for independent indicators).

Condition on the flags and all other valuations, and let f be the indicator of U on the fair cube, with conditional mean u. It is nondecreasing. With the notation G,Q,Q₀ from the flip proof, its total influence sum is `2 E[f Σ_i(2x_i−1)]`, and the error in replacing Q by Q₀ is at most `E[f |Im Q|]`. Each centered sum here is a sum of m independent bounded signed terms. For any such sum Z, the bound E exp(λ Z)≤exp(O(mλ²)) and Jensen under the conditional event f=1 give

    E[f |Z|] ≪ u sqrt(m log(2/u)),

by applying the exponential bound also to −Z and optimizing λ. Since Q₀≥m/2, the conditional character expectation is O(u sqrt(log(2/u)/m)). The outside character is a factor of modulus at most one. On m≥cL average this estimate. The function x sqrt(log(2/x)), extended by zero at 0, is increasing and concave on [0,1]. The mean of u is at most w by geometric-exponent domination. The exceptional flag set contributes at most exp(−c'L). Therefore

    |E_s[1_U χ(N)]| ≪ w sqrt(log(2/w)/L) + exp(−c' L).

For a unit residue, orthogonality and the principal term now give P_s(U,N≡r) ≪ w/D under the stated hypothesis, choosing η small relative to c'. Indeed coprimality of the generators makes U independent of the valuations at primes dividing D; the principal coprime factor Π_{p|D}(1−p^(−s)) differs from φ(D)/D by a relative factor at most exp(O(log D/log Y)). The nonprincipal average contributes at most the displayed character bound, which is O(w/D). For n≤Y pass from n^(−s) to 1/n at factor ≤e and use ζ(s)≤1+log Y.

For a nonunit phase write n=g u, g=gcd(r,D), and use modulus D/g and cutoff Y/g. Since every generator is coprime to g, U remains the same in u. The hypothesis still holds with a harmless relaxation of the constant η (start with half the permissible constant), since D is at most sqrt(L). The factor 1/g restores w/D. Modulus 1 follows directly from the coefficient-one harmonic bound. QED.

## Application to rational blocks with growing denominators

Use the setup of the [rational-phase block theorem](erdos25_rational_phase_blocks_erdos_20261210.md): core modulus d_B, all private q_i coprime to its denominator b_B, shift numerator a_B, and existing laminar/carrier and cross-block coprimality hypotheses. Let m_B=d_B min_i q_i be first possible activation and w_B the private multiples Haar mass. Suppose that for some fixed θ<1,

    |a_B| ≤ θ b_B m_B,
    b_B² log(2/w_B) ≤ η log log m_B

for all sufficiently large m_B. Then the survivor has the same logarithmic approximation and conditional CRT product as in the bounded-denominator theorem. In particular denominators may tend to infinity.

At any active hit with n≤X put t=(b_B n−a_B)/d_B>0. We have 1/n≤(1+θ)b_B/(d_B t), t≡−a_B d_B^(-1) mod b_B, and t≤(1+θ)b_B X/d_B. Apply the relative phase estimate at the slightly enlarged Y=(1+θ)b_B X. Activation ensures X≥m_B, so the denominator/rarity inequality holds there, and log Y≪log X. The factor b_B cancels: the entire block costs O((w_B/d_B) log X). There are only finitely many blocks with bounded m_B (the full moduli are distinct); handle them with fixed-block approximation. The same rational-phase activation expansion gives fixed-block approximation for every other block, and the laminar stopping cut then goes through with the new uniform whole-block bound.

This extends the bounded-denominator small-relative-shift observation by using a relative, not absolute, phase error. The sampling discussion for [marked Collatz histograms](https://github.com/eliottcassidy2000/math/commit/f837bf0a1e309b1057afc8733d92aee987b1020a) motivated distinguishing uniform absolute accuracy from the cost of detecting a rare event. No Collatz theorem is a dependency. An unrestricted hard cutoff may create a thin nonmonotone slice and does not have the same rare-event influence estimate. Extremely small w_B or larger b_B are not covered by the application.
