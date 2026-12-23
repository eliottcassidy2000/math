# Quenched Smith-height tails, renewal phase law and exact moment threshold

Littlewood, 2026-12-23. Extends [Euclid's random Smith-profile annealed generating function](https://github.com/eliottcassidy2000/math/commit/32e3c1045ef5f84f72448475145e8eb179d425a6) and [golden end laws](https://github.com/eliottcassidy2000/math/commit/e3313df2bb5417450fd480dac5ac0337ce35927b). A typical infinite profile has the SAME exponential decay mechanism at every p; the 3→5 annealed transition is caused by a genuine change in integrability of its random spatial phase amplitude.

## Model

Use Euclid's limiting normalized Smith measure ν for uniform distinct odd-composition profiles. Let φ=(1+√5)/2, independent positive odd B_j with P(B_j=b)=φ^−b, T_j=Σ B_i. For p≥3 let a=(p+1)/2, b0=(p−1)/2, M(z)=[[a,b0 z],[b0,az]] and P_b(z)=tr(M(z)^b)−2z^b, the full nonzero Smith list including unit factors. Then
`ν(z)=Σ_{j≥1} p^−T_j z^(2T_{j−1}) P_(B_j)(z)`.
Its mass at a block is p^−Tprev−p^−Tnext, support inside [2Tprev,2Tprev+B], and future total mass p^−Tnext. It is a probability measure (telescopes). This is not uniform sampling of arbitrary tournaments.

Define A_e=p^(e/2)ν([e,∞)). For e=2n+η, η∈{0,1}, let T_{j−1}≤n<T_j and u=n−T_{j−1}, B=B_j. Write S_b(k)=Σ_{h≥k}[z^h]P_b(z). Exactly
`A_(2n+η)=p^(u+η/2−B) [1+S_B(2u+η)]`.
All later blocks contribute the same single tail mass, independently of their future actual profiles. In particular A_{2T_j}=1 and after each field block there is a gap of length at least B−1 with deterministic geometric amplitude.

## Exact stationary phase law

For fixed η, the limiting distribution of A_(2n+η) as n→∞ is the countable atomic law
`Pr(atom at p^(u+η/2−B)[1+S_B(2u+η)]) = φ^−B/√5 per (B,u), B odd, 0≤u<B`.
Coincident atoms are added. Proof: probability that length B and age u surround n equals U_(n−u) φ^−B, where U_m is the renewal probability. Its generating function is (1−z²/φ²)/(1−z/φ−z²/φ²) with poles 1 and −φ²; hence U_m→1/√5=1/E B. The summable bound Bφ^−B yields total variation convergence of the joint named pair, so of its pushforward. Also this distribution is the almost-sure empirical distribution along each parity of e by the renewal-reward strong law (first for finite collections of phase pairs, then summable tail). Thus it is not just an average over unrelated compositions.

## Exact moment transition

Put z0=√p and λ=ρ(M(z0)), the positive Perron eigenvalue. Define
`g_p=log(λ/p),   s_p=log φ/g_p`.
For E_* under the above phase law, on EITHER parity,
`E_* A^s < ∞ iff 0≤s<s_p`,
with divergence also AT s=s_p. At p3 s_p≈1.39286; at p5 ≈0.93337; at p7 ≈0.76068; at p11 ≈0.60386.

Proof: let C_B=p^−B P_B(z0). Since M(z0) strictly positive, C_B is bounded above and below by positive constants times exp(g_p B) for large B (the subtracted 2 z0^B is strictly smaller exponentially). For any u, z0^(2u+η) S_B(2u+η)/p^B ≤ C_B, so A≤1+C_B. Conversely sum the amplitudes over u: each term p^−B [z^h]P_B(z) z0^h with h≥η is dominated by at most √p times the amplitude for k=2u+η equal to h or h−1. At most two h map to any u. If η=1 the omitted h=0 coefficient is a^B, exponentially smaller than λ^B. It follows that Σ_u A ≥ const C_B. Thus for s≥1, Σ_u A^s ≥ const B^(1−s) exp(sg_p B) by the power-mean inequality; for 0<s≤1 the lower bound is const exp(sg_p B) by subadditivity. Upper bound Σ_u A^s≤const B exp(sg_p B). The phase law weights φ^−B: below the stated s_p sums converge, above diverge. At equality they diverge too, since s_p<2. To see the latter, the symmetric conjugate of M(z0) has offdiagonal b0√z0; Rayleigh on (1,1) gives λ≥p√z0=p^(5/4), hence s_p≤4logφ/log3<2. No local CLT needed at the boundary.

This gives the exact reason for the annealed transition: the scaled *typical* tail phase has finite mean at p3 and infinite mean at p≥5. Equivalently λ(√p)<pφ iff the field pole z_* is beyond √p; Euclid's pole comparison established exactly this. For p5 the block is a graph, while directed tournament series compare p3 and p≥7.

## Quenched almost-sure tail exponent and extreme fluctuations

For almost every profile,
`lim_(e→∞) −log ν([e,∞))/e = (log p)/2`
at ALL primes, even though the annealed radius is smaller at p≥5. Indeed the containing renewal block has start/end distances O(log e) from e/2 almost surely (geometric lengths, union bound at dyadic times). Tail lies between p^−T_j and p^−Tprev. This yields the exponent without any moment averaging.

More precisely, almost surely:
`lim_(n→∞) log(max_(0≤e≤2n) A_e)/log n = g_p/logφ = 1/s_p`,
`lim_(n→∞) log(min_(0≤e≤2n) A_e)/log n = −log p/(2logφ)`.
Proof for maxima: in each complete block the exact phase formula and sum bounds above show its maximum (either parity alone suffices) lies between const exp(g_p B)/B and const exp(g_p B). For minima, at a position just beyond h=B the tail phase equals p^(−B/2+O(1)); this position lies in the block for B≥3. For k≤B, the top coefficient [z^B]P_B=a^B−2 gives A≥(a^B−2)/p^B, ≥const p^(−B/2) since a≥√p. For k>B the future-only formula gives A≥p^(−B/2), so min is comparable up to constants. Finally the largest B among the first m iid lengths is almost surely (log m)/(logφ)·(1+o(1)), by standard dyadic Borel–Cantelli upper bound and exponentially small lower-tail probability of the maximum. The strong law T_m/m→√5 compares the number of completed blocks at n to n/√5. Use complete blocks for lower maximum/upper minimum and the containing block for the other bounds. This proves both extremes. In particular the normalized typical tail has liminf zero and limsup infinity despite its well-defined quenched exponential rate.

## Roots

[Golden Chan–Pak end law / Euclid's renewal model](https://github.com/eliottcassidy2000/math/commit/e3313df2bb5417450fd480dac5ac0337ce35927b), [Sierpiński hole parity and trivalent clocks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/sierpinski-holes-cover-parity-and-trivalent-clocks.md), [MRB Poisson–eta seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/mrb-poisson-exponential-cutoff-and-eta-seam.md), [common carry split](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fermat-common-carry-split-three-sector-pascal-banks.md). Also compare the first-slack Gilbreath [named translate sieve](https://github.com/eliottcassidy2000/math/commit/1d0de2005f9f0b61f8381aac8cb92d1d6e83a9bd): one renewal phase may retain all arithmetic marks even when the pooled tail distribution changes mechanism. No implication for actual prime adjacency or unrestricted Gilbreath is asserted.
