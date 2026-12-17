# Quartic tail crossover for actual Mondrian optima

Let D=d_N−N/5+k/5 for uniform N in [2^k,2^(k+1)), in the two-panel grammar. For fixed x>0 and b→∞ with b=O(k^(1/4)), put σ²=3/125. Then

    P(D≥xb√k) ∼ σ/(xb√(2π)) exp(−x² b²/(2σ²) + (96875/243)x⁴ b⁴/k).

Here the coefficient is in the normalization D=(cost in dyadic bits); equivalently it is (31/234375)x⁴/σ⁸. Below k^(1/4) this is the ordinary Gaussian prefactor. At b∼c k^(1/4) the correction is a nontrivial constant factor. The conditional excess b(D−xb√k)/√k still converges to Exp(x/σ²).

## Reflection removes every odd cumulant from the leading eigenvalue

Let S be the sum of the centered input-plus-output bits of the divider. Complementing both bits and reflecting remainder r→4−r conjugates the tilted transition matrix at s to the one at −s. The fixed start affects a prefactor only. Write z=e^s, U=z+z^−1. Twice the tilted transition matrix has characteristic polynomial

    L⁵ − U L⁴ + (U−2)L² + (1+U−U²)L + U³−3U.

To reproduce it, form the five-by-five matrix with two edges from r, to (2r+e) mod 5, of weights z^(e+floor((2r+e)/5)−1) for e=0,1. Take the determinant of LI minus this matrix. With U=2+s²+s⁴/12+O(s⁶), the largest root at s=0 continues as L=2+(3/5)s²+(383/1500)s⁴+O(s⁶). Thus log(L/2)=3s²/10+(31/375)s⁴+O(s⁶). For D₀=−S/5 the log Perron eigenvalue is

    Λ(t)=σ²t²/2 + C t⁴ + O(t⁶),  C=31/234375.

Use the [tilted local law](https://github.com/eliottcassidy2000/math/blob/4c07c1675b1e08158456443da5b0273835534451/research/mondrian-two-panel-sharp-moderate-tail-overshoot.md) at t=xb/(σ²√k). The tilted center differs from xb√k by O(b³/√k+1)=o(√k). Its being o(√k) is enough for the local density at the threshold; it does not need to be o(√k/b). The same Fourier proof yields a uniform O(1/√k) atom bound and the central asymptotic at that threshold. Back-tilting and summing a geometric series of lattice atoms gives the prefactor and excess law. The normalization contributes kΛ(t)−txb√k, yielding the quartic factor above and o(1) from kt⁶.

## Transfer: exclude carry errors under the tilted measure, not the original measure

The [spine ledger](https://github.com/eliottcassidy2000/math/blob/c1a68bd6f6ff4d47d31eac8b984ec4f4157bab65/research/mondrian-two-panel-typical-dyadic-gaussian-law.md) gives |D−D₀|≤C₁H, where H is the least integer h≥h_base (take h_base a large multiple of log(k+2)) with q=floor(N/5) farther than C₀k from all multiples of 2^h and v₂(N)≤h. If no such cut exists through k, put H=k+1 and use the uniform O(k) side bounds. On a failed cut of length h, N=5q+r (0≤r≤4) implies that N mod 2^h lies in O(k) possible residues near zero, or that its low h bits vanish.

Under the real tilt exp(tD₀), conditional on the preceding bits the probability of any specified suffix of h bits is ≤C₂(1/2+C₃|t|)^h. Indeed Perron conjugation of the tilted matrix gives each labeled edge a probability 1/2+O(|t|), and the final Perron-vector reweighting is bounded uniformly. The fixed leading input bit does not enter a suffix of length ≤k. Therefore the tilted probability H>h is O(k e^(−c h)) uniformly for h_base≤h≤k. This upper bound uses failure at h, which is necessary even if earlier cuts fail nonmonotonically.

Now on D≥L=xb√k, use D₀≥L−C₁H. The original tail contribution from H>h₀ is at most

    exp(kΛ(t)−tL+O(t)) E_t[exp(t C₁H) · 1_(H>h₀)].

For h₀ a sufficiently large multiple of log(k+2), the expectation is o(1/b) by the tilted exponential bound just proved. On H≤h₀ the threshold shift is O(log k), hence t times that shift tends to zero. Sandwiching above and below by the counter tails proves the actual optimal tail and, with L shifted by any nonnegative multiple of √k/b, the excess law. Here it is the tilt, not an untitled polynomial exceptional-set estimate, that pays for the rare carry errors.

This extends the earlier Gaussian prefactor window to b=O(k^(1/4)) and exhibits its first non-Gaussian factor. It is still about the dyadic optimum in the stated grammar.
