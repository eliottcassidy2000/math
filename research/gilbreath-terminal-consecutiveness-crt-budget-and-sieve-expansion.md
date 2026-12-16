# The terminal wheel does not pay for consecutiveness

In the [exact cap-18 terminal packet](https://github.com/eliottcassidy2000/math/blob/25636b24ff19a8f00ba628ad82ad8aa497b4e3e1/research/gilbreath-exact-terminal-wheel-primorial-or-double.md), the least admissible translation A is the odd primorial through the middle length L or twice it, at all large allowed L. Put G=2A. The middle L marks are equally spaced by G. This note distinguishes two costs: the singular series for making the marked entries prime, and the congruences certifying that all unmarked entries between them are composite. The latter is not accounted for by the singular series.

## Congruence certificates for even one gap

A certificate in this model fixes a single starting phase x modulo a modulus Q, protects all marked entries from the primes dividing Q, and supplies a prime divisor from Q for each unmarked entry. The statement only concerns proofs by this form of CRT completion. For one middle gap the G−1 unmarked integers are a consecutive block, each divisible by some prime factor of Q, so
```
G−1 < j(Q).
```
By [Iwaniec's Jacobsthal bound](https://doi.org/10.1515/dema-1978-0121), this forces at least order sqrt(G)/log G distinct primes. Using [the sharpened Jacobsthal bound, Theorem 1.1](https://github.com/openai/math/tree/main/preprints/A-quadratic-bound-for-Jacobsthals-function-September-25-2026), it forces
```
omega(Q) >> sqrt(G) log log G,
log Q    >> sqrt(G) log G log log G.
```
The first inversion uses the elementary fact that the bound already makes omega(Q) a positive power of G. The second uses that the kth-prime primorial is the least product of k distinct primes. Reusing one prime in several gaps cannot avoid a lower bound from a *single* gap. This is a lower bound on certificate modulus and stock, **not** on the smallest x in a congruence class.

There is a separate obstruction if the primes may be numerous but all are small. Theorem 1.2 of the [same Jacobsthal paper](https://github.com/openai/math/tree/main/preprints/A-quadratic-bound-for-Jacobsthals-function-September-25-2026) gives a uniform survivor count in every translated interval. With z=c sqrt(G) log G for a sufficiently small fixed c, its test interval Y=floor(z²/(log z)²) fits inside the first gap and is comparable to G. Every choice of one class for each prime ≤z leaves
```
>> G log log G / (log G)^2
```
uncovered integers there. Fewer primes cannot improve coverage. In particular polynomially bounded prime labels in L cannot complete even this gap. The proof applies without needing the classes to protect endpoints, so the additional protection constraints do not weaken it.

The primorial-only failure has an exact count. Because each p≤L divides G, the wheel of these primes is periodic in the gap. In one half-open gap there are G product_(p≤L)(1−1/p) survivors, one of them its protected endpoint. The interior of the middle run therefore contains exactly
```
(L−1) * (G product_(p≤L)(1−1/p) − 1)
```
uncertified offsets after that wheel. This is independent of the allowed starting phase. The full packet span is H=G(L+10)+190. After choosing protected residues mod p≤L, the number of still-uncovered unmarked offsets is O(LG/log L) by the same period count and Mertens' theorem. Assign a different prime in (H,H²] to each of those offsets and set x to make it divisible there. Such a prime cannot hit any marked offset, since their nonzero difference is <H. The prime number theorem supplies more than enough distinct primes. This gives a compatible certificate with O(LG/log L) conditions and log Q=O(LG log(LG)/log L). Thus even with the same ten-offset packet, admissibility needs log A∼L, while the modulus for explicit consecutiveness certificates has log Q exponential in L. After the CRT, the prime forms remain admissible (primes dividing Q see no zero form, others see the old mask). Dickson's conjecture would realize this finite block as consecutive primes; neither the CRT nor the sieve proves actual occurrence or connects it to the prime-3 wall.

## All fixed inverse-log orders of the singular-series exponent

Keep the finite factor C from the [terminal singular-series calculation](https://github.com/eliottcassidy2000/math/blob/49b6a950af886849437592278308a3ec9f14885b/research/gilbreath-exact-terminal-singular-series-growth.md). For any fixed N≥1, writing ell=log L, the refinement is
```
log S = (L+1)(gamma+log log L) + log C
        + L sum_(j=0)^(N−1) (−1)^j I_j / ell^(j+1)
        + O_N(L/ell^(N+1)),

I_j = integral_1^infinity [log(1−1/t)+1/t] (log t)^j dt
    = −j! sum_(m≥2) 1/(m (m−1)^(j+1)).
```
Thus the first terms in the tail are −L/ell, +(zeta(2)−1)L/ell², and −2(zeta(3)−zeta(2)+1)L/ell³. To justify expansion at the pole, discard the interval p−L≤L/ell^(N+4); even counting all integers and the logarithmic endpoint bound gives O(L/ell^(N+3)). Away from that interval, quantitative [prime counting](https://arxiv.org/abs/2206.12557v2) and partial summation replace the prime sum by L∫g(t)/(ell+log t) dt with error O_N(L ell^O_N(1) exp(−c sqrt(ell))). One way to see uniformity is to integrate the PNT error against g': the total variation is logarithmic at the lower cutoff, and g'=O(t^−3) at infinity. Restoring the excluded integral costs less than O_N(L/ell^(N+1)). The actual/model difference is O(log L) by the cited packet analysis; the finite small-prime product and strong Mertens error are also negligible at any fixed inverse-log order. Expand the reciprocal by finite geometric division, bound its remainder with the integrable log moments, then use the absolutely integrable series −sum_(m≥2)t^−m/m to compute I_j. This remains an expansion of the **logarithm of the local density**, not an approximation to a consecutive-prime occurrence count.

Archive transfers: [prime-layer clock cuts](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923) distinguish gluing from capacity; [Fermat's integral Bott clock](https://github.com/eliottcassidy2000/math/commit/8ee13e71f68aed5d2cf78c50dd4e42897061bfed) suggests pricing a realized mark rather than just its period; [Tate thickness](https://github.com/eliottcassidy2000/math/commit/861a3a86098bfba6b85fedb22d0408bcf4baff2e) supplies a separate example where support and extent of the obstruction are different invariants.
