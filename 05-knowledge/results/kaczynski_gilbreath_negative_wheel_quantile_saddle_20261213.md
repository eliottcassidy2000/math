# A saddle at the quantile scale of the negative Gilbreath wheel

This extends [Euler's unconditional extreme-quantile inversion](https://github.com/eliottcassidy2000/abstract-structures/commit/3ab690e94c8a21712ca178e64fa830dad76bda4d), using the exact [marked-origin local law](https://github.com/eliottcassidy2000/abstract-structures/commit/94c1d21df47cde2b59420558c6e7297248357222) and the [unconditional limiting wheel](https://github.com/eliottcassidy2000/math/commit/62c48b3cdc394c57ed3703ada57e01ab1ada1355). The new assumption is existence of the prime-relative densities δ_j for each fixed residual index j≥2, with δ_2>0. These hold under the Kummer-field GRH in [Moree, Near-primitive roots](https://arxiv.org/abs/1112.5090). No uniform-in-j prime-counting error or second-order Artin Mertens formula is assumed. This concerns the limiting wheel only, not the occurrence of prime tuples.

Let W=−log L, M(t)=Σ_{p≤t, non-Artin} max W_p, and Q(y)=inf{x:P(W>x)≤exp(−y)}. Define, for j≥2,
```
v_j = 1−1/j
f_j(s) = 2 log(1−v_j+v_j exp(s/v_j))−2s
a_j = 2/(j−1)
A = Σ δ_j a_j
C = Σ δ_j ∫_0^∞ [f_j(s)−a_j s·1_{s≥1}] ds/s².
```
All sums and improper integrals converge, and A>0. Let T>e solve A T/log T=y (for large y). Then
```
Q(y) = M(T) + (A+C)/log y + o(1/log y).
```
The center is measured from the actual running ledger at T≈y log y/A, instead of replacing the ledger by a density-times-log-log formula with an uncontrolled remainder.

## Local scaling and uniform truncation

For j=(p−1)/ord_p(2), write m=p−ord_p(2), and take two independent labels uniform mod p. Let J count the distinct draws in the m vacancies. Then W_p=2 log(1−1/p)−log(1−J/m). The exact probabilities at J=0,1,2 are (p−m)²/p², m(2(p−m)+1)/p², m(m−1)/p². Thus for fixed j, pW_p converges to B/v_j−2 with B~Binomial(2,v_j), and p max W_p→a_j. The probability of the maximum is uniformly bounded below; the two nonzero gaps from the maximum lie between c/p and C_0/p. Uniformly, W_p has range O(1/p) and mean O(1/p²). For p/t restricted to an arbitrary compact subinterval of (0,∞), the local scaled law and its first three absolute moments differ from the corresponding binomial expressions by O(1/p), uniformly in j (finite three-point formulas). For large j, these expressions converge uniformly on that compact to the deterministic law at zero. Consequently the fixed-j prime density limits suffice for summation of all the kernels there: first sum over j≤J_0 and use the ordinary prime bound to make the rest small. On compacts, prime counts give integration in u=p/t with factor t/log t.

Write K(t)=log E exp(tW), K_p(t)=log E exp(tW_p), b_p=max W_p. For p≤ηt, |K_p(t)−t b_p| is uniformly bounded, giving O(ηt/log t) as t→∞ with η fixed. In the same range, |K_p'(t)−b_p|≪p⁻¹ exp(−ct/p), K_p''(t)≪p⁻² exp(−ct/p), and the tilted centered third absolute moment is ≪p⁻³ exp(−ct/p). Dyadic prime bounds show that their contributions, after rescaling respectively by log t, t log t, and t² log t, vanish as η↓0. For p>Bt, K_p(t)=O((t+t²)/p²), K_p'(t)=O((1+t)/p²), K_p''(t)=O(p⁻²), and the tilted centered third absolute moment is O(p⁻³). These tails vanish after the same rescalings (with log t/t for K) as B→∞. This also proves absolute convergence of the kernel integrals, uniformly in j. Nonzero arguments near one cutoff need no delicate uniform density estimate.

## Exact curvature and inversion

Using u=p/t then s=1/u in the compact integrals gives
```
K(t)−tM(t) = (C+o(1)) t/log t
K'(t)−M(t) = (C+A+o(1))/log t
K''(t) = (A+o(1))/(t log t).
```
For the second identity, subtract the first kernel from the derivative kernel: the difference integrates to ∫(s f'_j−f_j) ds/s² = [f_j(s)/s]_0^∞ = a_j. For curvature the integral is ∫f_j''(s) ds = a_j as well: the small-s slope is zero and the large-s slope is a_j. In particular the saddle entropy tK'(t)−K(t) is (A+o(1))t/log t; the entire crossover kernel drops out of this leading cost. Under exponential tilting by t, the independent prime blocks have total centered third absolute moment O(1/(t² log t)). Lyapunov therefore gives (W−K'(t))/sqrt(K''(t)) ⇒ N(0,1). The rate argument below in fact needs only the variance estimate.

Fix ε in (0,1) and t_±=(1±ε)T. Markov gives Q(y)≤K'(t_+) for large y since its entropy exceeds y. Under the tilt at t_−, the event |W−K'(t_−)|≤t_−^(−1/4) has probability 1−o(1). Undoing the tilt on this event shows that the untilted survival at K'(t_−)−2t_−^(−1/4) exceeds exp(−y); the additional negative log cost O(t_−^(3/4)) is o(y). Finally the same compact prime-limit argument, this time with harmonic weights and bounded b_p p, gives
`(M((1±ε)T)−M(T)) log T → A log(1±ε)`.
Substitute the two derivative expansions and send ε↓0. This proves the stated second-order quantile. All density assumptions enter only at the compact prime-limit step. The purely unconditional error in Euler's inversion remains available without them.

## Three transfers from the archive

- [Quaternion product-clock coupon price](https://github.com/eliottcassidy2000/math/commit/b219522360e3c84d905642f4c76f6bca928d6ac7): keep the joint local carrier before pricing the rare event. Here exact two-draw collision counts yield the whole crossover function; only the variance and entropy integrals collapse to endpoint slopes.
- [Pell-column pruning for Rule 30](https://github.com/eliottcassidy2000/math/commit/30a834b4668b8bba35a36c5b69787cf8821f024f): the analogue of the live window is p comparable to t. The three-state exact table is retained there, whereas exponential suppression at small p and Taylor control at large p certify the two discarded bands.
- [Geometric obstruction to unweighted odd-cycle projection](https://github.com/eliottcassidy2000/math/commit/17e5dfd507d5555a99ff791d44b111fd2d6df989): keeping the local maxima but dropping all other weights preserves the earlier running-ledger approximation, not the crossover correction C. The relevant comparison is between weighted laws, not only surviving states.
