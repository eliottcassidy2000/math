# Periodic signed transfers recover a noisy prime progression over odd moduli

[Littlewood's parity mark](https://github.com/eliottcassidy2000/math/blob/49f733116173a97e4f0dd6cb874f97ddf06cb8b6/research/littlewood-gilbreath-parity-restores-noisy-band-prime-run-bound.md) recovers exact gaps when band and parity distinguish the alphabet. The [carry-corrected refinement](https://github.com/eliottcassidy2000/math/blob/c57f4a1d6f19404efdb45d8792e425618859a7e1/research/littlewood-gilbreath-carry-corrected-prime-gap-periods.md) is especially economical at binary precision. Here a different mark gives a general result at odd as well as even moduli. It only needs the signed coefficients at the observed row, not separately periodic signs at each intermediate fold.

Let a finite tape have length r+d and depth-d absolute-difference outputs y_i on consecutive windows. Record a sign at every comparison (choose either at a tie). The observed row then has literal affine-linear window equations
```
y_i = sum_{j=0}^d c_{i,j} x_{i+j},
```
where the endpoints c_{i,0} and c_{i,d} are ±1, because each endpoint has one path to the output. Fix a modulus m≥2. Suppose that the combined word of band labels, coefficient vectors mod m, and observations y_i mod m has a common finite-window period P, each entry on its own domain. Each band is assumed to have at most one allowed value per class mod m. The band labels may come from a hot Pascal run, but that is not a hypothesis needed for the transfer itself.

**Conclusion.** The full integer tape is periodic on its finite domain with some period T = Pk, where k≤m^d. In fact k is the cycle length of the observed initial state under one period of signed updates. In the depth-one case the exact cycle length can be read by composing P maps x↦σ_i x+u_i. If the resulting slope is +1 and shift b, the cycle length is m/gcd(m,b); if the slope is −1, it is at most two.

**Proof.** Over ℤ/m, solve each equation for the right endpoint using its unit coefficient and move the d-coordinate state one place right. The left endpoint is also a unit, so the step is bijective even over a composite modulus. Extend the finite periodic coefficient and observation reports to all indices, using arbitrary completions only for unreported phase classes in a short tape. A composition of P such transitions is a permutation on m^d states. When the seed first returns, all phases and residues recur, hence the gap values recur by the band decoding. The finite extension agrees with the actual tape wherever it is observed, by unique forward propagation. At depth one the step is a signed affine map, whose elementary composition gives the sharper formulas.

## An actual example where parity has no information

The following are consecutive primes:
```
25771, 25793, 25799, 25801, 25819, 25841, 25847, 25849, 25867.
```
The half-gap word (11,3,1,9) repeats twice. The low band is {1,3}; the high band is {9,11}. Every input is odd, so band plus parity distinguishes neither pair. At depth one, the signs of x_(i+1)−x_i are (−,−,+,+) repeated, while the absolute differences are (8,2,8,2) repeated, constant **2 mod 3**. The signed update over four steps adds −2−2+2+2=0 modulo 3. Thus the named ternary mark identifies the exact four-gap period and its ordinary stride 48. Trial division of every integer in the printed prime interval suffices to check consecutiveness.

## Consecutive-prime run bound and scope

For an actual run in [X,2X], period-boundary primes form an arithmetic progression of stride A. If it has ell terms, every prime q≤ell with q<X divides A; otherwise one of the first q terms is a multiple of q larger than q. For fixed d,m,P, the primorial lower bound and A≤X give O(T log X) supporting gaps and hence O_(d,m,P)(log X) outputs. If ell≥X there are already far too many forced divisors for A≤X; equivalently apply the divisor test first only to primes q≤min(ell,X/2). This version does not require a short-interval prime-gap estimate.

The sign mark cannot simply be dropped at odd modulus. Even at depth one, a synthetic tape alternating 2 with independently chosen 1 or 3 has identical outputs 1 and uses a single band with the mod-3-injective alphabet {1,2,3}, yet can be arbitrarily aperiodic. The varying comparison signs are exactly what the theorem would need to control. Nothing here proves that actual long hot ribbons have periodic signed coefficients, or that the prime-2 wall admits this restriction.
