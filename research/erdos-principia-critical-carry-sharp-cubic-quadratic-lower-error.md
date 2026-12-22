# The sharp cubic carry lower bound has only quadratic negative error

In the unrestricted signed critical carry model, the [new Chebyshev first-root leading constant](https://github.com/eliottcassidy2000/math/blob/8ff136a04ef46f89f6c32c6a73783c0a72fa82e6/research/principia-critical-carry-chebyshev-sign-constant.md) and [matching upper proof](https://github.com/eliottcassidy2000/math/blob/61e091afffd359a9994aa83535e74690be89e4fd/research/principia-critical-carry-sharp-cubic-leading-constant.md) identify the limit 4τ/π². The lower direction can be sharpened to
```
L_min(r) ≥ (4τ/π²) r³ − O(r²),
τ=log(17)/log(81/64).
```
Equivalently, the forced prefix can overrun the first root by only O(1) *actual digit sites*. This does not bound the positive deviation of the integer upper construction and does not address the pinned phase.

## Summed deficit replaces a pointwise cutoff

Orient carries as y_0=b=17^r, y_L=0 with e_j=81y_j−64y_(j+1), |e_j|≤D=17b+65. A negative starting boundary is handled by reversing all signs, and a larger nonzero critical boundary is impossible by the earlier critical threshold. Backward telescoping from y_L=0 yields y_j≤D/17=b+65/17. For d_j=b−y_j the digit cap gives
```
d_(j+1) ≤ (81/64)d_j+65/64,
d_j ≤ (65/17)((81/64)^j−1).
```
Thus, for s=floor(τr),
```
0 ≤ D−e_j ≤ 65+64·65/17+81d_j,
Σ_(j=0)^(s−1) (D−e_j) = O(b) = O(D).
```
The first inequality uses the upper bound for y_(j+1). In the last line use the geometric upper bound for d_j; since (81/64)^s≤b, its sum is O(b). The additive O(s) term is absorbed. These estimates hold for **all** feasible carries, not merely a greedy ramp, and need no pointwise o(1) loss assumption at every early digit. The already proved cubic lower bound ensures L>s for sufficiently large r.

## A fixed number of sites defeats the half-mass cut

Let n=r+1, x_1=(1−cos(π/n))/2, N=L−1 and put
```
Q(x)= [U_r(1−2x)/n] x_1/(x_1−x),
```
filling the removable singularity. The first-root proof establishes uniformly ||Q||∞=O(1), Var(Q)=O(1), and
```
∫_0^x_1 Q(x) dx = (1/2)∫_0^1 |Q(x)|dx.
```
For completeness the sign of U_r is orthogonal to degree<r polynomials on [0,1] under Lebesgue measure (substitute x=(1−cos θ)/2 and use the (r+1)-frequency sine sign). Q is positive before x_1 and the sign product is −|Q| thereafter, which gives the stated equality. The first-root paper's variation estimate is explicit, so unit-grid quadrature on any contiguous subinterval has O(1) error, uniformly in the cutoff (including fractional endpoints).

Put m_0=floor(N x_1). Thus
```
2 Σ_(j=0)^m_0 Q(j/N) − Σ_(j=0)^N |Q(j/N)| = O(1).
```
At x=x_1 the canceled ratio has limit 1/2 as r→∞. In fact in the coordinate v=n arccos(1−2x), the removable ratio tends locally uniformly near v=π to (sin v/v)/(1−v²/π²), with value 1/2 there. For every fixed positive integer K, the grid sites j=m_0+1,...,m_0+K have v→π, since N=Ω(r³) from the cubic lower bound and their scaled displacement n²K/N→0. Therefore Q(j/N)≥1/4 for all those sites once r is sufficiently large (depending on K).

Suppose m=m_0+K ≤ s−1. On the prefix through m use the summed deficit with ||Q||∞=O(1); outside the prefix use the unrestricted digit cap. Then
```
D^(−1) Σ_(j=0)^N e_j Q(j/N)
   ≥ 2 Σ_(j=0)^m Q(j/N) − Σ_(j=0)^N |Q(j/N)| − O(1)
   ≥ K/2 − O(1).
```
The two O(1) constants are independent of K, because the total deficit sum and the baseline quadrature error were bounded before adding K sites. Choose K once larger than twice their sum. The resulting strict positive weighted digit sum contradicts the vanishing Hasse marks: the polynomial j↦Q(j/N) has degree r−1 and lies in the linear span of those r marks. Hence m_0+K≥s, and
```
N x_1 ≥ s−K ≥ τr−O(1).
```
Finally x_1=π²/[4(r+1)²]+O(r^(−4)), so N≥(4τ/π²)r³−O(r²), as asserted.

## Three distinct archival mechanisms

- [THM-4837 Borwein first-bite ladder](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/01-canon/theorems/THM-4837-the-owners-borwein-ladder-first-nonvanishing-of-the-odd-sinc-cosine-transform-at-2-3-and-2pi-closed-form-first-failure.md) resolves a first failure by pricing the excess after a named threshold, rather than by replacing a discrete transition by a fixed fractional dilation. Here the excess is K actual sites after the root.
- [Finite geometric carry-shadow mass](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/research/chord-palindrome-carry-shadow-exact-finite-deficit.md) sums a marked geometric deficit rather than treating all positions as worst-case; the same finite sum makes the unrestricted early digit penalty O(D), even at the end of the forced prefix.
- [THM-4252 signed endpoint-cocycle closure](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/01-canon/theorems/THM-4252-exact-signed-endpoint-cocycle-residual-edge-closure.md) retains a signed endpoint chain when scalar oscillation bounds fail. Here the half-mass signed integral and its discrete endpoint error are kept separately, and the entire proof uses the named first zero.

These are structural analogies, not identifications of the different problem spaces. The exact signed leading constant is a result in the surrogate carry model, not a proof of Collatz or Gilbreath. Next question: quantitatively price the uniform slack in the matching upper proof as its interval-radius parameter tends to zero, or characterize the pinned arithmetic admissibility of the sign profile.
