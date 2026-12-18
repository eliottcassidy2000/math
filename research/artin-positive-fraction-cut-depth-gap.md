# Every positive fraction of cut depths forces a linear clock gap

Compare the [fixed-depth construction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8c5fa5939862f915c0d24e75f71e68a997d76087/sources/artin-fixed-cut-depth-singleton-asymptotic.md) with the [all-cut tilted-polynomial bound](https://github.com/eliottcassidy2000/math/blob/1eaeb25a40bf4344d5bc4993a23d062202e96715/research/artin-all-cut-clock-linear-gap-above-singleton.md). For positive r-port clocks at one deterministic total time, let T(r,s) be the infimum horizon if every named cut of size 1 through s must have zero mean. Complement cancellation is then automatic. For **every fixed α>0**, with s≥αr, the liminf of T(r,s)/r is strictly above π/2. For small α the lower gap is at least 0.144α−O(α²). More generally for s≥log₂ r and s≤r/2, the excess above πr/2 is Ω(s), with an absolute implied constant. No restriction on the number of states or their phases is imposed. This resolves the linear-depth side of the gap, not the leading cost at every sublinear depth.

## Control the missing cardinalities rather than discarding their signs

Put C=π/2, q=C−i, K=|q|, and w=u q, with ρ=|w|<1. For physical phases z_i=exp(i a_i) write
```
P(w)=E ∏(1−w z_i).
```
The constant coefficient is 1 and all coefficients of degree 1,…,s vanish. Every remaining coefficient in degree k has absolute value at most binom(r,k). Consequently
```
|P(w)−1| ≤ E_rs(ρ) = Σ_(k>s) binom(r,k)ρ^k.
```
It is useful that this inequality does not need the complements to vanish. From the pointwise estimate in the linked all-cut proof, before invoking any cut conditions,
```
log |P(w)| ≤ u(T−Cr) − (C²−1)ru²/2 + L(u)ru³,
L(u)= K⁴/2 + K³/[3(1−uK)].
```
Thus if E_rs(ρ)<1,
```
T(r,s) ≥ Cr + r[(C²−1)u/2−L(u)u²] + log(1−E_rs(ρ))/u.
```
This formula also tolerates approximate cancellation at cut depth ≤s: with maximum cut error ε, replace E_rs by E_rs+ε[(1+ρ)^r−1]. The bound then explicitly accounts for how much information was discarded or corrupted.

For fixed 0<α≤1/2, take ρ below exp(−H(α)/α), where H is binary entropy in natural logs. The function H(t)+t log ρ is concave and has negative derivative at α whenever its value there is negative (it is zero at 0). The elementary binomial entropy bound gives E_rs≤(r+1)exp(−c_α r). Make ρ smaller if necessary to make the positive linear-in-u term dominate L(u)u². For small α take ρ=(1−α)exp(−H(α)/α)=α/e+O(α²). The gain is at least [(C²−1)/(2eK)]α−O(α²) and the displayed coefficient exceeds 0.144.

For a direct bound uniform in s, set ρ=s/(2er) and bound each term k>s by (erρ/k)^k≤2^(−k). Thus E_rs≤2^(-s). The value of u=ρ/K is bounded away from the region where the quadratic term could reverse the sign: if desired use ρ=s/(4er) instead, so u≤1/(8eK)<1/40. Then the positive part is at least (C²−1)ru/4 (using L(u)<9), while the logarithmic error costs O(r·2^(−s)/s). For s≥log₂ r this is O(1/s), proving Ω(s) uniformly in the stated range as r grows.

## A stronger depth tax for sign-only clocks

For comparison, if every phase is congruent to 0 or π, then the same depth tests alone force
```
T(r,s) ≥ πr/2 + (π/2)√[(m−1)(r−m+2)],   m=floor((s+1)/2),  s≥3.
```
So this particular architecture pays Ω(√(rs)), not merely the unrestricted Ω(s). Let N count minus signs. Averaging permutations keeps the total time, and the cut polynomials in N of degree j have nonzero leading coefficient (-2)^j/[r(r−1)…(r−j+1)]: this follows by expanding each sign as 1−2 times its minus indicator. Therefore the cut tests match the first s moments of Bin(r,1/2). Also N≤T/π pointwise, regardless of whole-turn wraps. For any polynomial Q of degree ≤m−1, matching moments (2m−1≤s) gives
```
E_bin[(N−T/π)Q(N)^2] ≤ 0.
```
On the binomial law, the normalized sums of degree-j Walsh characters on r fair sign coordinates form an orthonormal one-variable polynomial basis. Multiplication by N−r/2 in degrees 0,…,m−1 has zero diagonal and off-diagonal magnitudes √[(j+1)(r−j)]/2. Count the ways one bit toggles membership in the degree-j subset to see this identity, or use the product of the two adjacent row counts j+1 and r−j. The Rayleigh quotient on the last adjacent two coordinates is at least the last edge weight, after choosing its sign. The claimed bound follows. This explains why a uniform extension of the fixed-depth integer-sign quadrature would naturally have a different error scale from the arbitrary-phase construction. It does not restrict nonbinary phases.

## Archive transfers

The [radial-band filter](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/radial-band-filter/README.md) suggests paying for an entire unread band with one radial exponent rather than assuming any of its coefficients vanish. The [subcubic Catalan support bound](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-subcubic-tree-logarithmic-support.md) gives a separate example of what binomial entropy can certify: count accessible labels at the relevant depth, not all states. The [tilted-polynomial atlas card](https://github.com/eliottcassidy2000/abstract-structures/blob/8bc303981420f0929c16ae8faaed7d6a8d25826f/abstract-concepts/artin-tilted-cut-polynomial-all-port-cost.md) keeps the empty term after the full term is no longer needed; this is why partial cancellation still works. None of these finite-clock statements bounds the location of arithmetic zeros.
