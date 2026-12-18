# The all-prime-support dual-lattice criterion for thin drift shells

The [simultaneous power threshold](https://github.com/eliottcassidy2000/math/blob/d4533203b3e3b6cb1ca15b4522012bf681a52f2a/research/gilbreath-sharp-shell-simultaneous-resonance.md) has a scale-exact version. This extends [Shannon's continued-fraction criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/fe31bc7eebc96a3fa2bb4dd762363360887981d4/abstract-concepts/gilbreath-two-prime-shell-exact-rotation-threshold.md) beyond two supported primes and handles independently growing moduli on different exponent coordinates.

Fix a positive weight vector a, d=k−1, and let D(q)=max_{j≤d} ||q a_j/a_k||. Assume D(q)>0 for every q≥1. For each fixed τ>0 the following are equivalent:
1. D(q)≥c q^(−τ) for all q≥1, with some c>0.
2. At **every** shrinking width h with h T^(1/τ)→∞, the shell count at real log-height T has its volume asymptotic, with the uniform independent depth/share law.

If (1) fails, there are empty shells at widths with h T^(1/τ)→∞, so even the total alone fails. The quantifier in (2) includes all centers T→∞. Nothing here claims a Diophantine exponent for a specific log-prime vector or a count of prime gaps.

## A finite-scale criterion with different moduli at different coordinates

Require e_i≡r_i mod m_i, where the positive integers m_i may differ and grow. Let Λ be the lattice obtained by sending e∈∏m_i Z to (e_1/T,...,e_d/T,(a·e)/h). The lattice has covolume Δ=a_k(∏m_i)/(T^d h). Its dual consists of vectors indexed by (n_1,...,n_d,q)∈Z^k:
```
( T[n_j/m_j − (a_j/a_k)q/m_k] for j≤d, hq/(m_k a_k) ).
```
In particular, letting L be the shortest nonzero dual length in the max norm, the entire marked joint law holds, uniformly in all residue classes and offsets, whenever L→∞. An explicit way to compute the criterion is
```
L = min( min_{j≤d} T/m_j ,
         inf_{q≥1} max( hq/(m_k a_k),
                    max_{j≤d}(T/m_j)||q a_j m_j/(a_k m_k)|| ) ).
```
The first entry accounts for q=0. This can use contributions from several coordinates at different frequencies, rather than requiring one pair to distribute at every frequency. The expected count per residue vector is hT^d/(d!∏a_i∏m_i). Consequently if the condition is uniform on a family of residue classes (in particular, for any one bank), the marginal of the residue vector converges in total variation to uniform. The same is true jointly with any fixed finite depth/share discretization.

**Proof.** The linear map defining Λ is triangular, giving both its determinant and the displayed inverse-transpose lattice. Each marked shell is a translate of Λ counted inside the region 0≤z<1, x_j>0 and ∑_{j≤d}a_j x_j < 1+(−log c−hz)/T, with sign of the last coordinate reversed to measure depth. Reversal is an isometry. This region approaches the projected simplex times the unit interval; the strict lower bound e_k≥1 changes the last inequality by O(1/T). Share orthants and depth subintervals have the same Jordan-measurable property.

For any compactly supported smooth test F, Poisson summation gives Δ∑_{x∈Λ+u}F(x)=∫F+∑_{v∈Λ*\{0}} exp(2πi v·u) Fhat(v). Nonzero dual points are separated by at least L, so packing boxes of radius L/3 gives O_k(2^(jk)) points with |v|∞≤2^j L. Repeated integration by parts makes the dual sum O_{F,A}(L^(−A)) for any fixed A>k. This is uniform in u. Sandwich the moving region between smooth majorants and minorants of fixed regions with arbitrarily small volume difference; the boundary has measure zero. The volume is 1/(d!∏_{j≤d}a_j), establishing the asymptotic including the independent shares and depth. Comparing every marked class with the same main term gives the asserted total-variation statements.

If all m_i=m, (1) gives
```
L ≳ min(T/m, ((T/m)(h/m)^τ)^(1/(τ+1))).
```
Indeed q≤(T/h)^(1/(τ+1)) gives the bound from (T/m)D(q), while larger q give it from hq/m. Thus (h/m)(T/m)^(1/τ)→∞ is sufficient for any whole bank. Set m=1 for implication (1)⇒(2).

If (1) fails, choose q→∞ with q^τD(q)→0. Set T=c_0/D(q)+O(1/q) so q(T−log c)/a_k is half-integral, and set h=a_k/(8q). The shell still lies within 1/8 of a half-integer after multiplying heights by q/a_k. But every eligible exponent vector has ∑_{j≤d}e_j=O(T), so its rescaled height is within O(TD(q)) of an integer, less than 1/8 for small fixed c_0. No exponent vector is in the shell, and hT^(1/τ)→∞. This proves (2)⇒(1). Using instead the radius and width on the rescaled lattice with all marks zero gives the corresponding adversarial marked obstruction whenever the power lower bound fails.

## Exact converse for any anisotropic bank and any particular sequence of shells

The condition L→∞ is also **necessary** for the joint simplex/depth law along any sequence of nonempty marked shells. In particular it is an if-and-only-if when the target includes volume count and joint law, not just the marginal count. No choice of translation can rescue the full joint law when L stays bounded on a subsequence.

Indeed take a nonzero dual vector of bounded length on that subsequence. If its length approaches zero, multiply by an integer to keep its norm bounded *away* from zero and still bounded above. By compactness pass to a further subsequence with dual vectors v_T→v≠0. On every point of each individual marked shell, the character exp(2πi v_T·x) has the same value, since the points lie in a single translate of Λ. Its empirical mean therefore has modulus one. The same is asymptotically true for the fixed character v because the observed region stays in a common bounded set. In contrast, the normalized Lebesgue mean of exp(2πi v·x) on the projected simplex times the interval has modulus strictly below one: the phase is nonconstant on its interior. This contradicts the joint law. This argument also explains why correct marginal histograms do not rescue a joint distribution, as in [Littlewood's two-prime mixed resonance](https://github.com/eliottcassidy2000/math/blob/c27043078d70937da4d43eb9990d4b9df01cec54/research/littlewood-gilbreath-two-prime-shell-rational-resonance.md).

**Checks on related constructions.** If only spectator coordinates are marked, choose an unmarked pivot. Any supplied free-pair convergent or Diophantine lower bound then controls the nonzero-frequency part independently of the spectator moduli; T/max m_i→∞ controls q=0. This recovers the mechanism in [Kaczynski's partial read](https://github.com/eliottcassidy2000/math/blob/42a3d8a58b8fa43750cea98cef1b2ace17a7a024/research/gilbreath-shrinking-shell-growing-exponent-registers.md). When a signed difference is an exact lower-dimensional facet, delete the canceled coordinates *before* forming Λ*. A vanished coordinate can no longer witness a nonresonant frequency. This applies both to the one-face sign pair and to [Neményi's multiple cuts](https://github.com/eliottcassidy2000/math/blob/37fd1336dcaac99567373d580eeca12cab19a9ab/research/gilbreath-primorial-signed-shell-exact-face-cancellation.md).
