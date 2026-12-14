# The actual half-gap mismatch occurs in every fixed logarithmic rank band

For any fixed \(0\le u<v\le1\) and \(\delta>0\), for all sufficiently large \(N\), every integer \(1\le P\le N^{v-\delta}\) has a shift mismatch
\[
 b_i\ne b_{i+P},\qquad \lceil N^u\rceil\le i<i+P\le \lfloor N^v\rfloor ,
\]
where \(b_i=(p_{i+1}-p_i)/2\bmod2\) on the actual odd primes in order. Thus for \(P\le N^{1-\delta}\) the number of half-gap shift mismatches tends to infinity **uniformly in \(P\)**. This follows by packing any fixed number of disjoint power bands above \(1-\delta/2\); no quantitative growing lower bound is asserted. Unlike the [prime-sign erasure theorem](https://github.com/eliottcassidy2000/math/blob/7a9e0a2dbf850298e87606dd3f74739e0b77a263/research/gilbreath_prime_sign_periodic_erasure_bound_20261214.md), this directly concerns half-gap bits, not ranks of individually edited signs.

**Strengthened sign theorem.** In this band every binary \(Q\)-periodic sign template of period \(Q\le N^{v-\delta}\) differs from the actual prime signs in more than \(N^{v(\beta-\epsilon)}\) sites, for each fixed \(\epsilon>0\), with \(\beta\) the mod-four Dirichlet zero supremum. Let \(L=\lceil N^u\rceil-1,\ U=\lfloor N^v\rfloor\), and put \(S(n)=\sum_{i\le n}\chi_4(p_i)\). Suppose there are at most \(E=U^{\beta-\epsilon/2}\) disagreements (harmless rounding), taking \(0<\epsilon<\beta\). Let \(U'=L+Q\lfloor(U-L)/Q\rfloor\). Then \(U'\sim U\). Reading the template mean \(m\) over exactly that many full periods gives
\[
 |m|(U'-L)\le |S(U')-S(L)|+2E.
\]
In particular \(m=o(1)\) by the PNT and \(E=o(U)\). Also \(|m|\ll_\eta U^{\beta+\eta-1}\) for any fixed \(\eta>0\). The **complete-period endpoint** removes the artificial \(O(Q/U)\) error, which would be too big when translated back to the left edge.

For \(L\le n\le U\), compare the cumulative template to its first \(r=(n-L)\bmod Q\) entries. Restoring the real signs at both ends costs at most \(4E\) in all:
\[
 |S(n)-mn|\le |S(L+r)|+|m|(L+r)+4E.
\]
For \(n<L\) the same bound holds with the maximum over \(0\le L+r\le L+Q\) replaced by maximum over \(0\le j\le L+Q\). Now \(L+Q=O(U^{1-\kappa})\) for a fixed \(\kappa>0\). Using \(S(j)\ll_\eta(j+1)^{\beta+\eta}\), choose \(\eta\) small enough: the right side is \(O(U^{\beta-d})\) for some \(d>0\). Apply precisely the anchored erasure proof's partial summation and [compact spectral test](https://github.com/eliottcassidy2000/math/blob/170169272f3a012b04ff6f5be20c6cb1aeaf0b86/research/gilbreath_unconditional_power_mismatch_spectral_filter_20261214.md), now with \(U\) in place of \(N\). The bound holds on all ranks through \(U\), and hence all the prime cutoffs \(x\le U\) needed by the test. This contradicts the selected spectral mode (or the square correction when \(\beta=1/2\)).

**Return to physical half-gaps.** If there is no gap mismatch in the stated band, the gap bits are exactly \(P\)-periodic there. Since the quotient of consecutive prime signs equals \((-1)^{b_i}\), their rotation through any complete \(P\)-bit block has the same two-valued multiplier. Rotation through \(2P\) is therefore the identity on the sign tape on that band. Strictly, \(2P\le N^{v-\delta/2}\) for large \(N\), so the sign theorem vetoes it. For dyadic \(P\), the mismatch is a nonzero sample in the sheared Rule-90 row \((1+S)^P b=(1+S^P)b\). One finite sign edit is not the same as one finite gap edit, but the block argument transfers the veto without confusing them.

**Research boundary.** This rules out any fixed budget of defective half-gap shift pairs on a long prefix at sublinear-power period, and places a veto in each prescribed logarithmic power band. It does not exclude all terminal collars on a shrinking rank interval or all Gilbreath failures. The fixed-scale atlas's [Farey observer and Lucas shift](https://github.com/eliottcassidy2000/abstract-structures/blob/8410eda12489c793d92ada70be8b480516d6ff90/abstract-concepts/gilbreath-three-unit-odd-failure-two-universal-lucas-witnesses.md) motivated retaining the two physical endpoints instead of re-normalizing each local block independently.
