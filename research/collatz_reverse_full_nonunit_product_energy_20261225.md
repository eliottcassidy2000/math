# Full reverse-endpoint product energy: repair the second delay and sum valuation shores
2026-12-25. Extends Hadamard's symbolic unit envelope (Slack 1798209252.513539) and fixed nonunit shore discussion (1798209444.556499), with the weighted selector from [radix-universal delayed identity](https://github.com/eliottcassidy2000/each-problem/commit/153f71598f7506518a4f6a470d9732b3e6aadeab). The exponent coordinate x=z−1 is already unit; this note addresses *literal products of z*, including nonunits.

Let h≥2, q=3^h, m=h+1. The reverse alphabet A={2^t3^(h−t):t=0,...,h}, translated by its zero-residue digit if desired. The terminal deck Z_k is Σ_(i<k) α_i q^i A_i mod q^k, α_i units (the physical α_i=B^(−i−1)). Its digit sums of two unordered choices are unique mod q by lowest differing ternary valuation; the signed nonzero differences are also unique mod q. Let
M0=2m²−m, M*=m²+m−1, S=2(m−1),
λ>0 solve λ²−(M0−S)λ−SM*=0.
Then λ<M0 and λ>m². **Theorem:** the number of ordered quadruples in Z_k satisfying z₁ z₂=z₃ z₄ mod q^k, including zero and all valuations, is O_h(λ^k). The same bound holds for products of x=z−1 and hence for every compatible exponent deck via injection into the unit group. No forward descent inference.

## 1. A shifted unit-tail lemma
Consider Y_l={C+3^L Σ_(i<l) α_i q^i A_i mod 3^L q^l}, where C is a unit and 1≤L≤h. The constant and unit weights may vary arbitrarily. Claim E_mult(Y_l)≤C_h λ^l. The same bound holds when L=0 and C+A_iα_0 consists only of units, by first-digit splitting and the unshifted proof.

Split Y into its m first-digit fibers, then use Fourier L4 Minkowski in the abelian unit group: E_mult(∪F)^(1/4) ≤ Σ E_mult(F)^(1/4). Within each fiber the first noncommon tail digit j of a quadruple is ≥1. This avoids the delay-zero case altogether, at constant cost in h. Pair-product equality at digit j forces the two unordered digit pairs to agree modulo q (linearize at the first split: L+hj≥h, so quadratic terms lie beyond that digit). Swap the middle labels to write
d'=u d, d=T₂−T₀, d'=T₃−T₁, u=y₁/y₀,
with v3(u−1)=L+hj+e, 0≤e<h, and v3(d)≥h(j+1). Here T denotes the unshifted tail. The block delay J=floor(v3(u−1)/h) is j or j+1. Fix the first j+2 tail digits; the shared first j cost m^j, the extra two cost only a constant depending on h.

**Causal correction:** do not automatically discard the multiplier variation when J=j+1. At a later source s≥j+2, in
Δ[(u−1)d]=(u−1)Δd+dΔu+ΔuΔd,
the first term contributes its nonzero coefficient c at target digit s+J. The second has valuation ≥L+hs+h(j+1)≥h(s+J), so can also contribute at that target if J=j+1. The third has valuation ≥L+2hs≥h(s+J+1), hence does not. Higher-order denominator changes and replacement of u by 1 in Δu have larger valuation by at least one block (j≥1). The two possible contributions at the target therefore have precisely the form
c d_s + c' x_s (mod q), x_s=T₁,s−T₀,s,
with c≠0 and c' arbitrary, after the unit-weight normalization. Both coefficients are fixed by earlier digits (only precision through block J+1 for u and the first j+2 blocks for d is needed). No earlier target depends on the source. This is the same delayed causal frontier as the unit proof, but with two signed source registers.

Freeze the actual representative of the forced residue Δ=d'_s−d_s at each digit using the weighted selector: if f(Δ)=Σ_d w(d)w(d+Δ), choose with probability f(Δ)/M(δ), δ=Δ mod q, M(δ)=Σ_{Δ≡δ}f(Δ), and reweight by M/f. This makes the actual Δ digits unique at each source on a frozen selector tape, and averaging recovers the original count. For δ≠0 the row mass is at most M*, regardless of the extra x_s term; use the two-level potential V(0)=1,V(δ≠0)=β=M*/λ≤1.

At δ=0, Δ=0 exactly since all differences are unique mod q. If d_s≠0 then d'_s=d_s forces the identical ordered pair of digits, so x_s=0; weight is one for each nonzero signed d_s. There are S unit differences, and c d_s≠0 for these. If d_s=0 then both pairs are equal internally; relative difference x_s can be arbitrary with weights w(x), total mass m². Target offset z=0 loses at least S from the zero-target mass because of the unit d_s. If z≠0, among the d_s=0 configurations x_s=0 loses mass m, and for each opposite pair ±x of nonzero signed differences at least one cannot solve z+c'x=0: q is odd, so simultaneous solutions would force z=0. This loses an additional m(m−1)/2, giving at least m+m(m−1)/2≥S. Therefore the zero row with the extra delay register has cost ≤M0−S(1−β)=λ, exactly the previous bound. Every nonzero row costs ≤M*=λβ. No independence of offsets is assumed.

Reverse-sum the delayed frontier, with J chains, using that potential. The initial cost per chain is ≤M0/λ times λ^length; the initial m^j prefix is summable since mM0<λ² (directly λ>m² and M0<2m², m≥3). The extra chain if J=j+1 and the extra fixed digit contribute only a constant. This proves the shifted lemma for all L; it also explains why merely ignoring the second term would not prove it.

## 2. Sum every valuation shore without losing the exponential rate
Write N=hk. For t<N, let Z(t) be the residues with exact v3(z)=t. Put a=floor(t/h). The first a full blocks are forced by z≡0 mod q^a (digit coding is injective); the next block has at most m choices. Thus |Z(t)|≤C_h m^(k−a−1). After fixing this next block, y=z/3^t has form C+3^L tail as above, L=h(a+1)−t in [1,h], with tail length k−a−1. The zero residue t=N has multiplicity at most one.

For product valuation V=t+s<N, put b=floor(s/h). Work in the unit group modulo 3^(N−V), and let F_t^V denote projection of the normalized t-shore to this group, counting multiplicities. The number of usable full tail blocks at this precision is
l=max(0, floor((N−V−L)/h))=max(0,k−a−1−ceil(s/h)).
If N−V<L the whole tail disappears. Each projected lower-block residue has at most m^ceil(s/h) lifts, up to constants for the first block and partial precision. Therefore the shifted lemma at depth l, the projection to the lower full-block precision, and Fourier Minkowski over at most m first-block fibers give the weighted energy bound
E(F_t^V)≤C_h m^(4b) λ^(k−a−b).
Here all rounding factors were absorbed into C_h. This is simply an upper bound: extra partial precision only reduces the number of equality quadruples. The analogous bound for F_s^V exchanges a,b.

The pair product multiplicity at valuation V is Σ_(t+s=V) F_t^V*F_s^V in that unit group. Fourier Cauchy-Schwarz gives
||F_t^V*F_s^V||₂ ≤ [E(F_t^V) E(F_s^V)]^(1/4)
≤ C_h λ^(k/2) (m/√λ)^(a+b).
Since a+b is floor(V/h) or one less, the squared norm summed over V<N is ≤C_h λ^k Σ_(V≥0)(V+1)²(m²/λ)^floor(V/h), which converges. This retains matching product valuations before applying a triangle bound; treating all nonunits as group elements would be invalid.

Finally products of valuation ≥N all equal zero. There are at most O_h(k m^k) ordered such pairs by the shore-size bound (sum over a+b≥k−1); their squared contribution is O_h(k²m^(2k))=O_h(λ^k) since λ>m². Thus every valuation, including zero, has been accounted for.

## 3. Exponent-coordinate distinction
In Shannon's exponent census the powers are x=a^(u+2j)=z−1, not powers of z. All allowed z are 0 or 2 mod3, so all x are units. First-digit fibers plus the unshifted unit proof and L4 Minkowski already give O_h(λ^k) energy for the entire x-deck; its exponent index subsets inject via LTE. The shifted-tail and valuation ledger above are additional information for literal z products. They are not needed merely to translate exponent sums.

Archive roots: [weighted reverse cover](https://github.com/eliottcassidy2000/math/commit/89dc7fcc8420050cad68671b93e579b9ee3406e5), [Witt norm lift](https://github.com/eliottcassidy2000/math/commit/7d29c6abea7e5dd2bed85a31b1e5a690aa3ab6e3), [octal second-lag register](https://github.com/eliottcassidy2000/math/commit/5415068958e118aea203c0075eea422cbabc7c56). This is a concrete use of additive valuation strata to control a multiplicative semigroup, rather than an absolute-shtuka identification.
