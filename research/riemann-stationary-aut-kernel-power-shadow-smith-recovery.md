# The actual stationary Aut kernel remembers its whole abelian power shadow

Take odd p and the [multirail stationary kernel](https://github.com/eliottcassidy2000/math/blob/3874b6b4216e01504ba1aedd8943a1c602ef6f38/research/automorphism-tower-stationary-multirail-full-unit-kernel-power-commutator-gap.md) in the form
```
T = ⊕ C_(p^a_i),     K/T = ⟨gT⟩ of order p^L,
gtg⁻¹ = u t,         u=1+p^d, d≥1,
g^(p^L) = w ∈ T.
```
We write T additively and assume the consistency conditions u·w=w and u^(p^L)=1 on T. The whole power-subgroup filtration, not just exponent or abelianization, recovers the cyclic power marks up to the unavoidable isomorphism of the shift coordinates when the shift type T is supplied.

## Each power subgroup is read exactly

For j≥0, a p^j-th power of t g^b has T-part (1+u^b+⋯+(u^b)^(p^j−1))t before reducing powers of g. That sum has valuation exactly j for odd p and u≡1 mod p, by the elementary lifting-the-exponent formula (including the unit 1 case). Thus for every b the possible first components range over p^j T, with no additional congruence. The **set** of powers is already the subgroup
```
K^(p^j) = p^j T · ⟨g^(p^j)⟩.
```
It is characteristic. In particular
```
log_p |K^(p^j)| =
 (L−j) + log_p |p^j T + ⟨w⟩|             if j ≤ L,
 log_p |p^j T + ⟨p^(j−L) w⟩|             if j > L.
```
The first case uses that the image of g^(p^j) modulo T has order p^(L−j) and its first power entering T is w. The second case is already entirely in T.

These are exactly the power-subgroup sizes in the finite abelian shadow
```
E = (Z ⊕ T) / ⟨(p^L, −w)⟩.
```
Consequently the characteristic sequence of sizes from the real, possibly nonabelian K supplies the full Smith type of E. By the [single-ruling inverse Smith decoder](https://github.com/eliottcassidy2000/math/blob/53373230c63275455d1230f56f69faef2d64a69d/research/riemann-fermat-ruling-extension-orbit-from-smith.md) this type together with T determines the Aut(T)-orbit of w modulo p^L T, not just its order. There is no need to choose a named generator in the real K to obtain this orbit. Conversely, replacing w by the same orbit gives an isomorphic presented group: coordinate changes of T commute with the scalar action, and replacing g by tg multiplies t by a geometric sum of valuation L in the relation, so it realizes every change by p^L T.

The total order determines L if T is supplied. The exponent of [K,K]=p^d T determines min(d,max_i a_i), which is all the scalar depth that can act on T. Thus in this scalar-action family the abstract group, plus the abstract type of T, recovers both the acting depth and the normalized power-mark orbit. It does **not** recover literal labels on the input rails, nor does it make T characteristic without further hypotheses. It also does not realize the next ordinary Aut step.

## Why the full filtration is worthwhile

Take p=3, T=C₉⊕C₂₇, d=3 and L=3. The marks w=(1,0) and w'=(0,3) have the same order nine and are fixed by the scalar action (trivial here). The two K have the same total order and exponent, but their power shadows already differ at j=1: w is nonzero modulo 3T, while w' lies in 3T. More generally the power read measures the entire list of recesses rather than only the maximum surviving digit. Nontrivial scalar examples are obtained by adjoining a C_(p^(d+1)) shift direction on which the marks have zero component, with parameters large enough that the two fixed marks still have order nine.

## When even the shift type is not supplied

Let a=max a_i. The iterated commutator subgroups are γ₂(K)=p^dT and γ₃(K)=p^(2d)T, since all commutators come from the scalar action of g and its difference from 1 has valuation d. If a>2d, both are nontrivial and the difference of their logarithmic exponents is exactly d. If moreover every a_i>d, then the invariant factors of γ₂ have precisely the lengths a_i−d (none drops out). Thus the abstract K alone identifies d, the full shift type T, and hence L and the normalized w-orbit in this region. A short shift a_i≤d need not appear in γ₂, so this extra conclusion must not be used there. The lower-central readout is a concrete intrinsic certificate complementing the upper-central and exponent receipts.
