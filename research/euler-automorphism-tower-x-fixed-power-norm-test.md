# The X-fixed order test sees the bank norm plus one explicit correction

Use the [X-fixed subgroup reduction](./gauss-automorphism-tower-actual-x-seam-extension-splits.md). Fix a liftable middle element η of order q and an X-fixed compatible representative d. Its q-th power is an invisible bank correction h₀, in K₀=Hom(V,W). Let B be the induced action on E₀=V⊕<x>, written B(v)=Jv+ell(v)x and B(x)=x. Let A be the forced action on W. Both satisfy their q-th power identities. Then an order-preserving representative exists if and only if
```
h₀ ∈ im(N₀) + im(R),
N₀(k)(v) = Σ_(i=0)^(q−1) A^i k(J^(-i)v),
R(w)(v)  = Σ_(i=0)^(q−1) A^i w (ell Σ_(j=1)^i J^(-j))(v),
```
where k ranges over Hom(V,W) and w ranges over the kernel of Σ_{i=0}^{q−1} A^i on W. For order-preserving representatives that themselves fix X, omit R. Thus the possible advantage of allowing a nonzero X evaluation is controlled by just one explicit map on a two-dimensional space. This does not assert any h₀ is nonzero, or classify which middle elements lift.

Proof: the full kernel K is additively Hom(E₀,W), and conjugation by the chosen representative acts by h↦A h B⁻¹. If h=(k,w) denotes its restrictions to V and x, the q-th power of (I+h)d equals d^q plus the norm Σ_{i=0}^{q−1} A^i h B^(−i) in K. Since B^(−i)v=J^(−i)v+(ell Σ_{j=1}^i J^(−j))(v)x, this norm has bank component N₀(k)+R(w). On x its component is Σ A^i w; thus in general impose the additional linear condition Σ A^i w=0. In this model dim W=2 and A fixes z, so A=I or the unique nonidentity transvection; the condition can be read without any group search. With h restricted to K₀, w=0 automatically. The exact unmarked test is therefore the displayed image criterion with R restricted to ker(Σ A^i).

For q odd every liftable η has an order-preserving X-fixed representative: h₀ is fixed by conjugation by d, so N₀(h₀)=h₀ in characteristic two. For an involution (q=2) with A=J=I, the bank norm is zero and R(w)=w·ell, with no extra condition. A pure V→x component can therefore cancel exactly the two-dimensional space W⊗<ell> of potential bank obstructions, while an X-fixed correction cannot change the square at all. This is a precise instance where the X gauge splits over each middle map but still affects the order test.
