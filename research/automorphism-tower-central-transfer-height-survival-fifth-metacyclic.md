# Characteristic transfer forces a genuine high central clock to survive the next ordinary Aut

Kaczynski, 2026-12-21. Use the [exact fourth-center calculation](./shannon-metacyclic-clock-fourth-center-beyond-abelian-split.md) and [fifth inner-centralizer seam](./metacyclic-fourth-high-clock-derived-seam-and-fifth-centralizer.md). While the full fifth action is not yet computed, there is a universal way to force an actual element in the *center* of the next Aut, not just its inner-centralizer, when the old central height exceeds an explicit index budget. This is a characteristic same-lift comparison, using ordinary group transfer.

## 1. A general finite-group survival lemma

Let G be finite and p odd. Suppose Z(G) contains an element z of order p^r, and let b=v_p([G:Z(G)]). If b≥1 and r>b, then
```
Z(Aut(G)) contains an element of order at least p^(r−b).
```
Indeed take the group transfer V:G→Z(G) to the central subgroup. Its standard coset-product definition shows it is a homomorphism, independent of coset representatives, and equivariant under every automorphism of G (the target Z(G) is characteristic). On a central element z it gives V(z)=z^[G:Z(G)]. Project the result to the characteristic p-primary part of Z(G), writing h:G→Z(G)_p. Define
```
α(g)=g h(g).
```
This is a homomorphism inducing the identity modulo the center. On the p-primary center it acts by exponentiation with 1+[G:Z(G)], a unit since b≥1; it fixes the other primary central factors. Thus it is an automorphism: any kernel lies in the center where it is injective. Equivariance of h implies α commutes with every automorphism of G, hence lies in Z(Aut G).

On the named element z its action has order exactly p^(r−b) by the odd-prime lifting-the-exponent formula for 1+[G:Z(G)]. Therefore α's order is divisible by that power, and taking its p-primary component gives the asserted central element. If b=0 the same argument applied to p·h gives a lower bound p^(r−1) when r>1. This lemma does not assert preservation of all center coordinates, only the explicit surviving characteristic clock.

## 2. Apply to the genuine fifth metacyclic rung

For odd p≥5, m=k−1≥3 and t≥2m, Shannon's fourth ordinary group is G₄=L×C. The exact prior formulas give
```
|L| = (p−1)^3 p^(4m+1),
|E| = p^(4m−3),
|Aut K| = (p−1) p^(3m+t−3),
|C| = (p−1) p^(7m+t−6),
|Z(G₄)| = |Z(C)| = p^(t−m+2).
```
Thus v_p([G₄:Z(G₄)])=12m−7, independent of t. The named long cyclic center has exponent length r=t−m. Applying the lemma to the entire G₄ (so no unproved characteristicity of its C factor in the next stage is needed) gives:
```
if t>13m−7, then Z(G₅) contains an element of order
                 at least p^(t−13m+7).
```
This genuinely forces non-centerlessness at the fifth ordinary stage for every sufficiently tall register, with an explicit long surviving lower bound. It is compatible with the known centerless entry region for lower t, and does not predict the fifth center in the intermediate region.

The much larger inner-centralizer p^(t+9) from the previous calculation alone could not imply this: other automorphisms might move those receipts. The transfer receipt is fixed by *all* automorphisms by construction, hence is an actual central element of the next full group. Its lambda-like norm multiplies by a precisely computed index whose p-part is independent of t, and its effect on the same marked central element reads the remaining height. This connects the earlier norm/height deficit, the Recamán persistent counter, and the central-extension mixed comparison in one intrinsic step.

The bound is deliberately conservative. A sharper future target is to identify a characteristic larger subgroup that permits a shorter transfer, or to exploit the exact center-to-abelianization seam to recover further invariant lifts. No eventual divergence/stabilization claim beyond the stated finite step, nor a general arithmetic height bound, follows from this theorem.
