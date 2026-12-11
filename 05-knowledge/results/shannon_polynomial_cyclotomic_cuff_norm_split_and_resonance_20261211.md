# Polynomial cyclotomic cuffs: two evaluations govern two different seams

This extends [Fermat’s rank-p unit calculation](https://github.com/eliottcassidy2000/math/commit/b949c63bde59b58d2b6a62723e9ccc795b35acae) and uses [Euclid’s stationary Smith blocks](https://github.com/eliottcassidy2000/math/commit/8f537a69b015e766ddb50f9e9333f8b23a1b3dc2) for a repeated return. Let p be odd, K_n=Q_p(ζ_(p^n)), U_n its principal units, γ a cyclotomic generator with χ(γ)=b∈1+pZ_p and v_p(b−1)=1. Put X=γ−1, Λ=Z_p[[X]] and let P(X) be any monic distinguished polynomial of degree d≥1. Work additively on these pro-p unit modules and set C_n(P)=U_n/P(X)U_n. Let V_n=ker N_(K_n/Q_p) on U_n.

## Full norm law, not just stable images

There is a canonical split, as Z_p[G_n]-modules,
```
    C_n(P) = (V_n/PV_n) ⊕ Z_p/(P(0)).
```
The scalar factor is trivial under G_n; a relative norm from m to n acts on it by p^(m−n), and acts onto the first factor. In particular, with t=v_p(P(0)) including t=∞ when P(0)=0, the norm image has index p^min(m−n,t). It stabilizes after exactly t levels if t is finite. If P(0)=0 it never stabilizes at a finite level, though the intersection of all its images is still V_n/PV_n.

Proof. By local cyclotomic norm reciprocity, the absolute image of principal units is 1+p^n Z_p. The norm of a base principal unit u∈1+pZ_p is u^((p−1)p^(n−1)), a bijection onto that image by the p-adic logarithm. Thus the absolute norm sequence splits *inside the units* by the unique base-unit root of the norm. It is G_n-equivariant since base units are fixed. A relative norm multiplies the logarithm of the base root by p^(m−n). For the other summand, relative norm U_m→U_n contains all V_n by norm reciprocity; each preimage of a member of V_n itself has absolute norm one, so V_m→V_n is onto. This yields the split and the exact index under P without an abstract invariant-factor argument.

The dyadic scalar splitting is genuinely different. At p=2 and n≥2 the absolute principal-unit norm image is 1+2^n Z_2, but the norm of the G_n-fixed units 1+2Z_2 is only 1+2^(n+1)Z_2: write a base unit as ±u with u∈1+4Z_2 and raise to 2^(n−1). Therefore the full dyadic norm sequence has no G_n-equivariant scalar section. This does not assert that every quotient P preserves that obstruction.

## Explicit finite formulas and the inverse limit

Set R_n=Λ/((1+X)^(p^(n−1))−1) and S_n=((1+X)^(p^(n−1))−1)/X, with S_1=1. Put Δ=(Z/p)×. The norm-compatible decomposition of V_n from the [Coleman sequence, as in Maksoud Prop. 2.1.2](https://arxiv.org/abs/2103.06864), used in the affine Fermat case, does not depend on P. Its trivial Δ-component is Λ/(S_n); each nontrivial character contributes R_n; and the cyclotomic Δ-character has additionally the Tate roots μ_(p^n), on which X=b−1. Consequently, as Z_p-modules with the indicated Δ-labels,
```
    V_n/PV_n ≅ Λ/(S_n,P) ⊕ (R_n/(P))^(p−2)
                ⊕ Z_p/(p^n,P(b−1)).
```
The compatibility relies on the same choice of Coleman splitting at infinity. In the trivial character the kernel of the map from R_n to V_n has saturated rank one and the primitive invariant generator is S_n. In the other characters the coinvariant map agrees in both its rational rank and its torsion, so is an isomorphism. These are the same underlying unit comparisons used in the affine case; P is applied only after making them.

Let U_∞ be the norm limit. It surjects onto every V_n. By compactness U_∞/P U_∞ ≅ lim_N V_n/PV_n: lift finitely many compatible finite requirements from a highest level and intersect the nested compact nonempty sets of lifts. The same argument with witnesses for P proves the kernel assertion. The constant norm factors have zero inverse limit, because iterating multiplies by arbitrarily large powers of p. Therefore
```
    lim_N C_n(P) ≅ (Λ/(P))^(p−1) ⊕ Z_p/(P(b−1)).
```
Weierstrass division gives rank (p−1)d from the first summands. The last summand gives one extra free rank exactly at P(b−1)=0; otherwise it is finite of order p^v_p(P(b−1)). The two evaluations P(0) and P(b−1) govern *different* phenomena: finite norm stabilization versus root resonance. For example, at p=3, b=−2 and P=X(X+3), the norms never stabilize at a finite level (P(0)=0), yet the limit is free of rank 5 (the root resonance P(−3)=0).

For the literal repeated-return polynomial P=X^d, the stable trivial factor is Euclid's torsion list with v=d and k=n−1, i.e. the stationary calculation one coefficient longer. The p−2 nontrivial free-coefficient components each have one free factor and the stationary torsion list with v=d−1; the extra root factor is Z/p^min(n,d). At p=3,n=2,d=2 this gives V_n/PV_n≅Z_3 ⊕ (Z/3)^3 ⊕ Z/9, while the inverse limit has rank 4 and a Z/9 root factor. These are local integral norm identities, not an assertion about an analytic absolute shtuka or its global sections.
