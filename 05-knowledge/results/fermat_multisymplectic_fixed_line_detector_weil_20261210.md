# Fixed-line coefficient detectors for a higher-rank central extension

**Status:** PROVED for a specified coefficient class on the cyclic-center quotient. This does not classify arbitrary modules of a product group, and does not assert Habiro survival.

The [single-pair detector](fermat_heisenberg_minimal_nonscalar_detector_20261210.md) has a two-dimensional exception at 3. The exception does not carry over to a cyclic-center extension with two or more active symplectic pairs, within the following natural class of coefficient modules.

Let k=F_ℓ with ℓ odd, and let 1→Z→P→E→1 be a central extension with Z=C_ℓ and E elementary abelian. Its extension class is a purely alternating class ω∈Λ²E*, of rank 2s, s≥2. For instance quotient a product of Heisenberg groups by the kernel of a nonzero central functional; s is the number of its nonzero coordinate weights. Consider a coefficient module V pulled back from E, with a distinguished line kw and with both kw and V/kw trivial as E-modules. Require a class restricting to w·βu in H²(Z,V), where u generates H¹(Z,k). The minimum dimension in this class is **2s+1 for every odd ℓ**, including 3.

## The exact obstruction

Let W⊆E* be the span of the components of the extension 0→kw→V→k^d→0, where d=dim V−1. The long exact sequence says that the kernel of H^j(E,k)→H^j(E,V) is W·H^(j−1)(E,k): the preceding connecting map is cup with the vector of extension classes.

As in the [central transgression formula](https://arxiv.org/abs/0711.4834), d₂(u)=ω, d₂(βu)=0 and d₃(βu)=βω up to sign. With coefficients, naturality gives d₂(w·βu)=0; its d₃ is the image of βω in
```
H³(E,V) / (ω H¹(E,V)).
```
There are no other differentials out of (0,2) and no incoming ones. The quotient by ωH¹(E,V) is the place where the rank-two exception at ℓ=3 can appear for one pair.

Suppose the obstruction vanishes. Then the image of βω in H³(E,V) equals ω times a class α∈H¹(E,V). Project to the trivial quotient k^d. The image of βω there is zero, so ω∧ᾱ=0 in Λ³E*⊗k^d. Wedge by ω on E* is injective for s≥2. In a symplectic basis, for each coefficient of a one-form choose an active pair different from that coefficient's pair; the monomial given by that full pair and the chosen basis covector occurs from no other coefficient. The same argument treats radical covectors. Hence ᾱ=0, and exactness shows that α comes from a scalar class ξ∈H¹(E,k). It follows that βω−ωξ belongs to W·H²(E,k).

Now use the direct decomposition
```
H³(E,k) = Λ³E* ⊕ (E* ⊗ βE*).
```
The mixed component of W·H² is exactly W⊗βE*, whereas ωξ is pure exterior. In symplectic coordinates βω is a sum of x_i⊗βy_i and y_i⊗βx_i with opposite signs. Its image in (E*/W)⊗βE* vanishes precisely when W contains all 2s active covectors. In particular d≥2s.

Conversely take V of dimension 2s+1 with one basis vector a_i per active covector and set g·a_i=a_i+χ_i(g)w, g·w=w. Then W contains the active covectors, so βω already maps to zero before the d₂ quotient. The edge map gives the required class. The condition is exact for this module type: the detector exists if and only if W contains the active covectors. Unlike in the one-pair case, wedge injectivity makes the d₂ correction unable to remove a mixed obstruction. This is a finite-source calculation for a chosen quotient, not a lower bound for detectors with nontrivial center action or with more complicated filtrations. It complements the distinct [single-orbit permutation cost](https://app.slack.com/archives/C0CR5PHT4LR/p1796906350505579).
