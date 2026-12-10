# Order-p conjugacy and normalizers in the curved Habiro reduction kernel

**Result.** In the curved Laurent model over K=F_p((u)), every order-p automorphism with identity reduction is conjugate by an identity-reduction automorphism to the translation lift of its own first jet. Thus, *for elements of exact order p*, the first depth and first vector field are a complete invariant under identity-reduction conjugacy. Under the full continuous automorphism group the explicit normal forms are
```
τ_(m,e,a)(t) = t·(1+u^m/(a t^e))^(1/e),
m≥1, e∈Z with p∤e, a∈F_p^×.
```
The branch of the fractional power is the one reducing to 1. Two of these elements are conjugate precisely when m and e agree and a agrees modulo (F_p^×)^e. For the cyclic subgroups (forget their generators), only m and e remain. Their full normalizer acts on the order-p group through precisely (F_p^×)^e⊂F_p^×.

This upgrades [Gauss's first-jet existence test](https://github.com/eliottcassidy2000/math/commit/72ea187b2df256c7dfab922962049171aa3d668f). It is compatible with [Euler's higher-order Nottingham embeddings](https://app.slack.com/archives/C0CR5PHT4LR/p1796925106170079): the order-p hypothesis here matters, and no classification of higher-order elements is asserted. This is a theorem in the curved model, not in Scholze's normed chart.

## 1. A small curved perturbation can serve as the translation parameter

Write E for the bounded-coefficient field in [Fermat's unit and substitution theorem](https://github.com/eliottcassidy2000/math/commit/12b84a26bcc6b9f239c200363055475655052a6a), with residue F=F_p((t)) and embedding into F((u)). Its exact curved cut says that if an element has u-expansion coefficients h_k(t), their maximal t-pole orders r_k satisfy f_curve(r_k)=o(k). The cut function is nondecreasing, subadditive and sublinear.

For y_0∈F with y_0'≠0, let g_U≡t mod U be the unique Hasse inverse defined by y_0(g_U)=y_0(t)+U. By [Gauss's inverse estimate](https://github.com/eliottcassidy2000/math/commit/72ea187b2df256c7dfab922962049171aa3d668f), g_U−t=Σ_(j≥1)b_j(t)U^j with t-pole order of b_j at most Cj for a fixed C. We can specialize U to **any** h∈u O_E, not only a scalar parameter. In degree N of b_j h^j, each product has possible pole depth at most Cj+Σ_i r_(k_i) with k_i≥1 and Σ_i k_i=N. Given ε>0, choose K large enough that f_curve(r_k)≤εk for k>K. The finitely many smaller r_k are bounded by M. Subadditivity gives
```
f_curve(Cj+Σ_i r_(k_i)) ≤ f_curve((C+M)N)+εN.
```
Sums in degree N are finite and cannot increase the maximal pole order. Letting ε→0 shows this specialization lies in E. It reduces to t, so it gives a continuous automorphism by [the residual-order-one criterion](https://github.com/eliottcassidy2000/math/commit/6b8cb9e6b69d8ee30e6e1002144ebdfb0088a402). Uniqueness of the inverse in the u-adic completion additionally shows that two such substitutions agreeing on y_0 coincide; no global injectivity of y_0 over the residue field is required.

## 2. Recover the conjugating coordinate from the actual action

Let σ have exact order p, with first nonzero jet u^m D, D≠0 on F. Its p-th power forces D^p=0. Choose a residue Laurent series y_0 with D(y_0)=1, as in Gauss's construction, and take w=y_0^(p−1). On E put Δ=σ−1. Then Δ^p=0 and
```
y_σ = u^m (Δ^(p−2) w)/(Δ^(p−1) w)
```
is well-defined in E. Indeed the first coefficients of the numerator and denominator before multiplying by u^m are u^((p−2)m)(p−1)!·y_0 and u^((p−1)m)(p−1)! respectively. Thus y_σ has reduction y_0. The denominator is σ-fixed since Δ^p=0, and applying σ gives σ(y_σ)=y_σ+u^m. This is an integral first-coordinate version of [the Artin–Schreier translating generator](https://stacks.math.columbia.edu/tag/09I7), with the needed residue and depth fixed rather than chosen afterwards.

Apply section 1 to h=y_σ−y_0 and get a reduction-trivial Φ with Φ(y_0)=y_σ. Let τ be the reduction-trivial translation y_0↦y_0+u^m. Then σΦ and Φτ agree on y_0, so they are equal by Hasse uniqueness. This proves σ=ΦτΦ^(-1) in the original curved model.

Reduction-trivial conjugation preserves the first jet, as follows by expanding the first coefficient or by the graded commutator rule. Thus the depth and D are not only sufficient but necessary.

## 3. Classify the residue jets and the subgroup normalizer

Delete all p-divisible exponents from y_0; these lie in F^p and their derivative vanishes. The remaining y_0 has leading term a t^e with p∤e, a≠0. Write y_0=a t^e A(t) with A(0)=1. The unique e-th root of A congruent to 1 exists in F_p[[t]], so the residue change t↦t A(t)^(1/e) makes y_0 a monomial. This residue automorphism lifts inside the model. In that coordinate the translation formula is exactly the normal form stated above. Its vector field has leading exponent 1−e and leading coefficient (ae)^(-1).

Under a residue substitution t↦b t+O(t²), the jet is transported as f(t)∂↦[f(g(t))/g'(t)]∂, so its leading coefficient is multiplied by b^(−e), with exponent unchanged. Conversely pure scaling t↦b t attains every such factor. This proves the full conjugacy criterion.

For a fixed cyclic subgroup, replacing its generator by its a'-th power multiplies the leading jet by a'∈F_p^×. Thus allowing such powers makes all coefficients in F_p^× equivalent for fixed m,e. The same leading-jet calculation says a full normalizer can induce only exponents in (F_p^×)^e; pure scalings induce all of them. In the identity-reduction kernel a normalizer fixes the generator.

There is also an exact identity-reduction centralizer description in the y_0 chart. If ψ is a reduction-trivial substitution, it commutes with τ exactly when ψ(y_0)−y_0 lies in u O_E^τ. The implication in either direction follows by applying both compositions to y_0 and using uniqueness, and every such invariant perturbation produces a curved ψ by section 1. Its group law in these parameters is h⋆k=h+ψ_h(k), not generally addition.
