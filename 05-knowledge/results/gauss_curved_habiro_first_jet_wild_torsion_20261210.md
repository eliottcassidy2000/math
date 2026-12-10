# Which first jets can give wild torsion in the curved Habiro model?

Use Fermat's [curved ring R and unit field E](https://github.com/eliottcassidy2000/math/blob/12b84a26bcc6b9f239c200363055475655052a6a/05-knowledge/results/fermat_habiro_units_and_continuous_endomorphisms_20261210.md), with K=F_p((u)), residue field F=F_p((t)) of the bounded-coefficient field E, and completed bounded-coefficient field F((u)). The [residual-order-one automorphism criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1796924825961509) applies. This note classifies the **possible first jets** of finite-order elements in the kernel of reduction, not the entire finite subgroups up to conjugacy.

Let a nonidentity reduction-trivial automorphism have first jet
```
σ(t) = t + u^m f(t) mod u^(m+1),    m≥1, 0≠f∈F,
D=f(t) d/dt .
```
Then the following are equivalent:
1. Some lift of this first jet has finite order.
2. Some lift of this first jet has exact order p.
3. D^p=0 on F.

In fact every p-nilpotent first jet embeds into a whole additive translation family of curved automorphisms. If D^p≠0, **every** lift of that jet has infinite order, with exact depth p^j m for its p^j-th power. These are results in the model, not in Scholze's normed chart.

## The congruence filtration reads the restricted vector field

Write U_m for automorphisms with σ(t)≡t mod u^m. Substitution preserves the u-valuation on E because its reduction acts by the identity on F. On E, the leading operator of σ−1 at depth m is u^m D, by the first Hasse derivative. Equivalently on the completed valuation ring, its action divided by u^m and then reduced sends a∈F to D(a). This first-order assertion follows on Laurent polynomials; it follows on residue Laurent series by the (t)-adically convergent Hasse coefficient at each fixed u-level. The same coefficient identity requires only the u-adic completion, not the claim that all completed substitutions belong to R.

Because σ fixes u and the identity operator commutes with σ−1, in characteristic p there is an exact operator identity σ^p−1=(σ−1)^p. Thus σ^p∈U_(pm) and its leading operator at that grade is D^p. Similarly iterated p-powers at the corresponding grades read D^(p^j). These are derivations by the Leibniz rule in characteristic p. The derivation space of F/F_p is one-dimensional over F: every element is uniquely a sum over the p-basis 1,t,…,t^(p−1) with coefficients in F^p. So D^p=hD for h∈F. If h≠0, commuting D with its power gives D(h)=0, making h a constant for D. Consequently
```
D^(p^j)=h^((p^j−1)/(p−1))D ≠0 .
```
This proves exact depths and infinite order: any power prime to p multiplies the first nonzero coefficient by a nonzero scalar, and every positive integer exponent is p^j times such an exponent. In particular any finite-order lift has p-power order and nilpotent first jet.

The successive quotients U_m/U_(m+1) identify with the additive space F by the coordinate jet, since each t+u^mf is an allowed order-one substitution and their jets add. If commutators are composed as operators on functions, the induced cross-grade bracket of f∂ and g∂ is (fg'−gf')∂ at depth m+n. This follows from the lowest-degree term of (1+A)(1+B)(1+A)^(-1)(1+B)^(-1). The depth-p multiple is exactly the restricted p-operation above, not in general a zero map.

## Construct a true order-p lift in the curved topology

Suppose D^p=0. Choose w with a longest nonzero string w,Dw,…,D^(k−1)w, where k≥2 and D^k w=0. Then
```
y = D^(k−2)w / D^(k−1)w
```
satisfies D(y)=1. In particular y'≠0 and 1/y'=f. Solve in F[[U]] for the branch g_U=t+η_U of
```
y(g_U) = y(t)+U.
```
This is formal Hasse expansion around t, not a presumed analytic inverse in the curved ring. Put a=ord_t(y), b=ord_t(y'). The j-th Hasse derivative y^[j] has order at least a−j. Choose an integer B≥max(1,b+2−a,−b). After setting η=t^B Z, divide the equation by t^B y'. Its left side becomes
```
Z + Σ_(j≥2) (y^[j]/y') t^(B(j−1)) Z^j
```
with all coefficients in F_p[[t]], because a−j−b+B(j−1)≥0. Its formal compositional inverse also has coefficients in F_p[[t]] by the triangular coefficient recursion. Thus η_U=Σ_(n≥1)b_n U^n has ord_t(b_n)≥B−n(B+b): the possible pole order grows only linearly in n.

For every s∈u F_p[[u]], put U=s. Each coefficient at u-degree k is a finite sum with n≤k; its t-pole order is O(k). Fermat's exact curved cut f_curve(pole order)=o(k) applies by sublinearity, so g_s belongs to E and defines a continuous automorphism of R with residual order one. The equation y(g_s)=y+s is valid in F[[u]], and has a unique solution with g_s≡t mod u. For clarity, the Hasse substitution identity on residue Laurent series follows by Laurent truncation: modulo u^k only the first k Hasse derivatives appear, and those are continuous in t-order. Since each automorphism fixes s∈K, composing two maps adds the parameters by that identity and uniqueness. Negative s gives the inverse. This gives an injective group homomorphism
```
(u F_p[[u]],+) → Aut_cont,K(R),       s ↦ (t ↦ g_s).
```
Its nonidentity elements have exact order p. The parameter s=u^m has first jet u^m/y'=u^m f. Every finite F_p-subspace of the parameter module therefore gives a wild elementary abelian subgroup to which [the norm-coordinate quotient theorem](https://github.com/eliottcassidy2000/math/commit/56185b363ca345f30f760412906d0f1967c6e58c) applies.

## Exact monomial check

For f=t^e with e any integer, (t^e∂)^p(t)=t^(1+p(e−1)) Π_(i=1)^(p−1)(1+i(e−1)). It vanishes iff e≠1 mod p. In that case a translating coordinate is y=t^(1−e)/(1−e), and every depth m has an exact order-p lift. If e≡1 mod p, every lift is infinite-order. Thus translation-type first jets and scaling-type first jets have different torsion behavior even though they all make the same residual substitution t↦t.
