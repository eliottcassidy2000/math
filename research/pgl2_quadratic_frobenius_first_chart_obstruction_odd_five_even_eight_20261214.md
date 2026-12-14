# Quadratic chart descent first fails at five points over every odd base field

Let s be a prime power, K=F_(s²), and φ(x)=x^s on P¹(K). A projective subset class is obstructed when φ fixes the class but no representative is itself φ-invariant. Class motion and this chart obstruction are different. In particular on F₉ there is **no subset-class motion at any size**, yet **one five-point class is obstructed**.

**Theorem.** For every odd s, the first obstructed size is five, and the exact number of obstructed five-set classes is
$$
 \frac{s+1-2\,\mathbf 1_{s\equiv1\pmod4}}4.
$$
Their chart is repaired by a containing extension exactly when its relative degree over K is even. For even s, no size≤7 is obstructed. Size eight is therefore sharp in the known F₁₆ and F₆₄ examples, and in all even square fields whose quadratic involution restricts to fourth power on F₁₆ or eighth power on F₆₄. This does not assert existence at size eight for the other even fields.

The [four-set descent theorem](https://github.com/eliottcassidy2000/math/blob/68da0518791d2e7eef270505787d0f308e565239/research/pgl2_all_frobenius_fourset_orbit_cycles_and_small_exceptions_20261214.md#stable-four-set-classes-always-have-stable-charts) treats all characteristics and all extension degrees. Here we classify the next size for the quadratic case.

## Which semilinear order can carry an obstructed five-set?

Choose a stabilizing lift T=gφ, and let h=T² have order d in PGL₂(K). When d is odd, T^d is a semilinear involution. It is conjugate to φ (normalize the scalar norm and use finite-field descent), so no obstruction remains.

For odd s and even d, h is semisimple: a nontrivial unipotent has odd order p. Apart from its two eigenpoints over an algebraic closure, all h-orbits have length d. All T-cycles in their complement therefore have length 2d, since squaring an odd cycle cannot produce length d even. A stable five-set must use at least one such cycle, so d=2 and it has one four-cycle and one fixed eigenpoint. The other eigenpoint is then fixed as well. Put the included eigenpoint at infinity and the other at 0, and scale a finite orbit point to 1. The configuration becomes
$$
 X_r=\{\infty,1,-1,r,-r\},\qquad
 T_r(x)=r\,x^s,\qquad r^{s+1}=-1.
$$
Conversely any such r gives this stable configuration; T_r² is x↦−x.

## The linear stabilizer decides the norm obstruction

If r²=−1 then r is actually in F_s: otherwise its quadratic conjugate is −r, making its norm +1. Thus this configuration is rational and descends. These are two parameters when s≡1 mod 4 and none otherwise.

For r²≠−1, any projectivity stabilizing the set and fixing infinity is affine. The mean of the other four sites is zero, so it is a scaling. The only allowed multipliers are ±1: a multiplier ±r would require r²∈{±1,±r}, which is excluded. To decide whether a projectivity can move infinity, compare the projective four-set classes after deleting one point. With u=(r−1)/(r+1), deleting infinity has anharmonic ratio u²; deleting a finite point has one of the two ratios ±u up to anharmonic change. Here u^(s+1)=−1. Neither u=0 nor u=±1 is allowed.

For clarity, the only ways u² can be in the six-transform orbit of ±u under this norm condition are u²+u−1=0 or u²−u−1=0. Indeed u²=u is excluded, and u²=1/u would force u³=1, incompatible with norm −1. The transforms 1−u and u/(u−1) give the two quadratics. The two other transforms give u³−u²+1=0 and u³−u+1=0. Conjugating by u↦−1/u and subtracting gives (u−2)(u+1)=0 or (u+2)(u−1)=0 respectively. The only remaining candidates ±2 require characteristic five and satisfy the quadratics already. Replacing u by −u makes the same check for the second orbit.

Thus, unless r²±4r−1=0, infinity is intrinsic and the linear stabilizer is C₂. Both semilinear lifts then square to the nontrivial scaling −x, so the class is obstructed. In the exceptional quadratic case replace r by −r if necessary to arrange r²+4r−1=0. The projectivity
$$
 x\longmapsto\frac{x+2r-1}{x+1}
$$
cycles infinity, 1, r, −r, −1. Together with −x it generates the full D₁₀ stabilizer: its infinity stabilizer already has exactly two elements, and the orbit of infinity has at most five. The semilinear action preserves its unique C₅. In the normalizer of a 5-cycle in S₅ (the affine group of F₅), the subgroup D₁₀ consists of multipliers ±1. The element induced by T_r has order four, so its entire D₁₀ coset has multiplier 2 or 3 and order four. No lift can be an involution here either. This includes s=3, where r=1+i with i²=−1 gives the unique obstructed five-set class.

## Count the classes and the smallest repair

For the generic C₂ case infinity is intrinsic, so equivalence of normalized configurations identifies parameters exactly by r↦−r and r↦r⁻¹, using the zero mean of each finite four-point part. In the D₁₀ case with r²≠−1 the roots of r²±4r−1, if present, already form one such four-element parameter orbit (one root, its opposite and their reciprocals). They cannot be equivalent to the C₂ case since the stabilizer sizes differ. Hence there are s+1 norm-minus-one parameters, remove the two rational ones precisely at s≡1 mod4, and divide the rest into fours. This proves the count.

Every obstructed lift just described has order four. An involutive chart cannot appear over an odd relative containing extension: the conjugate of Frobenius over the extension would induce one of these lifts over K (its projective part is defined over K since it takes three addresses there to three addresses there), whose order four must divide twice the relative degree. On an even relative extension, the norm of r down to F_s is one, so a multiplicative change of coordinates conjugates x↦r x^s to pure Frobenius. In particular F_(s⁴) is the first repair.

## Why even base fields delay the first possible obstruction

When s is even and h has even order, it is unipotent of order two with one fixed point. Normalize this point to infinity. Then T is an affine semilinear map, and its multiplier has norm one (T² is a nontrivial translation); a scaling puts it in the form x↦x^s+a. Its orbits consist of infinity and finite four-cycles. For sizes at most seven, a nontrivial stable set can only be one four-cycle, possibly with infinity. Translate one point of that cycle to zero. It becomes {0,a,c,a+c} with c=a+a^s∈F_s^*, which φ already preserves as a set. Consequently no size below eight is obstructed.

The known [F₁₆ witness](https://github.com/eliottcassidy2000/math/blob/3a86186ce559f56d6a2323c78681e3b318c048d0/research/grassmann_F16_frobenius_stable_orbit_nonsplit_descent_20261214.md) and [F₆₄ witness](https://github.com/eliottcassidy2000/math/blob/main/research/pgl2_even_field_frobenius_descent_obstruction_uniform_and_asymptotic_20261214.md) stay obstructed on any larger square field whose quadratic map restricts to the same involution on the small field. Every lift still has projective part over that subfield by the three-point test. In contrast, F₄ has no obstruction at any size by three-transitivity and complements.

This finite dichotomy separates **a class that changes** under Frobenius from **a fixed class with no descended chart**. It does not provide a global arithmetic gluing formalism.
