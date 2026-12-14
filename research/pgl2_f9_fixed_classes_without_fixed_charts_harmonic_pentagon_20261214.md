# F9 has one obstructed chart even though no projective class moves

Over F9, quadratic Frobenius fixes every projective subset class. Nonetheless exactly one class lacks a representative fixed by that Frobenius: it has five points and is represented by
({0,1,-1,1+i,-1-i}), where i²=−1. The smallest containing extension that supplies a fixed chart is F81. This is the odd-field counterpart of the [F16 nonsplit chart](https://github.com/eliottcassidy2000/math/blob/3a86186ce559f56d6a2323c78681e3b318c048d0/research/grassmann_F16_frobenius_stable_orbit_nonsplit_descent_20261214.md), but the obstruction is now a split involution as the square of a semilinear return.

## Why only five points can obstruct

Use the [quadratic coset index](https://github.com/eliottcassidy2000/math/blob/8e8dc747f0a547afff07898e8a53aab2653e2462/research/pgl2_quadratic_frobenius_coset_cycle_index_all_fields_20261214.md). A non-pure lift with odd-order square has an odd power that is a semilinear involution, conjugate to pure Frobenius. In q=3 this covers the unipotent-square family; only the three even torus types can witness an obstructed orbit. For an obstructed orbit all coset elements preserving any of its representatives belong to these types; summing their fixed bank counts gives exactly |G| per obstructed orbit by orbit–stabilizer. Hence their contribution bounds the number of obstructions at size s by the coefficient of
[
 	frac14(1+t)^2(1+t^4)^2+
 	frac18(1+t^2)(1+t^4)^2+
 	frac14(1+t^2)(1+t^8).
]
From sizes 0 through 5 the coefficients are 5/8, 1/2, 5/8, 0, 3/4, 1, and the rest follow by complement. Thus only size five is possible and it can contribute at most one.

## The witness and its repair

Pure Frobenius has four fixed points and three pairs. A fixed five-set has either three rational points plus a pair, or one rational point plus two pairs. These forms are complementary. PGL₂(F3) is transitive on banks of the first form: move their missing rational point to infinity, then translations transitively permute the three conjugate pairs, represented by {a+i,a−i} for a∈F3. Write S={0,±1,±i}. The map x↦(1+i)/x identifies S with its complement, so all pure-fixed five-sets give one projective class.

In characteristic three the harmonic cross-ratio class is the singleton {−1}. In the five one-point deletions of S, the determinant test (a−c)(b−d)=−(a−d)(b−c) holds just when the deleted point is 0. For B={0,±1,±(1+i)}, it holds for none of the five deletions in their displayed order. These finite tests use i²=−1, and the harmonic condition is independent of ordering. Thus B is not projectively equivalent to a pure-fixed five-set. Nevertheless T(x)=(1+i)x³ preserves B, fixing 0 and cycling the four others; its square is x↦−x. Over F81 all F9 units are squares, so taking b²=(1+i)^(-1) conjugates T by scaling (x↦bx) to pure Frobenius. This gives the claimed smallest extension since there is no intermediate finite field between F9 and F81.

## Archive transfers

The [local permutation alias](https://github.com/eliottcassidy2000/math/commit/4ebc3fda818ebfdfdf8fbcc23b2f7eb3773a9878) distinguishes a fixed comparison from a marked witness. The [order-nine tournament census](https://github.com/eliottcassidy2000/math/commit/03c05b476204441532af4f32ee9fc64d4b85668b) uses a second register to split objects sharing their first invariant; here the harmonic deletion mark supplies that second register. The [quartic normal-strip audit](https://github.com/eliottcassidy2000/math/commit/94559fd4d21eb6d8dc8173716fe8ff47817e19b1) keeps exceptional coefficient branches separate; the three even-torus rows are the exceptional branches here.
