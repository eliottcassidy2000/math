# When two separately normalized Project 11 packets still determine their relative scale

**PROVED in the field-valued marked division model.** [Shifted quotient inversion](https://github.com/eliottcassidy2000/math/blob/73648ca3a88c1972f2eb3fe2064d02334946d6b9/research/project11_separate_shifted_quotient_jets_reconstruct_common_pivot.md) and the [independent source trace](https://github.com/eliottcassidy2000/math/blob/ae3434b6c9f11423f419468096d6c632a41dfbb4/research/project11_two_quotient_charts_reconstruct_auxiliary_pivot_20261215.md) recover the shared pivot if the two packet scales are retained. The degree cap sometimes recovers their relative scale *even if the reader dropped it*. This note states exactly when. No rational lift or geometric reconstruction follows.

Strip the two known axis factors of the pivot, and let H have degree <=d in y=Y/X. Invert the two quotient packets separately and keep their Taylor jets up to nonzero scalar. Take left length a>=1 and right length b>=1, with a+b>d. Denote representative unit jets by A(y) modulo y^a and B(y+1) modulo (y+1)^b. In the remainder space of degree <a+b let U be the CRT lift of (A,0) and V the lift of (0,B). Such lifts exist over every field since the axes differ by a unit. Every candidate with the two given projective jets and cap d is exactly
```
H = αU + βV          with α,β nonzero
α[U] + β[V] = 0     in degrees d+1 through a+b−1.
```
If a valid pivot exists, either the two displayed high tails are both zero or both nonzero and proportional. In the nonzero case one coordinate of their proportionality suffices to read the exact relative scale β/α; the other coordinates are consistency checks. In the zero case every nonzero ratio is accepted by the same cap (there may be only one such ratio in F₂). The individual tails, not the tail of a mistakenly shared quotient, are the required observables.

## Size of the exceptional locus

For an actual H with unit endpoint values, write U and V for its *unnormalized* two CRT components instead. The failure locus of the test in the space of degree-<=d forms is exactly
```
E = (y+1)^b · K[y]_{<=d−b}  ⊕  y^a · K[y]_{<=d−a}.
```
Negative caps mean the zero space. Indeed the two components have the named zero jets, and they both lie under the cap exactly in the zero-tail case. The sum is direct because a common multiple would have degree at least a+b. Its dimension is max(d−b+1,0)+max(d−a+1,0). If a+b=d+1 there is no high tail and the test is blind everywhere. If a+b>=d+2 then E is proper. In particular with the two maximal source windows a=b=κ+1, relative scale is forced outside E whenever δ−s−t<=2κ; this includes a drop of one from the original top cap, for example due to one known axis factor of h. No inference of forcing is valid at the full cap δ−s−t=2κ+1.

A tiny example shows both cases at the same window and degree: a=b=2, d=2. The pivot H=1 forces a unique relative ratio, since any degree-<=2 form having constant jets at both axes has derivative vanishing at both axes; directly the CRT half of (1,0) has leading term ±2y³, so use characteristic other than 2 for this example. But H=(y+1)^2+y² lies in E with both endpoint values 1. Its two jets stay unchanged as projective jets if the relative weights of those two squares are changed independently. This is not a field-size-independent failure claim: over F₂ the square example's scale set has only one element. The linear criterion above works in all characteristics and uses no derivative simplification.

Compare the [signed Witt chord](https://github.com/eliottcassidy2000/math/blob/10068d4f51f199996321bac12e013cf92f985ad8/research/witt-simultaneous-height-budgets-exact-marked-ray-criterion.md), where an unobserved relation can tie two marks together. Here the missing relation is supplied exactly by vanishing high coefficients, with a computable exceptional subspace. It can recover an internal relative unit but never bounds the shared absolute scalar across primes. The [released two-branch membership proof](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M34862.lean#L96-L107) uses the same h in both calls and does not require this alternative two-packet reconstruction.
