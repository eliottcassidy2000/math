# The scalar-stability limit has a sharp two-sided modulus

This is a source-level continuation of the [same-carrier localization trace](https://github.com/eliottcassidy2000/absolute-shtuka/blob/45cc3304fe7e58496d2778064e4c997b7d9b63d7/research/heraclitus-original-localization-keeps-carriers-and-forces-saturation.md). It is about closure **inside one measured submodule system**, not descent between primes.

## Original dependency and reading edition

- [Original M49235, lines 67–76](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M49235.lean#L67-L76): `w554105` pulls back the measured system along scalar restriction. Its map/comap identity is transported using `w697544`, `w555008`, `w815345`.
- [Original M49235, lines 78–93](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M49235.lean#L78-L93): `w426086` uses graph-admissible scalar multiplication, map/comap adjunction, antitonicity in the second argument, monotonicity in the first, and the directed triangle inequality. Only the final step uses strictness.
- [Original M49235, lines 95–110](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M49235.lean#L95-L110): `w992301` uses this same closure proof on both ambient monotone limits; `w025276` makes the limit into an admissible S-submodule on the original underlying set.
- [Reading edition, lines 73–116](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/8e2ccc599a3c57fd94fcc6dfe50b3b353cc9c50a/Edition/P/Auxiliary/S/ScalarExtensionOfDimensionTheories.lean#L73-L116): `extended_isMeasuredSystem`, `smul_mem_of_tendsto_rel`, and `isStrictCompleteFinite_restrict`, respectively. The edition main matched that pin at the check. This is an exact textual crosswalk, not a new Lean build.

## Quantitative extraction

Write r(X,Y) for directed relative size, d(X,Y)=r(X,Y)+r(Y,X), and δ_f(X)=r(fX,X) for an endomorphism with admissible graph. The original proof gives, even before a limit is taken,

    δ_f(B) ≤ δ_f(A) + d(A,B).

Indeed the map/comap identity implies r(fB,fA)=r(B,f⁻¹(fA))≤r(B,A), since A⊆f⁻¹(fA). Apply the directed triangle inequality through fA and A. Exchanging A and B makes δ_f 1-Lipschitz. If all A are f-stable, their defects are zero; convergence and strictness give fB⊆B. Since the upper bound d(A,B) is independent of the scalar, it bounds the supremum of the defects over all scalars simultaneously.

Neither one-sided term can be dropped. In ordinary rank over Q, with basis e1,e2,e3,e4, let f exchange e1 and e2 and fix e3,e4. Take B=span(e1,e3). Its defect is 1. Taking the stable A=span(e3) kills r(A,B), and taking the stable A=span(e1,e2,e3) kills r(B,A). In both cases d(A,B)=1, also proving the Lipschitz constant is sharp. These rank examples test the extracted statement separately.

## Finite registration stress test: one nearly stable generator, a large repair

On Q^(2m) let T rotate the standard basis one step, and let B occupy the first m coordinate positions. In the rank metric, δ_T(B)=1. For j=0,…,m, δ_(T^j)(B)=j by intersection of two shifted intervals. Thus the distance to the family of exact T-stable subspaces is **exactly m**: a stable A is stable under T^m, so the extracted inequality gives d(A,B)≥m, and A=0 attains it. The lower bound includes non-coordinate A; no averaging or enumeration is needed.

More generally a linear combination of T^0,…,T^k for k≤m maps B into its union with at most k extra coordinates. After normalizing by 2m every bounded list of bounded-degree polynomial tests therefore tends uniformly to zero as m grows, but the normalized nearest stable distance stays 1/2. This rules out a dimension-independent repair guarantee based solely on bounded powers or polynomials in a registered generator. It does not contradict the original completeness theorem, which takes distance to actual stable approximants in a *fixed* ambient system. Nor does it supply Frobenius descent, a lattice height bound, or the unpublished definition.
