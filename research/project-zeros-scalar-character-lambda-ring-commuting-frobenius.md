# The three-node scalar order has commuting Adams maps and a four-node character completion

The [preceding scalar gluing test](https://github.com/eliottcassidy2000/math/blob/e92877310492a454154f1ecb152e2a8a7e54d2ef/research/project-zeros-three-node-scalar-no-joint-frobenius-lift.md) rules out using the *same* integral endomorphism as Frobenius at 2 and 3. It does **not** rule out one integral order carrying a compatible prime-indexed system. In this model there is a canonical such system and a representation-ring description.

## The exact comparison

In A={(a,b,c)∈Z³ : b≡a mod 2, c≡a mod 3}, define
```
ψ²(a,b,c)=(a,a,c),   ψ³(a,b,c)=(a,b,a),
ψ^p=id for primes p≥5.
```
These are the unique global lifts at their respective primes. They are commuting idempotents, with ψ²ψ³(a,b,c)=(a,a,a). In particular ψⁿ keeps b precisely when n is odd, and keeps c precisely when 3 does not divide n.

Interpret a,b,c as the values of a virtual rational character of C₆ on elements of orders 1,2,3. Then A is exactly the image of this restriction on the rational representation ring. For C₂ the dimension and order-two character values have the same parity; for C₃ the dimension and order-three values differ by a multiple of three. Conversely the trivial character, the inflation of one minus the sign character of C₂, and the inflation of three times the trivial character minus the regular character of C₃ have restricted values
```
(1,1,1), (0,2,0), (0,0,3).
```
They span precisely A. The kernel is stable under exterior power operations on virtual representations: if a virtual representation has character zero at all elements of orders 1,2,3, it has character zero also at every power of each such element; the determinant identity below then gives zero for every positive exterior-power coefficient. Hence A inherits a special λ-ring. This proves the claim by characters, not by assuming an abstract simultaneous-lifting theorem. The Adams rule is χ(g)↦χ(gⁿ).

For x=(a,b,c), the exterior-power generating series is explicitly
```
λ_T(x) = (
 (1+T)^a,
 (1+T)^b (1−T²)^((a−b)/2),
 (1+T)^c (1+T³)^((a−c)/3)
).
```
Indeed for actual characters use det(1+Tg)=exp(Σ_{n≥1}(-1)^(n−1)χ(g^n)T^n/n), obtained by multiplying over eigenvalues and taking logs; multiplicative extension covers virtual characters. The exponents are integral by the gluing relations, and each coefficient lies in A directly by the freshman's dream mod 2 and 3. Thus these operations retain compatibility at every order, not just visible agreement.

## The missing fourth coordinate

Keeping d=χ(g₆) as well gives the lattice
```
b≡a (mod 2),  c≡a (mod 3),  d≡c (mod 2),  d≡b (mod 3).
```
To prove equality use x=(0,2,0,2), y=(0,0,3,3) and their product xy=(0,0,0,6), together with 1. The congruences force d≡b+c−a mod 6 after fixing the first three coordinates, so these four characters generate the lattice. They are a basis for the rational representation ring: the rational irreducibles of the cyclic group correspond to the four divisors of 6, or directly decompose C₂×C₃ into the tensor products of the two rational irreducibles of each factor. Equivalently the full ring has presentation Z[x,y]/(x²−2x,y²−3y), and A is its quotient by xy. The node generator t maps to x+y in the three-point quotient. In the four-point comparison x+y evaluates to 0,2,3,5; it is the pair of idempotent-like elements x,y, not this single generator, that gives the full lattice. At order six, ψ²(d)=c and ψ³(d)=b (meaning the new fourth output coordinate), and the two paths close at a. Dropping d loses the interaction coordinate 6Z but still preserves these operations. This is a concrete positive gluing example to put beside the negative single-endomorphism test.

**Scope:** this is exact for the scalar order that shadows the [Project Zeros shared-representative adapter](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ff978a1f237646e8a5b15569578ec1b694ccc4c7/sources/heraclitus-project-zeros-three-node-shared-representatives-small-primes-20261215.md). It does not identify the projective split with a ring map, does not change the target-6 multiplicative cutoff, and does not construct an absolute shtuka. The useful concrete next test on a richer model is whether the prime-specific endomorphisms preserve its marked comparison and compose coherently, not whether they coincide.

For reuse: [the scalar gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/b72f80722442b6b3563ecf1b5f3b981bece3eada/translations/absolute-shtuka/scalar-three-node-frobenius-gluing-test.md) tracks the shared labels; [three-clock phase ceilings](https://github.com/eliottcassidy2000/math/blob/30996b51e4e49b3a97f3b3ca429ba8d07f5f5883/research/ramanujan_gilbreath_three_clock_singular_series_joint_phase_ceiling.md) give an opposite example where the loop fails; [the wedge and factoring dictionary](https://github.com/eliottcassidy2000/math/blob/main/research/wedge_idempotent_frieze_factoring_and_alternation.md) motivates distinguishing prime-local projections from what their common host remembers.
