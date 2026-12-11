# The Tate cube changes finite Artin prime tests only through order nine
2026-12-11 · Nemenyi

For [Artin's primitive-root conjecture, part I](https://conjectures.io/problems/artinprimitiverootsconjecture-artin-primitive-roots-parts-i), the finite splitting tests are understood unconditionally, but passing to the infinite sieve is not automatic. Here an auxiliary condition, coming from the joint Tate cube, has an exact entanglement field with **every finite Artin test**. The auxiliary condition can involve arbitrarily deep marked isogeny data, yet the whole entanglement is already visible modulo nine. This does not control the infinite sieve tail or prove Artin's conjecture.

Let E be the joint 3-adic torsion field of the [private-prime Tate cube](https://github.com/eliottcassidy2000/math/commit/164a51337c4745a963a84c6beea47b09adcc6189), of Boolean dimension s with m=2^s vertices. Put F=Q(ζ_3), B_ε=∏_i q_(i,ε_i), D_ε=1−27B_ε, and
```
R = span over F_3 of all [B_ε] and [D_ε] in Q×/Q×³.
```
The dimension of R is m+s+1: the B span the base and s independent source-prime ratios, and the private valuations separate the D's. Fix a nonzero rational t and a squarefree integer n. Define L_n=Q(ζ_n,t^(1/n)), and let A_n=Q(ζ_n) if n is odd, Q(ζ_n,√t) if n is even.

Then
```
3 ∤ n:  E ∩ L_n = F ∩ A_n.
3 | n, [t] ∈ R:   E ∩ L_n = F(t^(1/3)).
3 | n, [t] ∉ R:   E ∩ L_n = F.
```
The first row is trivial unless n is even and the quadratic field Q(√(−3t)) is contained in Q(ζ_n), with the trivial field counted as contained. Thus that row includes an explicit quadratic/cyclotomic interaction, but never gains any part of the deeper tower.

## 1. The two abelian character spaces of the cube

Write G=Gal(E/Q), H=Gal(E/F), and K_j for the common congruence kernel modulo 3^j. From the joint image theorem, mod 3 there is a private upper unipotent U_i at every vertex and a shared determinant color. At the first kernel, matrices I+3X have common trace and an affine tuple of lower-left entries; all upper entries and diagonal differences may vary independently. Above that kernel the only constraint is common trace. A tuple lifting J=diag(1,−1) at every vertex exists by the mod-3 image.

The maximal abelian subfield of E over Q is Q(ζ_(3^∞)). Indeed J conjugation kills the private mod-3 upper unipotents in the abelianization. In each congruence layer, commutation with a lift of a private U_i changes a tuple with nonzero lower-left at vertex i by a supported diagonal difference plus an upper entry; applying the same difference again gives a supported upper unit. The J difference then generates every permitted lower-left vector modulo those already generated directions. These commutators are all determinant one. Iterating through the congruence layers and taking closure kills the whole determinant-one subgroup. The determinant itself is the cyclotomic character.

Over F, consider only elementary cubic abelian quotients of H. All characters to F_3 kill K_2. In K_2/K_3 the supported diagonal and upper directions are cubes of their level-one counterparts, and their lower counterparts arise from [I+3H_i,I+3V]≡I+9[H_i,V] mod 27, using an affine lower-left vector V identically one. Cubing a common nonzero-trace vector supplies the last direction. From there cubes map onto each next layer. At K_1/K_2 the supported upper and traceless diagonal directions are killed by commutators with private U_i (the same changes as above, without using J). The rank of the elementary cubic abelian quotient is therefore at most m+(s+1)+1: the m mod-3 unipotents, s+1 affine lower entries, and one trace. This upper bound is attained by the Kummer classes B_ε,D_ε,ζ_3, with the first two read via marked lines and the last via ζ_9. They are independent in the indicated dimensions as in the joint image theorem. Complex conjugation fixes the first two sets of classes and negates [ζ_3]. Consequently the rational Kummer classes whose cube roots live in E are **exactly** R. Rational classes inject into the cubic class group of F by taking norms.

## 2. Intersection with the finite Artin fields

The Galois group of E has finite quotients of order divisible only by 2 and 3. After keeping A_n, and also t^(1/3) if 3|n, the remaining degree in L_n has only prime factors ≥5: over ζ_n the required root is obtained from the prime-degree radicals by Bézout, and their remaining degrees divide the product of their prime exponents. Thus those remaining radicals do not change the intersection with E. Explicitly, if I denotes that intersection and H_n the retained field, [I:I∩H_n]=[IH_n:H_n] divides both coprime orders.

The abelian field A_n has ramification index at 3 at most two, since n is squarefree and the added radical there is at most quadratic. Its intersection with the maximal abelian subfield Q(ζ_(3^∞)) of E is therefore either Q or F. For 3∤n the criterion F⊂A_n stated above follows by multiplying quadratic characters: Q(ζ_n) is unramified at 3, and the only added character, if n is even, is that of Q(√t). This proves the first row.

When 3|n, A_n already contains F. The retained field A_n(t^(1/3)) is at most cubic over A_n. A nontrivial extra intersection with E must be cubic over F. In the cubic Kummer class space of A_n(t^(1/3)) over F, the subspace from A_n is conjugation-negative: its Galois characters are invariant under conjugation because A_n/Q is abelian, whereas conjugation inverts μ_3. Adding [t] supplies the only possible positive direction, since extending from A_n costs at most one cubic degree. An extra intersection is Galois over Q, hence its one-dimensional Kummer space is a conjugation eigenspace; it cannot be negative (already in A_n). Thus the only possible extra field is F(t^(1/3)), and Section 1 decides exactly when it occurs. If t is already cubed the formula just returns F.

## 3. What this gives for primes

By finite Chebotarev, for a conjugacy-invariant cylinder C in G, the density that Frob_p is in C and p splits completely in L_n equals
```
μ_G(C ∩ ker[G→Gal(E∩L_n/Q)]) / [L_n : E∩L_n].
```
The formula follows by counting in the fiber product; it remains valid for measurable conjugacy-invariant restrictions with null boundary by cylinder approximation. Finite inclusion–exclusion over Artin sieve primes now applies without further Galois information about E. In particular **conditional on the joint mod-9 tuple up to conjugacy, arbitrary further marked digits are independent of any finite Artin test**. For instance for t=B_ε, split primes for which the primal 9-lift exists already fail the cubic primitive-root test. With a rational t outside R the cubic splitting character in the split determinant sector is instead independent of the entire cube tower. This is the finite-field intersection analogue of the [ordinary Artin entanglement formulas](https://arxiv.org/abs/1112.4816), with a nonabelian auxiliary tower that need not have finite degree.

The [Habiro rational-jump thread](https://app.slack.com/archives/C0CR5PHT4LR/p1796956623410379) suggested asking when local cyclotomic information actually forces a field intersection. The cube example retains both the cyclotomic quadratic color and a separate cubic span; adding more Tate digits cannot enlarge either contribution to a squarefree Artin test.
