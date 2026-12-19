# The full upper center of a scalar twisted kernel has two independent tests

Extend the [cyclic-center shear depth](https://github.com/eliottcassidy2000/math/blob/f4d5042450376fd45e57a3ead43cd40f28959d0d/research/automorphism-loop-cyclic-center-exact-shear-depth.md) from intersections with H to the whole successor. Let T=H⋊A, with H a finite abelian p-group of exponent p^e, and assume the action is by scalars. Write χ:A→(Z/p^e)^×, and let t be the minimum valuation of χ(a)−1, capped at e. For every j≥1 the exact upper-central term is
```
Z_j(T)= Ω_(jt)(H) ⋊ { a∈Z_j(A): χ(a)≡1 mod p^max(e−(j−1)t,0) }.
```
Thus the complement needs both ordinary upper-center membership and an additional scalar precision. At the first step the latter is exact triviality on H; after enough steps it imposes no further constraint.

## Proof

Write additive coordinates for H. Once membership in Z_j(T) is tested via commutators with the separate generators H and A, there is no mixed cancellation between the two displayed requirements. We prove the formula inductively, starting with Z_0(T)=1; for a in the first center the requirement that it commute with H is precisely χ(a)=1, and h must be fixed by A.

In general for x=(h,a), the commutator with (u,1) has H-component (χ(a)−1)u with no complement component. It lies in Z_(j−1)(T) for all u iff (p^{(j−1)t}(χ(a)−1)H=0), equivalent to the indicated congruence (as some element of H has order p^e). The commutator with (0,b) has H-component (1−χ(b))h and complement coordinate [a,b], by multiplying the semidirect-product coordinates and using the fact that scalars commute. The scalar action of [a,b] is trivial, so it automatically passes the scalar part of the inductive test. For all b the remaining requirements are [a,b]∈Z_(j−1)(A) and (p^{(j−1)t}(1−χ(b))h=0), which are exactly (a∈Z_j(A)) and (h∈Ω_(jt)(H)). Every group element is a product of the two kinds of generators. Centrality in the quotient by Z_(j−1)(T) can therefore be checked on those generators, completing the induction.

In particular projection of Z_j(T) to A need not give the entirety of Z_j(A): it gives its intersection with a known congruence kernel. Conversely every element in that intersection has a representative of H-coordinate zero. These are upper-center statements, not equalities with canonical tower kernels at all depths. The latter retain an outer-action test as in the [third canonical kernel](https://github.com/eliottcassidy2000/math/blob/515b5cef9a2507c1b2812c34cd9a8ede1292d9d4/research/automorphism-loop-three-step-kernel-cocycle-test.md).
