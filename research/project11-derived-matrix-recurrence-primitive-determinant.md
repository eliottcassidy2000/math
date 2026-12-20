# Primitive matrix recurrences on the ordinary derived defect

[Euler's scalar factorization](https://github.com/eliottcassidy2000/math/blob/1ecce4baeb17f886fb1762cc0fa8cf83c31a978c/research/euler-project11-derived-ray-recurrence-all-polynomials.md) and [the reversible ray theorem](https://github.com/eliottcassidy2000/math/blob/65626784be7d059e92893ec4aed90b73deb15a3c/research/project11-derived-defect-frobenius-ray-recurrence.md) extend to a square matrix of Laurent operators with primitive determinant. The kernel carries the entire finite integral shift module, not merely its rank or separate eigenlines.

Let R be the p-adic completion of Z_p[T,T^(-1)], let D be the ordinary derived defect, and let F be its invertible coefficient shift. Given a square Laurent matrix P(T) of size l over Z_p with determinant not identically zero modulo p, put
```
M_P = coker(P(T)^t : R^l→R^l).
```
Let d be the distance between the outer nonzero exponents of det(P) modulo p. Then M_P is finite free over Z_p of rank d, and
```
P(F): D^l→D^l is onto,
ker P(F) ≅ c₀(primitive rays, Hom_Zp(M_P,Z_p)).
```
The isomorphism is marked in the ray coordinates and respects the action of the shift, which is dual to multiplication by T on M_P. Thus the module retains nilpotent and integral extension data. If d=0 the operator is an isomorphism.

## The finite coefficient module and surjectivity

Euler's scalar factorization in R writes det(P) as a unit times a monic polynomial f of degree d with unit constant term. Thus R/(det P) is finite free of rank d: at each p^r level, Laurent division by f reduces uniquely to degree below d, including negative powers because its constant coefficient is a unit, and the same finite basis passes to the limit. The adjugate shows that det(P) annihilates M_P, so M_P is finite over Z_p. It has no p-torsion: if p x=P^t y, reduce modulo p. Since det(P) mod p is nonzero, P^t acts injectively on the free Laurent module over the residue field, so y=p y′; then divide p in the torsion-free ambient ring and conclude x=P^t y′. Finally the Laurent Smith form over F_p shows dim(M_P/p)=d, since the sum of the widths of its invariant factors is the width of their product. This proves freeness and rank.

The scalar operator det(P)(F) is onto D by the primitive case of the scalar theorem. For any vector target, first lift each coordinate through that scalar operator, then apply the matrix adjugate. This produces a preimage through P(F).

## Named ray solutions and the dual module

By the adjugate every kernel vector lies inside the scalar det(P)(F)-kernel in each coordinate. The scalar unit factor can be removed, so across each primitive ray choose the exact homogeneous representative of the unit-ended polynomial f, extended **bilaterally** by its unit endpoints. These representatives have a restricted family of Z_p initial vectors; all recurrence values stay p-adically bounded by those initial vectors. Applying P leaves exact f-trajectories. Since a nonzero exact reversible f-trajectory cannot belong to c₀, the kernel condition in D is equivalent to the literal P(T) relations on every bilateral ray. For an l-vector a(j) of such values define a functional by
```
φ(T^j e_i)=a_i(j)   for j∈Z.
```
It extends continuously to the completed Laurent module, because coefficients of its series tend to zero p-adically and the trajectory is bounded. The rows of P vanish under all shifted evaluations exactly when this functional factors through M_P. Conversely any functional on M_P produces such a trajectory, with bounded values since the finite free module is stable under T and T^−1. Modulo p^r, finite support of the initial vector family is equivalent to finite support of the functionals: a functional divisible by p^r gives all its evaluations divisible by p^r, and the f-initial vector controls every evaluation. This proves the marked restricted-family isomorphism.

For example take P(T)=[[T−u,−1],[0,T−u]] with u a unit. The kernel ray values are
```
y(j)=u^j B,       x(j)=u^j A+j u^(j−1)B.
```
The coefficient j cannot be seen from two independent eigenlines. The underlying ray rank is two in both split and nonsplit cases; the marked module distinguishes them.

The [two-Jordan Pascal comparison](https://github.com/eliottcassidy2000/math/blob/2ce0386602f1410d3408b8ad61327011f32c8eeb/05-knowledge/results/shannon-witt-two-jordan-pascal-smith-20261220.md), the [marked cyclotomic return](https://github.com/eliottcassidy2000/math/commit/eed957ff3c94dde33acc5c89646b84591598d1fc), and the [common-frame height atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) likewise motivate retaining an integral operator rather than its scalar spectrum. Here all statements concern an ordinary coefficient shift on an explicit quotient, not geometric Frobenius, higher Witt gluing, or a global height estimate.
