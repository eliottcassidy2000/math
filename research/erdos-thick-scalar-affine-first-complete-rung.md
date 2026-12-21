# First complete rungs for thick scalar affine banks

Consider the standalone scalar piece suggested by [the variable translation-depth read](euler-multiheight-affine-variable-reading-depth.md), with no unidentified companion actions:
```
G_0=(Z/p^u)^r ⋊ (Z/p^a)^×,    p≥5, r≥2, 2≤u≤a,
```
where units act by reduction modulo p^u on every coordinate. The seed is rung zero. **If a=u, the first complete rung is 1. If u<a≤2u−1, it is 2. At the next boundary u=2,a=4 it is 4, not 2 or 3.** This is not the full mixed-prime timer, but a genuine ordinary tower for each supplied affine bank.

Let F_n(t)=AGL_n(Z/p^t). First, F_n(t) is complete. An involution is affine-conjugate to its linear part because 2 is a unit, and a linear involution reducing to ±I is that scalar. Every nonscalar involution in GL_n(F_p) has a conjugacy-class size with prime-to-p factor the Gaussian binomial choosing its negative eigenspace dimension; this integer is >1 and coprime to p. (The index is the number of complementary eigenspace decompositions, a power of p times that binomial.) The same prime-to-p factor divides its class size over Z/p^t, by reduction. Thus −I supplies the unique involution class of p-power size in F_n(t). Pairwise products from this class generate the translation subgroup, making it characteristic. The linear change induced on translations can be removed by an inner automorphism. The quotient action is then fixed by faithfulness, and a crossed homomorphism is principal by comparing its cocycle equations at −I. The center is trivial for the same faithfulness and inversion reasons. Also F_n(t) is directly indecomposable: the translation subgroup is self-centralizing and any nontrivial normal subgroup meets its socle, irreducible under the full linear group.

For G_0 the translations are exactly its derived subgroup by the tame scalar −1. An automorphism therefore has arbitrary linear part on translations and an automorphism of U(p^a) preserving reduction to U(p^u). Crossed cocycles are again principal by −1. On the unit part the tame coordinate is fixed; on the cyclic p-primary part of length a−1 the allowed exponents are 1 modulo p^(u−1). As u≥2, these form a cyclic group of order p^(a−u). Therefore
```
G_1=K × C_(p^v),   K=F_r(u), v=a−u.
```
K is complete and its p-primary abelianization is cyclic of length u−1, via the determinant (translations and elementary matrices are derived). If v=0 this is already complete; the seed's scalar action lacks nonscalar linear maps for r≥2, so the seed is not complete. If v>0 the first rung still has a center. Using the characteristic center and centerless quotient of the product gives exactly
```
G_2=K × [C_(p^min(v,u−1)) ⋊ U(p^v)].
```
The second factor is the Hom bank from K_ab to the cyclic center, acted on by its unit group. Aut(K) is inner and acts trivially on this Hom bank. When v≤u−1 the second factor is F_1(v), complete and directly indecomposable. It cannot exchange with K because it is solvable and K contains the nonsolvable linear factor at p≥5. Thus G_2 is complete.

For u=2, a=4 put F=F_1(1). Now G_2=K×[C_p⋊U(p²)], and the bracketed group's center is C_p. It is the characteristic centralizer of K's perfect residual (which contains all translations and SL_r and has trivial centralizer in K). On the bracketed group, Aut separates F from the group of allowed exponents on principal units; the latter is U(p), acting on the order-p center. The cross shears from K supply one C_p, with that same unit action. Hence G_3=K×F². The two F factors are only now equal and exchange by an outer involution. Therefore G_4=K×(F²⋊C₂). To check that the last factor is complete, view it as F_p²⋊N where N is the monomial group of degree two. The translation group is its largest normal p-subgroup, since |N| is coprime to p. The diagonal torus of N is characteristic: it has order (p−1)², whereas any abelian subgroup meeting the swap coset has order at most 2(p−1) from its intersection with the torus. A linear normalizer of N must therefore preserve its two torus weight lines and already lies in N. Cocycles are principal via the scalar −I. This proves completeness with a genuine swap delay: rung three is centerless, and rung four is complete.

The threshold a=2u supplies an explicit test of whether a deposited affine factor can be treated as inert. In the displayed u=2 instance it cannot: the retained determinant feeds one last translation line, and the resulting duplicate full affine factor introduces a new outer swap.
