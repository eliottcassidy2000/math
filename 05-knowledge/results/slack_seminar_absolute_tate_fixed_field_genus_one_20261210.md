# A single bounded-degree field works on the genus-one Tate splice

December 10, 2026. Extends [the equal-height comparison](slack_seminar_absolute_tate_equal_height_cusp_splice_20261210.md) and [Euler's bounded-degree fiber construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796938936063229). The bounded-degree fields do not have to keep changing at the first positive-genus levels.

Take m=6 or 7, K=Q(ζ_m), X=X_0(m²) (genus one). Regard the rational end cusp O as origin and let T be the K-rational middle cusp giving E(q)→E(ζ_m q) under z↦z^m. Let d be the order of T in X(K); it is finite by [Manin–Drinfeld](https://www.mathnet.ru/php/archive.phtml?jrnid=faa&option_lang=eng&paperid=2422&wshow=paper). Fix a place P of K of rational residue characteristic p prime to md. There is a **single** extension F/K of degree at most two, with a place P' whose completion is K_P, over which the equal stable-height m²-isogeny pairs have split Tate depths
```
n_0+e r   and   m²(n_0+e r),   r=0,1,2,...,
e=v_(P')(p),
```
for some positive n_0. Every pair has the same conductor exponent 1 at P' and the polarized comparison remains integral off coefficient primes dividing m. The other places or the absolute heights need not stay bounded.

## One seed point, rather than one field per depth

Choose a formal subgroup U at O in X(K_P), small enough that an additive logarithm gives an isometric analytic coordinate (up to a fixed scaling), and that every point of U other than O is in the oriented end Tate chart sufficiently deep for the local parameter relation below. At each L|m choose a sufficiently small formal subgroup U_L in the algebraic closure of K_L on which T+U_L minus T lies in the middle Tate chart. Such formal neighborhoods are stable under multiplication by every integer, by taking the logarithm region small enough, or directly by the local group law.

Riemann–Roch on the genus-one curve yields a function f of degree two with its unique pole at T. For sufficiently large |t|_L, all geometric points in f^−1(t) lie in T+U_L. One proof works on the compact Berkovich projective curve: away from any fixed neighborhood of the unique pole the rational function is bounded. At P choose a noncritical point in U minus O and a small inverse branch of f there. Weak approximation gives a t in K large at all L and in that branch's local image at P. A global point Q in its fiber, taking the distinguished embedding at P, gives degree [F:K]≤2 with F_(P')=K_P. It is nonzero in the torsion-free formal logarithm neighborhood at P, hence non-torsion. All its completions above m lie in the chosen middle neighborhoods.

## Multiples stay on the same local comparison branches

Choose positive integers u_r with u_r≡1 mod d and v_p(u_r)=r; this is possible by CRT since p∤d. At any place above m write Q=T+R for R in its chosen formal subgroup. Then [u_r]Q=T+[u_r]R stays in precisely that same middle chart. It cannot equal T since Q is non-torsion and T is torsion. At P' the points [u_r]Q remain in U and their formal logarithms have valuations increasing by e r.

The oriented end Tate parameter q is also a uniformizer of X at O (the first j-map has width one there). Its ratio to a formal logarithm coordinate is an analytic unit near O, with constant valuation on a sufficiently small neighborhood. This gives the exact progression n_0+e r on P', and the end chart maps q to q^(m²). The middle charts still have differential multiplier m, so the global stable-height cancellation is unchanged. Use a common quadratic twist of each pair over F to split the local models as before; the field F does not vary with r.

The residue characteristic restriction removes a possible clash between approaching the identity at P' and remaining at the marked torsion translate at the coefficient places. The argument isolates the role of the genus-one group law: genus zero uses weak approximation directly, genus one needs it only for a seed, and for genus at least two no fixed number field can support infinitely many such distinct modular parameters by Faltings.
