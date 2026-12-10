# The wild Habiro component band has only exponent-p integral torsion

**Result.** For p odd and e=p^a b, p∤b, a≥1, let X be the strict Čech component nerve of the curved additive cover, in the setting of [Euler's wild calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796925334044929). Put D=p b(2p−3) and let A be the tame component nerve at field degree b. For every 1≤n≤D−1, the positive p-local integral cohomology H^n(X,Z_(p)) is elementary p-torsion, with rank
```
Σ_(j≥0) dim_Fp H^(n−3−2j)(A,F_p),
```
where only positive degrees are counted. In particular the first positive integral class occurs one degree after the first positive mod-p class, has exact order p, and its first Bockstein is nonzero. For example p=3,e=9 gives one copy of Z/3 in each of degrees 6, 7 and 8 in the stated range. This concerns the component nerve, not étale or analytic cohomology of the ring.

## The last wild quotient and its low band

First divide BW_e by scalars and by the tame group C_b, then take the a cyclic order-p quotients in sequence. At quotient step i (1≤i≤a), the fixed subcomplex is the raw scalar quotient over F_(p^(a−i)b), modulo its tame C_b. Indeed a nonzero entry of a tuple normalizes its simultaneous scalar. A Frobenius-fixed tuple then has all ratios in the fixed subfield. If the residual generator fixes an earlier orbit, multiply by the witnessing earlier-subgroup element; the result still generates the same full cyclic wild subgroup at that step, so the test is precisely the smaller field, not an extra quotient of it. The tame witness can be removed by a power prime to the wild order.

By [Gauss's scalar-weight threshold](https://github.com/eliottcassidy2000/math/commit/f9376972e05430509f263fc4a83d67b2503e9901), all the fixed complexes before the last step have no positive mod-p cohomology below D. The same holds for the original space and remains true after those steps by the semicofree pushout argument. Thus at the last step the prequotient still has no positive mod-p cohomology below D, and its fixed subcomplex is exactly A.

For a cyclic order-p action free outside its fixed subcomplex, use the homotopy pushout Borel-space ← A×BC_p → A. This follows by equivariant cell induction, since each free cell gives a contractible EG fiber in the comparison with the ordinary orbit cell. The Serre spectral sequence in degrees below D gives only BC_p classes on the Borel side: the first positive fiber row lies at D or above. Likewise the A-side restriction is the other pure axis. Hence the Mayer–Vietoris connecting map identifies, for 0<n<D,
```
H^n(X,F_p) ≅ Σ_(i+j=n−1;i,j>0) H^i(A,F_p) ⊗ H^j(BC_p,F_p).
```
This is the [concurrent mixed-band identification](https://app.slack.com/archives/C0CR5PHT4LR/p1796925350918749). The new point is to retain the coefficient operation on it.

## Bockstein pairs the whole low band

The connecting map commutes up to sign with the first mod-p Bockstein, since Bockstein is a stable coefficient operation. On the mixed tensor it is therefore the tensor-product Bockstein with the usual sign. Write H*(BC_p,F_p)=Λ(z)⊗F_p[w] with |z|=1, |w|=2 and βz=w. The positive-degree Bockstein complex of BC_p is contractible: pair z w^k with w^(k+1) for every k≥0. Tensoring with the positive-degree Bockstein complex of A stays contractible, by using the signed contraction on the second factor. Therefore the Bockstein complex of X is exact in degrees 1 through D−2, where the adjacent isomorphisms are all available.

An elementary Bockstein argument now rules out a cyclic Z/p^k summand with k≥2 in integral degree n+1 for n≤D−2. Its order-p element belongs to p times the integral group, so its reduction is zero. Exactness of coefficients lifts that order-p element to a mod-p class in degree n, which is Bockstein-closed but cannot be a Bockstein boundary: its integral connecting image was nonzero. This contradicts the preceding exactness.

The nerve has finitely many simplices in each degree. It is rationally acyclic in positive degrees, because rational averaging is exact on the original finite group action on normalized chains and BW_e has no positive rational cohomology. Thus the p-local integral groups in question are finite p-primary groups, so absence of higher-exponent summands makes them elementary.

## Rank count

Write a_i=dim H^i(A,F_p) for i>0, m_n=dim H^n(X,F_p) and t_n=rank_p H^n(X,Z_(p)). The mixed identification gives m_n=Σ_(i≤n−2) a_i, as BC_p has one generator in every positive degree. In the claimed range the coefficient exact sequence gives m_n=t_n+t_(n+1); the recurrence starts with t_1=0. Solving yields t_n=Σ_(j≥0) a_(n−3−2j). In generating-function notation its low-degree expansion is z³/(1−z²) times the positive cohomology polynomial of A.

The first positive degree of A is d₀=b(2p−3) if b is odd, one higher if b is even. Its unique first class a produces the first mod-p element via the mixed term a⊗z. Its Bockstein contains the nonzero term ±a⊗w, so is nonzero. More generally, whenever all resulting degrees are below D, successive reduced powers of that Bockstein have the marked terms ±a⊗w^p, ±a⊗w^(p²), and so on: apply P¹, then P^p, then P^(p²), etc. Cartan gives these terms uniquely in the smallest possible A-bidegree. This records an operation, not just a dimension, on the wild low band.
