# Four-layer planar Keller frontier: twenty rational rays, two possible invertible nonshears
Session 058. [Pinned heading](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000058-minrank-to-lpn/README.md) only; independent pure algebra. Extends [rank-two classification](https://github.com/eliottcassidy2000/math/commit/9841ff4f83261cf1d7174de014041100b9b9d305).

## Part I. Rank-three degree support
Exactly 20 primitive positive increasing rational rays satisfy rank-three collision closure, connectedness and a trace collision (necessary for nonshear). The table lists the primitive shifts, their complete equalities and layers with isolated trace/self determinant.
1. (1,2,3,4): b=aa, c=ab, d=ac, d=bb, ac=bb, ad=bc, bd=cc; clean none.
2. (1,2,3,5): b=aa, c=ab, d=bc, ac=bb, ad=cc; clean none.
3. (1,2,4,5): b=aa, c=bb, d=ac, ad=bc; clean none.
4. (1,3,4,5): c=ab, d=ac, ad=bb, bd=cc; clean a.
5. (2,3,4,5): c=aa, d=ab, ac=bb, ad=bc, bd=cc; clean none.
6. (1,2,3,6): b=aa, c=ab, d=cc, ac=bb; clean none.
7. (1,2,4,6): b=aa, c=bb, d=bc, bd=cc; clean none.
8. (2,3,4,6): c=aa, d=ac, d=bb, ac=bb, ad=cc; clean none.
9. (2,4,5,6): b=aa, d=ab, ad=bb, bd=cc; clean none.
10. (3,4,5,6): d=aa, ac=bb, ad=bc, bd=cc; clean none.
11. (1,2,4,7): b=aa, c=bb, ad=cc; clean d.
12. (2,3,4,7): c=aa, d=bc, ac=bb; clean none.
13. (3,4,5,7): d=ab, ac=bb, ad=cc; clean a.
14. (3,5,6,7): c=aa, ad=bb, bd=cc; clean d.
15. (1,2,4,8): b=aa, c=bb, d=cc; clean none.
16. (2,3,4,8): c=aa, d=cc, ac=bb; clean none.
17. (2,4,5,8): b=aa, d=bb, ad=cc; clean none.
18. (3,4,6,8): c=aa, d=bb, bd=cc; clean none.
19. (4,5,6,8): d=aa, ac=bb, ad=cc; clean none.
20. (4,6,7,8): d=aa, ad=bb, bd=cc; clean none.

Exact enumeration: form the 49 primitive candidate differences of expressions as in [054](https://github.com/eliottcassidy2000/math/commit/68e391308cc9e6b51f7f2872bdfef089e144deff). For each triple compute the four alternating 3x3 minors. Discard zero vectors; divide by gcd and orient positive. Retain strictly increasing positive vectors; deduplicate, compute exact collision closure by scalar products, and apply trace/connectedness tests. This enumerates every rank-three candidate since the common nullspace of any independent triple is a rational line. The largest primitive shift is 8. All actual supports on these rays are positive integral multiples of the primitive vectors.

## Part II. Sparse automorphism normal form (conditional on invertibility, not JC)
**Theorem.** Any normalized complex planar polynomial AUTOMORPHISM with at most four nonzero homogeneous nonlinear layers is linearly conjugate to a shear, or a transverse composition
(x+f(y), y+g(x+f(y))),
where f,g are monomials and either deg g=2, deg f≥2, or deg f=deg g=3. In particular among the twenty rank-three candidate rays the only possible invertible nonshear supports are precisely shifts (1,2,3,5) at scale 1 and (1,2,3,4) at scale 2. Both actually occur.

Proof uses the classical Jung–van der Kulk factorization of planar automorphisms into affine and triangular ones, see [Lamy's geometric proof](https://www.math.univ-toulouse.fr/~slamy/stock/jung_translation.pdf). Here is the additional sparse-degree argument.

Normalize intermediate origins along the orbit of 0 in any affine/triangular factorization, by translating between consecutive factors. Every factor now fixes 0. A triangular factor fixing 0 is its invertible linear derivative followed by (or followed after) a shear with a polynomial having no terms of degrees 0,1. Push the linear maps left, conjugating each normalized shear by a linear map. Their overall product is DF(0)=id. Thus F is a composition of normalized shears along constant directions. Combine successive parallel-direction shears, discarding identities, until all adjacent directions differ. If no or one shear remains the conclusion is immediate.

Let the first shear have degree m≥2 and conjugate it to (x+f(y),y). Put weight m on x, 1 on y. The first resulting vector has top weighted part (x+c y^m,0), c≠0. A later degree-n shear along a distinct direction has its defining linear form nonzero on the preceding output direction: its kernel is precisely its own direction. Consequently taking the highest weighted part replaces its scalar by a nonzero constant times its n-th power, while the new output direction is the new shear direction. Induction shows that if the later shear degrees are n2,...,nk, the final highest weighted vector is a nonzero constant vector times (x+c y^m)^L, L=product(n2,...,nk).
Its L+1 nonzero monomials occupy L+1 distinct ordinary degrees mL−(m−1)i, 0≤i≤L. Lower-weight monomials cannot cancel these named monomials. Thus k≥3 gives L≥4, at least five nonlinear homogeneous layers, excluded. If k=2, n=deg g≤3. The two directions are independent, so normalize them to the displayed transverse composition.

For n=3, Y has at least four distinct degrees 3,m+2,2m+1,3m from its highest weighted binomial. Degree m is present in X, so m must be among these four, forcing m=3. Then any quadratic term in either f or g contributes degree 2, a fifth layer: in X for f, or pure x² in Y for g, which cannot be canceled (f has no constant). Hence both cubic monomials, giving degrees 3,5,7,9, shifts 2,4,6,8. For n=2, g is quadratic monomial. If f has degree m=2, it too is monomial. For m≥3 the four fixed degrees 2,m,m+1,2m occur. Any lower degree l in f must then be 2, else a fifth degree is present in X. If m>3 the cross x y² contributes degree 3, new; if m=3 the cross of the degree-2 and degree-3 terms in f² contributes degree 5, also new. Therefore f is monomial. This yields shifts 1,m−1,m,2m−1 for m≥3; m=3 gives rank3 shifts (1,2,3,5), m>3 gives the rank-two chart11. For m=2 it has three layers.

This is a universal classification of sparse *automorphisms*, not a proof that every Keller map is an automorphism. It sharpens the degree-ray frontier: a nonshear Keller map on any other rank-three support, if constructed, would immediately contradict the planar Jacobian conjecture. To settle the four-layer case it suffices to eliminate all such nonshears and prove the two surviving scaled-ray families admit only the indicated maps.

Roots: [three-layer classification](https://github.com/eliottcassidy2000/math/commit/ac432f6bfa73bacc8583cc4cb3436d54f0877a03), [component obstruction](https://github.com/eliottcassidy2000/math/commit/1eff7453cc8cbaf8993331ae5abdb93693ee7fbf), [radial interpolation](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/planar_keller_frobenius_radial_interpolation_weil_20261210.md). The highest weighted binomial acts as a named Pascal spine, reminiscent of the peer's prime-rail central Young layer: its monomials cannot be removed by merely changing their ordinary-degree histogram.
