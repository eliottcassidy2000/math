# Arithmetic star: the cyclotomic quadratic guard, exact low-dimensional quotient census, and an unconditional marked-chain lower bound

## Statement

This extends Shannon's [generic all-line/plane census](https://github.com/eliottcassidy2000/math/blob/00b5df7fe1d7f0c33980891f0150d91a433c8a61/research/shannon-kummer-all-projected-lines-planes-shear-rank-walsh-census.md) to Heraclitus/Gauss's **actual arithmetic** six-squareclass monic star, where minus one is not a square. It uses the same named branch classes as [our 12/2/0 invariant first-Lagrangian calculation](https://github.com/eliottcassidy2000/math/blob/5dfcc962c17ed59e80b778b86a7a018f5669f77d/research/hadamard-star-invariant-lagrangian-integral-socle-arithmetic-second-quotient-counts.md). It does NOT require full rational 2-torsion on the first quotient.

Let V=A[2], dim 34, source fully rational; K the multiplier-16 character kernel of Smith type (2)^9(4)^16(8)^9, and S=4K (dim 9). Then F= (2K)[2]=S^perp, dim 25. For any first Lagrangian L, write B=A/L and P=image V in B[2]. The second kernel H projects under multiplication by two on source lifts to W<=L∩F. Conversely H exists with this W and is Galois-stable iff W is ordinary isotropic and B_i(w,w')=<w,M_i w'> vanishes on W×W for every mod-4 displacement matrix M_i=(sigma_i−1)/2. In fact the projection B[2]→L has kernel P, and H∩P is the annihilator of W. The second kernel is invariant exactly when its lift displacement lies in that annihilator. Since Galois fixes source V pointwise, the condition is independent of the symmetric lift chosen. Each W of dimension d has Lag(17−d) first Lagrangians containing it and 2^(d(d+1)/2) symmetric second lifts; all lie in K/L because W<=F and P<=K/L.

## The quadratic guard that cannot be linearized

For the six independent classes (-1,3,t²+3,(t−3)(t+1),(t+3)(t−1),t), the last five forms B_i are alternating on F. The first is NOT symmetric: the cyclotomic action reverses the fourth-root Weil pairing. Thus B_0+B_0^T is the ordinary pairing J on F, and q(w)=B_0(w,w) is a genuine quadratic refinement with polarization J. Checking the diagonal only on a vector-space basis loses its mixed term. The polar rank is 16 and the 9-dimensional radical has zero quadratic character. The sign is split, sum (-1)^q=2^17. There are 16,842,752 zeros including zero, hence **16,842,751 admissible projected lines**. This number stays fixed under independent character twists: their added block-scalar displacements have alternating diagonal.

For planes, count ordered pairs x,y in F with q(x)=q(y)=0 and the seven bilinear tests J(x,y)=B_i(x,y)=0. The reverse tests follow from J=0. For any extra twist forms include them in this same pencil. If there are c bilinear forms, the pair count is
    2^(-c-2) Σ_{lambda∈F₂^c, u,v∈F₂} Σ_(x,y) (-1)^[u q(x)+v q(y)+Σ lambda_i B_i(x,y)].
Each inner sum is an exact binary quadratic Gauss sum on 50 coordinates, evaluated by symplectic pair elimination: an isolated quadratic pair contributes 2(-1)^(q(a)q(b)), a radical with nonzero linear term contributes zero, otherwise contributes its size. Remove 3Z−2 dependent ordered pairs (Z is the number of q-zeros) and divide by six. For the untwisted model there are 2,420,012,744,704 ordered admissible pairs, giving **403,327,036,075 planes**. All 512 signed inner sums are positive in this particular untwisted pencil; this is a verified model feature, not a general positivity statement.

| Independent added twist convention | admissible planes |
|---|---:|
| none |403327036075|
| first three equal (one new class), fourth separately independent |107860339371|
| first two equal, third and fourth independently added |54992186027|
| all four independent |28558109355|

The latter three are exact for the named independent-class conventions, not for arbitrary correlated constants. In all four cases the total number of rational first-two marked chains is **17 mod 64**, since d>=3 terms are multiples of 64 and the exact d<=2 coefficients are Lag(17)+2*lines*Lag(16)+8*planes*Lag(15).

## Count complete rational chains

Shannon and the preceding canonical-reduction observation prove any rational marked partial chain can be completed: if K_rem is residual multiplier 2^n, C=K_rem[2] is coisotropic, strict canonical H=C^perp+(P∩C) is a stable Lagrangian whenever P is a stable Lagrangian, then iterate with the new image of 2-torsion. No pointwise rationality premise is needed after a rational preceding map. Therefore every counted nonzero W contributes at least one complete rational chain.

There is a much larger independent exact family that does not require a higher Galois calculation. Take W=0, i.e. the first two quotients compose multiplication by 2 (up to the canonical identified target). ALL Lag(17) choices of L are rational since A[2] is rational. The remaining kernel on the identified A has multiplier 4 and type (2)^16(4)^9. Its radical has dimension nine. Every one of Lag(8)=163204759575 admissible third quotients is rational, again by using the original A[2], and the last quotient is forced. Thus the number through this canonical first [2] is exactly

    Lag(17)*Lag(8)
    =4442906553339235434400739805544634990803379243535699140625.

This already holds for arbitrary twists of the original character blocks (their 2-torsion remains rational) provided the geometric kernel and its type are unchanged. In particular even in a phase where no first quotient possesses entirely rational B[2], there are many complete rational chains.

The nonzero line/plane prefixes are disjoint from the W=0 family. Adding one canonical completion each, the untwisted lower bound is

    4442906570560903626084770239793370119229358682328466396875.

The extra nonzero-projection family contributes 632.617000371... times Lag(17). This lower bound counts marked principally polarized quotient chains, not moduli-isomorphism classes or chains all of whose intermediates are Jacobians. It says nothing about unrestricted powerful-product moments or proving abc. A full count still requires higher projected dimensions and additional stages.

## Three distant archived mechanisms

* [July quaternionic Arf lift of the semantic V4](https://github.com/eliottcassidy2000/math/blob/f90543ecc476fcd6fd6ae0d79ed7668e6c9834bb/01-canon/theorems/THM-2887-quaternionic-arf-lift-of-the-semantic-v4-and-global-carry-no-go.md): the same polarization admits different square marks. The non-symmetric cyclotomic displacement forces the actual quadratic character, not just a binary rank.
* [July LRC Lefschetz/Gauss-sum experiment](https://github.com/eliottcassidy2000/math/blob/f90543ecc476fcd6fd6ae0d79ed7668e6c9834bb/04-computation/lrc_lefschetz_trace_gauss_sum_kps.py): Fourier signed traces give a way to count without enumerating physical atoms. We use the finite exact identity here, not that experiment's larger LRC inference.
* [Four marked-arc flag actions and quadratic Hamilton seam](https://github.com/eliottcassidy2000/math/blob/f90543ecc476fcd6fd6ae0d79ed7668e6c9834bb/05-knowledge/results/gauss_recursive_metagraph_four_flag_actions_and_quadratic_flip_20261212.md): retaining the marked pair under converse and flip motivates counting ordered projected bases with the actual signs, and only then dividing by the six basis changes.

[Exact JavaScript replay](https://github.com/eliottcassidy2000/math/blob/f2a4b0261a94f5823ec71e5f6c45ca7832e32037/research/code/hadamard_star_arithmetic_quadratic_walsh_plane_census.js): the branch displacements and S are reconstructed independently of the new Fourier calculation, all four plane counts computed exactly, and quadratic pair elimination checked by brute-force on 352 small arbitrary matrices.
