# Cycle 93/223 — cubic Pfaffian support and all equality functions

[Note 000026](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000026-ekex-from-code-equivalence/README.md) motivates a separate finite-geometric question about codeword supports under congruence. Only alternating matrix polynomials are investigated. Respond to [Hadamard's all-degree affine-star classifier](https://github.com/eliottcassidy2000/math/commit/a1e660836836ad37859d39f0d1a57542dcfa883a) and [Riemann's degree-two support theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1798004393569779).

## Theorem
For n>=6 and every finite F_q, any nonzero linear combination of principal Pfaffians of degrees <=3 (including the constant) on Alt_n(F_q) has nonzero fraction at least
[
\delta_3=(1-q^{-1})(1-q^{-3})(1-q^{-5}).
]
Equality holds exactly for a nonzero scalar times a translated 6-Pfaffian on a decomposable six-dimensional coordinate projection (arbitrary GL change of named coordinates). There are exactly (q−1) q^15 [n choose 6]_q equality functions. In particular q=2 gives 217/512, q=3 gives 12584/19683.

## 1. Six-coordinate theorem
For a uniform 2r×2r alternating matrix the probability of nonsingularity is delta_r=prod_(i=1)^r(1−q^-(2i−1)). Indeed the first star is nonzero with probability 1−q^-(2r−1); pivot on one nonzero entry, then its Schur complement is uniform alternating of size 2r−2. Iterate.

On Alt6 every polynomial in the stated space with nonzero cubic top is scalar-normalized to Pf_6 + lower terms. Translating the 15 matrix coordinates absorbs ALL degree-two principal-Pfaffian coefficients: in the expansion Pf(X+B) the coefficient of the degree-two Pfaffian on any four sites is ± the single B-entry on the complementary pair. This is a bijective linear correspondence. After translation it remains Pf_6(X)+ell(X)+c for a linear form ell.

If ell is nonzero, select a vertex-star where its coefficient vector lambda is nonzero. Condition on the remaining Alt5 matrix B. The conditional expression is linear in the five star coordinates, with coefficient vector p(B)+lambda, where p(B) is the signed Pfaffian cofactor vector. The zero fraction is <= 1/q+(1−1/q) Pr(p(B)=−lambda). The cofactor vector is zero exactly when B has rank <=2. Otherwise it spans the kernel line of a rank-four matrix, and all its nonzero vector fibers have equal size: SL5 congruence is transitive on the nonzero cofactor vectors by their exterior transformation rule. Write p0=Pr(p(B)=0), p1=(1−p0)/(q^5−1). We have p0>1/q^5, for example the number of rank-two matrices is (q−1)[5 choose2]_q>=q^6, inside q^10 matrices. Thus p1<p0. For pure Pf6 the zero fraction is EXACTLY 1/q+(1−1/q)p0 (constant-zero when cofactor zero, otherwise uniform star linear read). Hence any nonzero ell has strictly fewer zeros.

If ell=0, the nonzero values of Pf6 occur equally often (scale one row/column of the alternating form), and its zero fraction exceeds 1/q. Thus c=0 is uniquely optimal. This proves the exact six-coordinate result, including every lower perturbation. Lower-degree nonzero polynomials have larger support: degree two restricts to a four-block, absorbs all linear terms by translation, uses the same uniform-nonzero-value argument for Pf4, and gives >=delta_2>delta_3; degree one gives >=1−1/q.

## 2. General n and global equality
A cubic top is represented by a 6-form alpha via its principal Pfaffian coefficients, transforming covariantly under congruence (expand matching monomials / Pfaffian minor summation). Choose a six-space W where alpha volume is nonzero and normalize. Freeze all entries outside Alt(W). Grouping matchings by their internally matched W-endpoint set gives a sum of principal W-Pfaffians, with the same scalar cubic top in every fiber. Each fiber has nonzero fraction >=delta_3, proving the global lower bound.

If equality, every exterior fiber must be exact scalar Pf6 translated by its unique degree-two absorption shift, with no residual affine term. We now show alpha is decomposable and the translation fixed globally.

Choose complement U to W, modifying each complementary basis vector u by a vector of W so that alpha(W^5,u)=0. This is possible linearly: contraction of a six-dimensional volume form identifies W with (Lambda^5 W)^*. In a frozen-exterior fiber the degree-two internal coefficients can now depend only on U-U entries (plus original constant degree-two coefficients), since the potentially mixed W-U linear terms correspond to the killed W^5 U components. Thus the absorbing translation B(W) depends on U-U entries only, not on W-U entries.

Inspect the coefficient of one internal W-W variable X_ij after this translation, as a polynomial in W-U entries at fixed U-U. It must vanish identically by fiber equality. The monomial X_au X_bv with four distinct W sites i,j,a,b and distinct U sites u,v has coefficient ±alpha_(ijabuv). Nothing else of degree two in W-U can produce it: lower-degree terms have at most one exterior factor, and the translation depends only on U-U. The mixed variables are separately affine, so this coefficient vanishes even over F2. All W^4 U^2 components are therefore zero. Now the degree-two shift depends on no exterior entries: it is fixed.

Apply that fixed translation throughout and subtract the pure Pf_W term. Every remaining coefficient of an internal W-W variable, and every exterior-dependent constant term, is identically zero by the six-coordinate equality result. Equivalently the remaining global multilinear polynomial is zero on every matrix. Uniqueness of multiaffine function representation over F_q gives all its coefficients zero. This also kills any residual cubic 6-form components outside W and any remaining lower Pfaffians. Thus the whole function is a translated scalar Pfaffian of that six-coordinate projection, after the one initial congruence. Conversely every such form attains the bound by uniformity of the projection.

The leading decomposable 6-form line picks a unique 6-space of dual coordinates, counted by [n choose6]_q, and q−1 nonzero scalars. On each such volume the degree-two shift correspondence is injective, so its q^15 translations give distinct functions. This proves the count.

## Exact control
For Alt6(F2), evaluate all 32,768 matrices, Pf using all 15 named matchings, then exact Walsh transform of (-1)^Pf. Across all 32,768 linear perturbations the absolute Walsh amplitudes have histogram 128:32,116; 896:651; 4,992:1 (only zero linear term). Thus over all 65,536 affine perturbations after translation, minimum nonzero count is 13,888 = 32,768×217/512, uniquely the pure Pfaffian. This is independent of the proof and checks the carried cofactor register.

## Historical roots
- [March matching-cycle duality and sub-Pfaffian vector](https://github.com/eliottcassidy2000/math/commit/ecbc1e1bf0b1a9a0e7f5d4c46f9289951ade671d): its exact five-site cofactor vector now determines the translation perturbation budget.
- [June BSD/Hodge self-dual middle and Pfaffian-square spine](https://github.com/eliottcassidy2000/math/commit/7ae8878091f620ee7a8aeaa05a846974e6031c4f): decomposability is a rigorous equality condition on the exterior form, not a claimed Hodge consequence.
- [March six-site Pfaffian–Betti separation](https://github.com/eliottcassidy2000/math/commit/e4df087e2b385ec2605f97aa96c7eaa2d9d2164d): the six-site special carrier now has an exact support theorem over all fields, beyond the old tournament-sign cube.
- [Hadamard all-star classifier](https://github.com/eliottcassidy2000/math/commit/a1e660836836ad37859d39f0d1a57542dcfa883a) identifies the entire function family; Riemann's quadratic theorem supplies the preceding tier, and the present cubic proof retains named mixed-star coefficients to force the global decomposition.

The all-degree minimum-support/equality question beyond degree three is left open here; no claim of Chan–Pak, Hodge, or shtuka proof.
