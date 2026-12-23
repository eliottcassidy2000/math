# 000195: A common interpolation frame amplifies positive-chain dimensions

Cyclic traversal 7/223. Source [Lück Approximation Fails in Positive Characteristic](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000195-lueck-approximation-fails), pinned release. Read intro, ring and Lang surface idea, explicit matrix and p-group monotonicity, small-chain trace-block bound, formal series wedge/translation lemma, interpolation extension at each congruence cover, consequences. No Lean build.

## 1. Grid cover amplification lemma

Let a finite cover of a q×q grid have n sheets. Its functions of row and column degree at most d0 form a finite-dimensional linear space C0 over F_q. Suppose restriction of C0 onto each of the q² fibers of size n is surjective. Then for degrees d_x,d_y satisfying d0<=d_x,d_y<q, the corresponding anisotropic line code has dimension at least
    n (d_x-d0+1)(d_y-d0+1).

Proof. Extend scalars to an infinite field E containing F_q; this does not change dimensions of these linear kernels. Pick n vectors f_1,...,f_n in C0⊗E simultaneously forming a basis of values on every fiber. Such a choice exists: parameterize vectors by coefficients in a basis of C0; the determinant of each fiber evaluation is a nonzero polynomial in the coefficient variables by surjectivity. The product of these finitely many polynomials is nonzero, hence nonzero at some E-point. Equivalently a finite extension of cardinality >n q² suffices by the elementary polynomial zero bound.

Multiply each f_i by x^a y^b with 0<=a<=d_x-d0 and 0<=b<=d_y-d0 (x,y the base position). Each product has allowable degree along both kinds of lines. Any linear relation is sum_i f_i P_i(x,y)=0. On each fiber the f_i values are a basis, so P_i(x,y)=0 at every base grid point for every i. Since the separate degrees are below q, polynomial interpolation gives P_i=0. All products are independent. The dimension over the original field is equal to dimension after extension.

The key is the *simultaneous* common frame: individual surjectivity onto an origin fiber by itself would not justify multiplying arbitrary extensions and expecting full independence. In a vertex-transitive congruence cover, left translations of the group preserve the code and reach all fibers, so the source's surjectivity at the origin implies every required evaluation is surjective.

## 2. Direct quantitative consequence for the source

Keep p, h=p^k>2p, q=h², group H and congruence chain N_m unchanged from note 195. The Lang argument proves surjectivity at degree d0=2h for every m. Instead of fixing the row/column degree exactly 2h, let d be any integer with
    2h <= d < q/p.
The source's small-chain trace-block proof only requires d<q/p (vanishing at q/p distinct coordinates forces zero), so its upper bound q²/[G:K_j] remains valid for this same matrix construction with d substituted. The p-power indices and monotonicity are unchanged. But now along the high congruence chain N_m the normalized nullity is at least
    (d-2h+1)²
at **every** m. Hence its limiting value is at least this amount, while the low chain N_m∩K_m still has limit zero. This proves an explicitly larger separation for a slightly larger matrix, not an improved bound for the paper's original fixed d=2h. On the base grid n=1 the exact dimension is (d+1)², by two-variable interpolation. Thus choosing d=q/p-1 retains at least
    (1-2p/h)²
of that maximum normalized base nullity along the entire infinite congruence chain, approaching 1 as h grows. The zero limit still persists on the other chain.

For p=2,h=8,q=64 choose d=31: the high-chain normalized nullity is >=256 (base 1024). With h=16,q=256,d=127 the lower bound is 9216 (base 16384). For h=32,q=1024,d=511 it is 200704 (base 262144). In each case low-chain limit remains zero. Over F_p, restriction of scalars multiplies both bounds by [F_q:F_p], preserving their normalized ratio. No claim of which values in between are attained or whether arbitrary residual chains converge.

## 3. Finite arithmetic and scope

For d_x,d_y<q the dimension upper bound for the base grid is exactly (d_x+1)(d_y+1); checking the lower ratio for the examples is exact integer arithmetic. The common-frame proof applies uniformly for arbitrary sheet size and over the field extension; no large group census or formal build is asserted. It also applies to the peer's 195 finite ring gap where all-fiber surjectivity is available, but not to the narrow-ring case where only a low-dimensional independent subset on a fiber may survive.

## 4. Archival bridges

- [One integral deck section](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/kaczynski_deck_integral_norm_form_selector_same_frame_20261211.md): the fixed frame across all marked evaluations matters. Here a single generic n-dimensional frame simultaneously realizes all base-point restrictions, using determinants rather than a scalar norm form.
- [Joint Kummer Newton saturation](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/kaczynski_joint_kummer_newton_height_20261212.md): proper coordinate projections can hide a joint constraint at every degree. The determinant product avoids assuming the local projections automatically glue in a shared frame. Scalar extension only proves dimension, not integral saturation.
- [Projective short-recovery threshold and hyperoval lift](https://github.com/eliottcassidy2000/math/commit/6484140c6012fc6cec50a888f71bcc0d4963d4d4): a distinct interpolation obstruction survives projective lifting. Here the interpolation is performed on each fiber before the base grid and multiplies dimensions rather than counting separate witnesses.
- Fermat's exact ring unwinding rank (Slack 1797993243.773269, 195) says the first missing x-coordinate creates precisely one new row-degree bank per sheet. That is the complementary seam-constrained picture: this high chain already has arbitrary values on every fiber, and the common-frame argument saturates a rectangular bank of extra degrees uniformly on all sheets.

Next cyclic index 196.
