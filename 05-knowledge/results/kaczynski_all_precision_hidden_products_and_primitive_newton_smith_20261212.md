# Sharp integral hidden products and the primitive-branch Newton–Smith law

2026-12-12. Extends [the mixed-depth product layers](https://github.com/eliottcassidy2000/math/commit/44d4d89eba4466330942b6d3bd7aee6100cf4206), [Euler’s primitive-reader obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1797056074266609), and [Gauss’s 27×9 calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797056136252069). The two integral extensions below distinguish the product bound for the full hidden kernel from what a selected set of branch reads sees.

## Exact hidden product depth at every precision on elementary axes

For a finite abelian p-group G of order p^n, n≥1, set A=Z_p[G], let B be its normalization, and set I_h=A∩p^h B. For all j,h≥1,

    I_h^j ⊂ p^max(0,jh−n) A.

Indeed I_h^j⊂p^(jh) B, and p^n B⊂A by Fourier inversion: the coefficient of any group element is a sum of integral field traces divided by p^n. So the hidden ideal K_h=I_h/p^h A has nilpotence index at most 1+ceil(n/h).

For G=(C_p)^n, **sharpness holds at every precision and every product length**. For τ the normalized regular trace (the coefficient of identity),

    τ(I_h^j)=p^max(0,jh−n) Z_p.

Choose disjoint coordinate subspaces U_1,…,U_j of dimensions d_i≤h totaling min(jh,n), allowing dimension zero. The subgroup norm N_U=Σ_(g∈U)g evaluates on every branch to either 0 or p^dim U, so p^(h−d_i)N_(U_i) belongs to I_h. The product is p^(jh−Σd_i) times the norm of ⊕U_i and its identity coefficient is that same power of p. This proves sharpness with one marked product, and the exact nilpotence index **1+ceil(n/h)**. At h=1 it recovers the elementary transverse index n+1; at h≥n the hidden ideal is square-zero. This measures multiplication of hidden elements, not iteration of the internal Frobenius.

## Exact integral Smith factors of a specified primitive-reader chart

Let G=C_(p^a)×∏_(i=1)^s C_(p^(b_i)), with 1≤b_i≤a. Read **only** the branches on which the first generator X is primitive. Put O=Z_p[ζ_(p^a)], π=ζ_(p^a)−1, e=φ(p^a). Each branch has a unique representative sending X to ζ_(p^a); the other Y_i range independently through all p^(b_i)-th roots in O. Evaluating X surjects onto O, so the image is the tensor of the one-variable evaluation maps over O.

For 0≤k<p^b put A_b(k)=p^(a−b) Σ_(1≤m≤k) p^v_p(m). The exact O-Smith valuations of the image are

    A_(b_1)(k_1)+⋯+A_(b_s)(k_s),

one for every index tuple. Indeed, with η=ζ_(p^b) take the monic Newton basis Q_k(Y)=∏_(0≤l<k)(Y−η^l). Its value at η^c is zero for c<k; the pivot c=k has valuation A_b(k). At c≥k the valuation is p^(a−b) times the sum of p^v_p(m) over the k positive consecutive integers c−k+1,…,c. This is minimized at 1,…,k: expand p^v as 1 plus the increments p^j−p^(j−1) for every p^j dividing m, and note that any interval of length k has at least floor(k/p^j) such multiples. Dividing each column by its pivot therefore leaves an integral lower triangular matrix with unit diagonal. Tensor these invertible row and column reductions.

At precision p^h, the contribution of valuation ν to the visible p-length is max(0,he−ν). As a Z_p matrix, ν=qe+r (0≤r<e) contributes e−r exponents q and r exponents q+1: the ideal is between p^q and p^(q+1), and its colength fixes the split. If all b_i=1 the valuation is p^(a−1)Σk_i, giving the one-deep-axis rank p^(a−1) binom(p+s−1,s+1) at h=1. For 27×9 the primitive-only valuations are 0,3,6,15,18,21,30,33,36, giving 48 visible digits mod 3. Gauss's reported joint rank 51 sees three more outside that chart. The primitive profile does not determine the whole integral comparison.
