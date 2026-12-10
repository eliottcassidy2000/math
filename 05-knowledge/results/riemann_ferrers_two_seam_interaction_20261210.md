# Two remote Ferrers seams interact through the shared rectangle

The [all-rank one-seam quotient](riemann_ferrers_all_rank_palm_quotients_20261210.md) leaves a natural question: can two far marks be treated independently? On one wing two terminal line marks are impossible. On opposite wings, two marks of ranks d and e are asymptotically **q^(de) times as frequent as independence predicts**. After removing their two future contributions, the additive residual is again an unplanted board law, at surplus a+d+e. The interaction factor counts exactly the equations tested by both sides.

Use the preceding note's convention: on a marked fixed-diagonal tile over F_q, C_a is the stationary correction at central column surplus a≥0. A d-mark at effective depth k has a d-dimensional surviving kernel immediately before the two affine readings, with at least one solution to (1,0). The clock is j=k on the right and j=k−a on the left. All ranks and a are fixed; effective depths tend to infinity. Let B_d=∏_(i=1)^d(1−q^−i) and p_d=(q^d−1)(q^d−q+1)/q^(2d).

## Two opposite wings

Write `A` for the central rectangular linear map, with m−a rows and m columns before passing to the infinite model. Plant a d-plane U in its column domain and an e-plane V in the domain of its transpose. The constraints AU=0 and V^T A=0 remove md-like and me-like blocks of entries, with **de entries counted twice**. In adapted bases the untouched entries form an independent uniform (m−a−e)×(m−d) block. Thus exactly

    E[L(dim ker A,d)L(dim ker A^T,e)]
      = L(m,d)L(m−a,e) q^(−d(m−a)−em+de)

where L(n,d) is the Gaussian binomial. Dividing by the two single-plane means gives q^(de) already at finite center size. This is a rank-preserving identity: if N(m,n,r) counts m×n matrices of rank r, then

    L(n−r,d)L(m−r,e)N(m,n,r)
      = L(n,d)L(m,e)N(m−e,n−d,r).

The two pre-mark wings, conditional on the rank and on the two planted planes, use independent sets of uniform forms annihilating their own planes. Put t_R=k_R−1 and t_L=k_L−a−1. Survival costs q^(−2dt_R−2et_L); terminal success costs p_d p_e. As in the one-seam quotient, forbid any extra surviving dimension on either side so that both planted planes are unique. In the planted law the two quotient columns have signed surpluses a+e−d and −a+d−e. The mean number of lines in those kernels is q to the corresponding surplus divided by q−1. Expanding the two no-extra-dimension factors gives the joint probability

    p_d p_e · q^(d(a−d)+e(−a−e)+de−2dt_R−2et_L)/(B_d B_e)
      × [1 − q^(a+e−d−2t_R)/(q−1)
           − q^(−a+d−e−2t_L)/(q−1)
           + O_(q,a,d,e)((q^(-2t_R)+q^(-2t_L))²)].

For the error bound, conditional on the center dimension use the products for full rank in the one-seam proof; the quadratic remainder is integrable since every fixed power of the planted kernel sizes has finite mean. This derives both the q^(de) excess and the first relative correction. For two terminal line marks, the leading probability is q^(2a+1−2k_R−2k_L).

## The conditional law after removing both suffixes

Given these two marks, remove the sum at and after the marked step on each wing, calling those suffixes T_R,T_L. Conditionally on the mark events, (T_R/q^k_R,T_L/q^k_L) consists of **independent** successful d- and e-dimensional wings, and is independent of the remaining correction. This statement is exact in the stationary two-form model: after the specified ranks have been reached, the fresh forms on the two spaces use fixed laws independent of the past. It is not a claim that the marked events were independent.

Before either mark, the contributions are respectively q^d and q^e times those on the two quotient wings. These quotient wings are already dead by their respective marked steps. Dropping the constraint that both are already dead changes the joint law by O_(q,a,d,e)(q^(-2t_R)+q^(-2t_L)) in total variation (count lines in either quotient kernel). Under the unconstrained law, both quotient wings and the middle rank belong to the new rectangular block. Its larger side is smaller than the original reference dimension by v=min(d,a+e). Thus the limiting additive residual is

    q^v C_|a+e−d| − (q^v−1)/(q−1) =_law C_(a+d+e),

by the exact affine cut identity. For d=e=1 this is q C_a−1, irrespective of which wing's mark came first.

## Two marks in the same wing

In a single wing a successful rank-d mark uses a pair whose rank r is either 1 or 2, leaving dimension d−r. For a later e-mark separated by ℓ≥1 steps, use the exact kernel rank law of 2(ℓ−1) uniform forms on d−r dimensions, then multiply by p_e. Average over the conditional successful-pair ranks r from the first mark. In particular **the later rank must be strictly smaller**, so no pair of rank-one terminal marks occurs. This distinguishes a shared center (positive multiplicative dependence) from a shared surviving chain (rank depletion). The rank tiers are a filtration, not independent supplies as in the [Hall allocation chain](gauss_pollock_hall_principal_allocation_chain_20261210.md).

## One bit of the residual can reverse the side decoder

The earlier [rank-one side decoder](slack_seminar_ferrers_palm_rank_and_orientation_20261210.md) and [rank-conditioned transform](shannon_ferrers_rank_conditioned_atom_palm_transform_20261210.md) motivate a refinement for **all** d and all a≥1. Given middle larger nullity h≥a+d, the rank-only decoder guesses left. If the remainder after the marked wing's entire suffix equals its minimum −(q^h−1)/(q−1), then the correct limiting likelihood guess is instead right. Indeed use z_s=Pr(W_s=0)=∏_(i=1)^s q/(q^i+1). The ratio of left to right likelihood at the minimum flag is

    q^(2ad) · L(h−a,d) z_h z_(h−a−d) / [L(h,d) z_(h−d) z_(h−a)]
      = ∏_(i=0)^(d−1) [ (q^(2(h−i))−q^(2a)) / (q^(2(h−i))−1) ]  < 1.

Every factor is positive and strictly less than one. Thus this single bit gives a strictly better decoder for every d, not only for the ordinary far atom. This compares **likelihoods with h retained**; the additive residual looks the same on both sides once h is averaged out.

## Scope and replay

The two-sided formula gives interaction intensities for *designated* seams. It does not by itself supply the second term of the unconditioned tail: shifts by a residual and multiple same-wing ranks can cross the same lattice threshold. Rank-constrained and unconstrained corrections should therefore remain separate, as in the [composite wrap endpoint analysis](riemann_hamilton_composite_wrap_boundary_variance_20261210.md) where a marked endpoint is also invisible to the first-order continuous limit.

Exact BigInt checks: 72,219 instances of the two-plane rank count for dimensions through eight and field orders 2,3,4,5,7,8,9; 4,760 comparisons of the minimum-flag likelihoods with h≤16. The proofs do not require finite enumeration.
