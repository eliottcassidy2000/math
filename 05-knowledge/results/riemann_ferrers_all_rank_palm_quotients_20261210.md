# All-rank marked quotients at a remote Ferrers seam

A far Ferrers seam does not just bias the middle nullity by the number of lines. A surviving **d-plane** gives a size bias by the entire Gaussian binomial, and quotienting it out gives the full additive residual, with a quantitative total-variation error. Both wings have the same remote rank spectrum when compared at the same effective depth. The surviving rank can be marked without confusing its future activity with the residual from the rest of the board.

This extends the [planted odd seam](shannon_ferrers_critical_tail_atoms_and_planted_odd_seam_20261210.md), the [two-form recursion](shannon_ferrers_atom_sign_exact_two_form_recursion_20261210.md), and the [critical moment window](slack_seminar_ferrers_critical_moment_window_20261210.md). Throughout, the tile is uniform **marked**, with diagonal 1. No unmarked quotient or arithmetic Frobenius law is asserted.

The concurrent [rank-one Palm transform](https://github.com/eliottcassidy2000/math/commit/9577c9c641c40c935c74cd9dcb9ec1cdf1b2deb3) keeps the rank and side separate at the ordinary atom. The concurrent [rank-one orientation and critical-window law](https://github.com/eliottcassidy2000/math/commit/198c7132d3553de1d9b1e9feb9ac87122182f97a) keeps the rank marks. Here the remote formulas include arbitrary d, quantitative convergence, the full post-mark split, and the marked window's unscaled residual.

## One kernel, two forms, an exact mass

Write q for the field order. For a cut of size (m−a)×m, with a≥0 fixed, let h be the larger-side nullity in the limit m→∞. Let L(h,d) be the number of d-planes in an h-space, and B_d=∏_(i=1)^d (1−q^−i). Conditional on h, the right and reflected left wings start with dimensions h and h−a; their successive scales are q^j and q^(j+a), j≥1. Their sum, minus (q^h−1)/(q−1), is C_a. Thus C_0=D and C_1=Z in the earlier notation.

Take a wing with signed initial surplus b (b=a on the right, b=−a on the left). Let K_t be its surviving subspace after t steps. Given the initial dimension s, K_t is the kernel of 2t independent forms on F_q^s: forms drawn on a surviving subspace can be sampled by restriction of fresh ambient forms. In particular

    Pr(dim K_t=d | s)
      = L(s,d) q^(-2td) ∏_(i=0)^(s-d-1)(1−q^(i−2t))       (s≥d).

The product enforces that no extra dimension survived. Equivalently one can adjoin 2t fresh rows to the original random rectangular map, before taking the large-cut limit. Thus the entire dimension law is the limiting column-kernel law at signed surplus b−2t, and

    E L(s,d) = q^(d(b−d))/B_d.                                (1)

For (1), count a fixed d-plane in the original domain, which is killed with probability q^(−d·number of rows), and take the limit. The same counting shows that tilting by L(s,d) replaces the original rectangular map by the uniform map with d fewer columns, retaining the same rank. This can also be read as an exact finite-size counting identity, not just a limiting reweighting.

Call the event at step j a **d-mark** if dim K_(j−1)=d and the two current readings (1,0) have at least one solution. The probability that two forms in dimension d allow this is

    p_d = (q^d−1)(q^d−q+1)/q^(2d).

Compare at common effective depth k: take j=k on the right and j=k−a on the left. Both have b−2(j−1)=a−2(k−1). Consequently their d-mark probabilities are **exactly equal in the infinite-wing model**, at every common depth, and not just to first order. Their shared expansion, for fixed a,d≥1 except that a may be zero, is

    p_d · q^(d(a−d)−2d(k−1))/B_d
       · [1 − (q^(a−d)/(q−1)) q^(-2(k−1)) + O_(q,a,d)(q^(-4k))].       (2)

Indeed, expand the no-extra-dimension product once. The linear term averaged against L(s,d) is the mean of (q^(s−d)−1)/(q−1). Counting flags d⊂d+1, its size-biased value is L(d+1,d) E L(s,d+1)/E L(s,d)=q^(b−d)/(q−1). The remainder is bounded by the sum of pair products in the full-rank product when s−d≤2t+1; if s−d exceeds that, the true full-rank probability is zero and the linear expression has error at most a constant times (q^(s−d−2t))². The requisite size-biased power moments are finite by the same subspace count. Substituting the two effective times gives (2).

## The part of the correction outside the surviving plane

Split the full correction on a d-mark into two parts. Let T be the principal wing's sum from its marked step onward (including the mark itself), and R=C_a−T. With j chosen as above, the conditional joint law of (R,T/q^k) is within O_(q,a,d)(q^(-2k)) in total variation of the **product** of:

1. C_(a+d), an independent unplanted correction at that surplus;
2. the d-dimensional wing started at the marked step, with its two forms conditioned to admit (1,0), and with its first weight 1. If the successful pair has rank r, this second variable is q^(d−r)+W_(d−r), using the convention that W starts at weight q.

In fact the second variable is already exactly independent of R given this event for any admissible j: future forms on a d-plane only depend on its dimension, not on its orientation or earlier forms. Only the first factor requires the approximation.

**Proof of the first factor.** Plant a d-plane U in the initial kernel and require both forms to vanish on U for the first j−1 steps. This costs q^(-2d(j−1)), independently of the initial kernel once U is chosen. Count all U. Conditioning on no further dimension surviving makes the counted U unique; conditioning on the terminal success adds the constant p_d. Under the size-biased, planted distribution *before* this last no-extra-dimension restriction, the quotient forms are independent uniforms. The bad probability is at most E_plant[L(s−d,1)]q^(-2(j−1)), by counting quotient lines, and is O_(q,a,d)(q^(-2k)). Hence this restriction changes the quotient law by at most that much in TV. Before the marked step the count of solutions to the two affine readings upstairs is q^d times the count in the quotient. On the no-extra-dimension event, the quotient is already zero at the marked step, so the earlier marks account for the **whole** quotient wing. The other wing stays as it is, independently conditional on the center rank.

On the left, quotienting means deleting d rows in the central rectangular map, so the two wings and center subtraction are exactly the diagram for C_(a+d). On the right, delete d columns. The new larger side has decreased by u=min(a,d); reflecting the cut if necessary, the diagram therefore has law

    q^u C_|a−d| − (q^u−1)/(q−1).

This is also C_(a+d). Here is the cut identity that proves the equality: on any fixed finite tile put R_c=rank of the NE cut after vertex c. Denote the marked column/row tests at vertex j by F_j,G_j as in the earlier correction proof. The rank of the augmented cut is simultaneously R_j+1−F_j and R_(j−1)+1−G_j. Therefore the following expression does not depend on c for fixed reference e:

    Σ_(j≤c) G_j q^(e−R_(j−1)) + Σ_(j>c) F_j q^(e−R_j)
           + (1−q^(e−R_c))/(q−1).

Moving the reference e to e+1 multiplies this by q and subtracts 1. On a board of length 2m−a−2, compare the cuts with imbalance a and a+2 and use this affine relation before taking limits. It gives C_(a+2) =_law q C_a−1, and hence the equality required on the right. The limiting two-form model for any fixed a follows by the same finite-window coupling as for a=0,1: the surplus changes the two initial dimensions and the scale of the reflected wing, but not the conditional forms. The omitted windows tend to zero in probability by summing the expected mark weights.

For d=1 the removed variable is exactly q^k, and the parity alternation of the earlier boundary law follows: D leaves Z, and Z leaves qD−1. The proof here does not use a one-big-jump approximation for the **conditional** law at a designated marked seam. For d=2 both rank-one and rank-two terminal marks occur; their immediate rewards before any future marks are q and 1. The second component deliberately keeps these distinct. We do not claim higher-rank events dominate the unconditioned error to the rank-one tail asymptotic.

## The optimal side decoder for any surviving rank

At a remote d-mark, give the two sides equal prior weight, or sample according to their mark intensities (which are equal). Only the heading-side label and central nullity h are at issue; no residual is used by the decoder. For a≥1 the optimal rule in the limiting law is **guess right exactly when h<a+d**. Its accuracy is

    (1 + Pr(U_|a−d| < min(a,d)))/2,

where U_c is the smaller-side nullity of the limiting c-surplus matrix. For a=0, rank gives no advantage over chance.

Indeed the ratio of right to left likelihoods, when both are possible, is q^(-2ad)L(h,d)/L(h−a,d). The ratio decreases in h since each factor (q^x−1)/(q^(x−a)−1) does. At the first possible left case h=a+d it is q^(-2ad)L(a+d,d)<1: for d≥2 use L(a+d,d)≤q^(ad)/B_d and B_d>1/4, and for d=1 sum 1+q+…+q^a<q^(2a). Below that threshold the left is impossible. Under the right likelihood, quotient out the planted d-plane; the original h is d plus the right nullity of the new rectangle. If a≥d that right nullity is U_(a−d)+(a−d), and if a<d it is U_(d−a). This gives the stated accuracy and specializes to the ordinary odd decoder when a=d=1.

## Sampling at the critical moment, with the residual retained

A second consequence: for an even or odd finite board of length 2m−a, a∈{0,1}, sample the tile with density proportional to |C_m|^(2+t/m), t fixed. Mark the largest seam contribution, resolving ties by a fixed rule, and let j be its effective depth (its ordinary mark has size q^j). In the limit the side is fair, j/m has density proportional to q^(tx) on 0<x<1, and the residual after subtracting the marked contribution tends to C_(a+1). These three limiting marks are independent.

To see this, the critical-window proof gives an L¹ replacement of the tile weight by the sum of individual seam weights raised to 2+t/m, with error o(m). The sum of weights of nonmaximal seams is O(1) in expectation: for each such weight X, X²≤XM for the largest M, and X^(t/m) is uniformly bounded for X≥1. Use the bounded expected pair products. Thus the largest-seam mark can be replaced in total variation by picking a designated seam weighted by its own contribution. Contributions from non-full-rank preceding cuts sum to O(1), using the deficiency estimates in the critical-window proof. For the remainder there is just a planted ordinary seam, weighted by a deterministic depth factor conditional on that event. Uniformly on every interior interval η≤j/m≤1−η, deletion produces an independent uniform tile of one smaller size up to an error tending to zero: condition on the nonzero first old column (which is deleted), and discard the old-block rank failure of probability O_q(q^(-2j)); omitted earlier marks have vanishing probability by the same deletion estimate. When a=1, the retained tile is even but the old reference is one larger, so its residual is qD−1. Finally the total endpoint mass lost is O_(q,t)(η), and the two depth Riemann sums are equal. This describes the *unscaled* additive residual alongside the macroscopic depth, a mark not specified by the moment crossover alone.

The archive [Lonely Runner triple Palm law](riemann_lrc_first_atom_conditional_phase_and_triple_palm_20261210.md) likewise separates the coarse frequency from the marked conditional law, but there the bias is in two real phases, not an incidence count over subspaces. The [projective Hall closure](gauss_pollock_projective_hall_closure_and_rank_two_decoder_20261210.md) is another place where passing to the actual annihilator removes redundant labels; it does not give this random quotient law. Compare also [Kevei's arithmetic renewal theorem](https://arxiv.org/abs/1609.07339) for context on lattice tails. Nothing from renewal theory is required here. The next test is to control pairs of distant marked seams at comparable depth and to separate their interaction from (2)'s no-extra-dimension correction in an unconditioned tail expansion.

## Exact checks

Replayed the affine cut identity at all pairs of cuts on 1,990 tiles over F_2 (size ≤5), F_3 (size ≤4), and F_5 (size ≤3): 59,351 comparisons. Independently checked 25,487 finite rank identities for q=2,3,4,5,7,8,9 and rectangular dimensions ≤10. The exact rank count N(m,n,r) used for this replay is L(m,r)L(n,r)·∏_(i=0)^(r−1)(q^r−q^i), and the identity tested is

    L(n−r,d) N(m,n,r) = L(n,d) N(m,n−d,r)
