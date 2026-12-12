# Four-site Gram probes: exact blind bases and a fixed-weight detection bound

This extends [Lagrange's fixed-weight deck rigidity](https://github.com/eliottcassidy2000/math/commit/f47093be881a84c1fa99c93dcbc85665f9925682). Write B for the skew ±1 adjacency of a tournament of order n≥4, G=BBᵀ, and G's four-site contrast as G_iu−G_ju−G_iv+G_jv, with i,j,u,v distinct. A contrast cancels every row-degree potential. The question here is what that cancellation actually hides.

**Classification.** Every contrast is zero precisely in these cases:
1. even order: skew conference;
2. odd order: doubly regular, or obtained from a doubly regular tournament by switching the arcs at one vertex;
3. the exceptional order-five block: a directed triangle Q, a high vertex h that beats Q, a low vertex l that loses to Q, and l→h.

Case 3 is unique up to isomorphism. Cases 2 (nontrivial switch) and 3 are not fixed-weight deck blind: they are blind only to the four-site contrast. Globally, a fixed-weight test sees their degree term.

## Proof of the classification

Vanishing four-site contrasts imply G_ij=a_i+a_j off the diagonal by the row-difference cocycle. This is the first step of Lagrange's argument, and his commutator identity applies without any sign weight: if s=B1, then Ba has entries −a_i s_i and

    (a_i−a_j)(s_i−s_j−2 B_ij)=0.

If all a_i coincide, even multiplicity of each nonzero eigenvalue of the skew square yields the original conference/doubly regular cases. Otherwise there are exactly two a-classes: three classes would give three pairwise score distances all equal to two. If each class had constant score, all cross-arcs would point from one class to the other, giving average score gap n rather than two. So one class P has two score values w±2 and the other class Q has only w. Every high vertex beats Q and every low vertex loses to Q. If r,l are the numbers of high and low vertices, averaging the scores inside Q gives w=l−r; totaling all scores gives 0=nw+2(r−l). Hence w=0 and r=l. In even order scores are odd, ruling this out. Now p=|P| is positive even and q=|Q| is positive odd.

Let a,b be the a-values on P,Q and write v for the ±1 vector on P distinguishing high from low. The cross block is v1_Qᵀ, and B_P1=(2−q)v. The equation (Ba)_P=−a s_P is (2−q)a+qb=−2a, or (q−4)a=qb.

If q≥3, B_Q has row sums zero and B_QB_Qᵀ has diagonal q−1 and all off-diagonal entries 2b−p. Its vanishing row sums give 2b=p−1. If q≥5, we get 2a=q(p−1)/(q−4)>p−1, but a high/low pair has q contributions −1 from Q, so its Gram entry 2a≤p−2−q. If q=3 instead, 2a=−3(p−1) and G_ij≥−(p+1) force p=2. The orientations above then give precisely case 3, and direct multiplication gives G_ij=−3 on the high/low pair, +1 within Q, and −1 across, all additive.

If q=1, |B_P1|²=p. Also G_PP=B_PB_Pᵀ+vvᵀ and v has sum zero. Evaluating the additive Gram expression on 1_P gives p=p[p+2a(p−1)], so 2a=−1. The equation (q−4)a=qb gives b=3/2. The Gram off-diagonal is −1 inside P and +1 across; switching the singleton makes every off-diagonal −1. Conversely that precise Gram matrix comes from any one-vertex switch of a doubly regular tournament. Exhausting labelled orders four, five and six gives 16, 40 and 0 contrast-blind bases respectively; all 40 at order five are the exceptional type.

## No large atom can hide a nonconstant four-site sector

For a uniformly random k-subset S with 2≤k≤n−2, put
`λ=(k)_2 (n−k)_2/(n)_4`.
If a contrast is nonzero, then no particular five- or six-deck can occur on more than 1−λ of the k-sign choices. Indeed fix a contrast witness i,j;u,v, condition on choosing exactly one from each pair and on the remaining k−2 vertices, and compare the four equally likely choices. The alternating difference of their cuts of G is nonzero, so at least one has a different cut from any proposed common value. The conditioning event has probability 4λ. By the switched-triangle ledger the cut is detected in both decks. At central weights λ tends to 1/16. For either exceptional additive case, the cut's variable part is (n−2k)∑_(i∈S)a_i: a single unequal pair similarly gives a bound of 1−k(n−k)/(n(n−1)) on any atom. Here even exact balance is not a concern, since these exceptions have odd n.

For a quantitative split of the actual cut variance, decompose the off-diagonal weights as γ+a_i+a_j+H_ij, where ∑a_i=0 and H has zero row sum and diagonal. Set μ=k(n−k)/(n(n−1)). Then

    Var(cut) = (n−2k)^2 μ ∑_i a_i² + 4λ∑_(i<j) H_ij².

The variable terms are (n−2k)∑_S a_i and −2∑_{i<j in S}H_ij; row-zero makes them orthogonal. In the square of the latter edge sum, products over unordered incident edge pairs total −∑H_ij², and over disjoint pairs total +(1/2)∑H_ij². The inclusion probabilities thus give (k)_2/(n)_2−2(k)_3/(n)_3+(k)_4/(n)_4=λ. This identifies exactly which sector balance deletes, without treating the loss as a numerical accident.

## Archive transfers

[Coherent Tate data up to twist](https://github.com/eliottcassidy2000/math/commit/62deef3ebf3c89baca5d96b964f15958a1d2726a) suggested treating the four-site invariant as a quotient that needs its own ambiguity theorem. [Two-step Cayley paths](https://github.com/eliottcassidy2000/math/commit/e75ff7321cc294007aa7bfc61862daf28eaa6892) suggested isolating a single exceptional block rather than bounding the entire matrix. [Near-rank-one Borsuk cutoff](https://github.com/eliottcassidy2000/math/commit/5b76252cc8c7bd75411407e9c0fc303b8e892d4f) suggested replacing exact blindness by a quantitative region where it cannot masquerade as blindness.
