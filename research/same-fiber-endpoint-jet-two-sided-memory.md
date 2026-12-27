# Same-fiber endpoint jets remember opposite ends of a substitution tower

Work over F2. Mark distinct vertices u,v. Let G(t) count simple directed connecting paths from u to v, and S(t) count ordered disjoint paths with the first starting at u and the second ending at v. A term t^j records j used vertices other than u,v, and singleton paths are allowed in S. This extends the [proper-host endpoint observer](https://github.com/eliottcassidy2000/math/blob/01022ece25e20ef50f4065ce0ed2c362882b4345/research/two-endpoint-parity-four-bit-minimum-and-recursion.md) and the [endpoint-pack recursion](https://github.com/eliottcassidy2000/each-problem/commit/dd255b4d09465212f3852d43735cefad28dbe198).

At one level take a quotient tournament with distinguished vertex r. Both marks are in the fiber at r. Outside fibers have sizes m_i≥1 and arbitrary tournament interiors. Let m=Σm_i and put
```
D(t) = Σ_(simple directed cycles through r) ∏_(i on cycle, i≠r) ((1+t)^m_i + 1).
```
Count each cycle once starting at r. Then **G_new=G+D S, S_new=(1+t)^m S** as polynomials.

## Lifting proof

Project to maximal fiber runs. Two spare runs in any one fiber cancel by swapping, preserving the support, even if the runs belong to different members of the ordered pair. In a connecting path, a third run in the marked fiber is a spare between two excursions from r; swapping the two quotient excursions is an involution even if the runs in the marked fiber are held fixed. The surviving noninternal connecting words therefore use exactly one root-return cycle and no other repeated vertex. Conditional on choosing a nonempty subset of any outside fiber, its unmarked run has odd multiplicity by Rédei. This proves the formula for G.

In the pair, concatenate the second quotient word (which ends at r) with the first quotient word (which starts at r), identifying the common marked root slot. With just two marked-fiber runs, this gives an ordinary simple quotient path with a unique cut at r. For any chosen set of active outside fibers the number of these paths is odd by Rédei. Thus every chosen subset of outside sites has multiplier one. With a third marked-fiber run the joined walk instead has two root occurrences, either one of which is a legal cut. Cut-swapping pairs the words with all selected subsets and internal runs fixed. This proves the formula for S.

## Two exact memory windows

For consecutive outer hosts let m_j be their added sizes, M_j=m_1+...+m_j, and D_j their cycle polynomials. Then
```
S_h=(1+t)^M_h S_0,
G_h=G_0 + S_0 Σ_(j=1..h) (1+t)^M_(j-1) D_j.
```
For the order-d jet at 1 (modulo (t+1)^d), every contribution after M_(j-1)≥d vanishes. For the top d coefficients relative to the final available degree n_h−2, every contribution with M_h−M_j≥d vanishes, by the degree bound. In the latter case the original G_0 already vanishes if M_h≥d. The jet at 1 depends only on the first host strata until d sites have been added; the top jet retains only the final host strata until d sites have been counted backwards, together with the initial S_0 and size metadata. A stratum crossing either boundary is retained whole, not cut.

In particular the first derivative of G at 1, the vertex-length-parity bit, cannot change after at least two outside sites have already been added. That threshold is real: start with the two marked vertices, first add a one-way singleton, then use a directed triangle with two singleton outside fibers. The second host adds t²(1+t) to G, changing the first derivative, even though it does not change G(1). Apply the same formula in both endpoint directions if computing the mod-4 Hamilton flip read. These are marked same-fiber upper bounds; changing the endpoints, splitting them, or claiming the integer flip magnitude is outside scope.

## Replay

525 seeded host levels, in towers of up to three levels and expanded boards up to eleven vertices, agreed in every coefficient. Direct replay uses endpoint-mask DP: sum connecting paths by popcount(mask)−2; for the pack sum the products of the start-mark and end-mark path counts over disjoint masks at popcount(union)−2. For the host formula enumerate the simple rooted quotient cycles and multiply the displayed binomial factors. No scalar substitution in a squarefree ring is needed.