# 213 — One universal additive packet for every mixed p-primary quotient

Dec 23, 2026. Cycle pass 5/223. [Source 213](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000213-additive-basis-conjecture-proof) proves the additive basis conjecture for prime powers using climbing levels and alternating products. Its group theorem applies to arbitrary finite abelian p-groups, while its small additive basis corollary is stated for equal cyclic factors Z/q. Read abstract, intro, levels proof, group ring mechanisms, full-product span lemma and small-basis corollary. No Lean rerun. Combining those specific ingredients gives an exact mixed-exponent refinement and a universal quotient selection property.

## Theorem

Let G=⊕_{i=1}^n C_{p^(a_i)}, all a_i≥1, and Q=p^(max a_i). Let B be a multiset in G. Assume that for every proper subspace W of G/pG,

    # {v∈B : v mod p∉W} ≥ 2(Q−1) codim W−1.

Then B contains a single labelled packet P of size (Q−1)n which has the following property: for **every quotient** H of G, and every surjection π:G→H (including all choices of quotient coordinates), there exists a subpacket P_H of size

    D(H)=∑_j (|C_j|−1)

for cyclic p-primary factors C_j of H, whose images have subset sums equal to all of H. The packet P is chosen independently of H, π, and the target element. In particular B has an additive basis of size D(G). The hypothesis holds for any 2(Q−1) generating sets, and continues to hold after one arbitrary element is removed from their union.

The size D(G) for extraction is the sharp worst-pool bound: for repeated copies of the same cyclic coordinate generating set, one must use at least p^(a_i)−1 copies of the i-th generator to cover its cyclic coordinate; hence at least D(G) in total. This does not claim D(G) is a lower bound for arbitrary unrestricted additive bases (binary place-value generators can be much shorter).

### Proof

Let A=F_p[x_1,...,x_n]/(x_i^Q), and regard v mod p as a linear form l_v in A using the chosen cyclic generating coordinates. Source 213's full product theorem for linear forms (forms.tex) ensures a packet P of exactly (Q−1)n members with nonzero product ∏_{v∈P}l_v in A. Its coefficient at the unique top monomial is nonzero.

The source's span lemma is the key: products over all subpackets of P span the entire graded algebra A, separately in each degree. This follows from translating the socle product z→z+s in the two-copy truncated algebra; Q being a p-power makes the translation a homomorphism, and binomial coefficients of Q−1 are units modulo p. Every monomial is thus in the span of subproducts of its own degree.

Now choose any quotient π:G→H and cyclic decomposition H=⊕_j C_{p^(b_j)}. The induced linear map G/pG→H/pH is surjective: any class mod p in H has a preimage in G. The group algebra of H is

    F_p[H]≅F_p[y_1,...,y_m]/(y_j^(p^(b_j)))

with y_j=X^{h_j}−1, and its augmentation-graded algebra is the same monomial algebra. The linear forms l_v map to the linear parts of X^{π(v)}−1. Because every b_j≤max a_i, all their Q-th powers vanish by Frobenius. Thus this linear map induces a *surjective graded algebra map* A→F_p[y]/(y_j^(p^(b_j))).

The span lemma now implies that subproducts of P of size D(H) span the target's unique top degree, so at least one such subpacket P_H has a nonzero image. Replacing its linear factors by X^{π(v)}−1 does not change this product: every higher term lies above the top degree and vanishes. Thus in the group ring

    ∏_{v∈P_H}(X^{π(v)}−1)
      = c∏_j y_j^(p^(b_j)−1)
      = c ∑_{h∈H}X^h,  c≠0.

Expanding the left side proves each h occurs as a subset sum. For the trivial quotient use the empty packet. For the generating-set consequence, every generating set projects to a spanning set of G/pG and contributes at least codim W elements outside W. The last robustness statement follows because removing one element reduces each cut count by at most one.

## Heterogeneous boxes and marks

The proof actually gives a polynomial statement: after finding a full uniform packet over characteristic p, every surjective degree-one chart into any truncated polynomial ring with individual caps ≤Q−1 admits a subpacket whose product hits any designated nonzero top monomial. Indeed each graded degree is spanned by subproducts, and the chart annihilates Q-th powers. One need not change bases to preserve a nonuniform cap ideal; the uniform packet precedes the heterogeneous map.

Example G=C₄⊕C₈⊕C₈, n=3, Q=8. Fourteen generating sets suffice, and one packet of size 21 works for all quotients. The group itself requires at most 3+7+7=17 selected members from that packet, C₄⊕C₂ requires 4, and C₈ requires 7. These are support counts, distinct from binary information dimension log₂|G|. This exactly matches a Ferrers column capacity sum, not just the largest column times row count.

The [211 rectangular-jet capacity theorem](https://github.com/eliottcassidy2000/math/commit/7e66eb56e89a0ddb06c45276c2262fdebb985c3b) isolates digit obstructions when nonlinear jets are evaluated. Here uniform top-product span is a complementary construction: the uniform shared frame is retained until a specific p-primary quotient and its cap profile is requested.

## Historical joins

- [Aliquot 20/28/36 three-way dyadic table](https://github.com/eliottcassidy2000/math/commit/bf8fb83406c8fdf6cc687359bf7bb96df20fad1f): its repeated-prime axis pays an exact geometric sum rather than a product of labels. Here D(G) is an exact additive capacity over cyclic factors and the quotient packet proof preserves the distinction between repeated and distinct prime powers.
- [March Pisano mod-five recurrence classes](https://github.com/eliottcassidy2000/math/commit/23a48d1eb8d0b37147c3810c882c56e15965b295): agreement of a reduced recurrence is determined by its named coefficient. For our full product the tangent form modulo p suffices because higher augmentation degrees are killed exactly at the selected target top degree.
- [October 8×8 chessboard rings and scaffold weaving](https://github.com/eliottcassidy2000/math/blob/dc3f9d83a061c0fa9d98a7b56579a25e900a9279/05-knowledge/results/chessboard_weave_20261006.md): the ring and parity scaffold views share a board while retaining different marks. The packet above likewise uses one carrier for every quotient profile; unlike that geometric analogy it has a proof of all-target coverage.

Scope: this does not show p bases always suffice, and says nothing about the source's separate mixed-prime-modulus open problem. It establishes a uniformly chosen extraction bank and sharp worst-pool trimmed size for mixed p-primary groups.
