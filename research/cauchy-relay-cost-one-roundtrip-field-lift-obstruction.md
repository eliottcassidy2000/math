# A cost-one return cannot lift the field quotient when the relay has few chambers

Let a finite relay group have c zero-cost chambers, after condensing reciprocal zero-ascent components. On each chamber height is constant. Assume p is an odd prime with p>max(3,c+2). If any nonsingleton chamber has height at least 2, the field quotient
\[
 G/O_p(G)=\prod_I SL_{n_I}(\mathbb F_p)
\]
does **not** split. In particular a two-chamber relay with a tall matrix chamber does not split for any p≥5, even when its round trip costs exactly one. This extends [Littlewood's cost-at-least-two obstruction](https://github.com/eliottcassidy2000/math/blob/77777c901fad1b0852dc75434665cf6e17cb0f00/research/littlewood-relay-reductive-shadow-lifting-obstruction.md); it uses the [block router](https://github.com/eliottcassidy2000/math/blob/679abf0dc1e7c551beced1df76ca14f344d02b7f/research/automorphism-tower-relay-network-full-block-normal-form.md) only for the divisibility of cross entries and the exact field quotient.

Choose the quotient element that is one elementary transvection in the tall chamber I and identity in every other field block. Let g be any lift and N=g−1. We show the I,I block of g^p is not identity modulo p². Expand
\[
 (1+N)^p=1+pN+\sum_{k=2}^{p-1}\binom pk N^k+N^p.
\]
Modulo p the I,I block of N is a nonzero square-zero elementary matrix X, and the other diagonal blocks of N are zero. Any closed walk making a cross-chamber excursion has positive cost, since a cost-zero return would join the chambers. Hence (N^k)_(I,I) vanishes modulo p for k≥2. The intermediate binomial terms vanish modulo p². It remains to show (N^p)_(I,I)=0 modulo p².

Expand that matrix power into walks of block entries. Any term of total valuation at least two dies. A term without a cross-chamber excursion and with at most one p-divisible factor has length at most three: between such factors it can use at most one X since X²=0. A term with a cross-chamber excursion has already spent at least one digit. Thus if it is to survive it has exactly one excursion of cost one, and at all intermediate chambers N contributes no diagonal step (those diagonal blocks vanish modulo p). Removing the stays in I, a closed chamber walk of cost one is simple: a proper closed subwalk and the complementary closed subwalk would both have positive integral cost. Consequently the excursion uses at most c moves, with at most one X before and one X after. Such a term has length at most c+2. These bounds exclude every potentially nonzero contribution to (N^p)_(I,I). The walk argument can be done with integral representatives of the mixed-height matrices; the maps between distinct heights are divisible by the required powers, so reducing at intermediate blocks does not create additional terms in a surviving output coordinate.

Therefore the I,I block of g^p is 1+pX modulo p², nonidentity because I is tall. Every lift of the chosen order-p field element has order exceeding p, ruling out a section. When all nonsingleton chambers have height one, the internal field blocks still supply the section from Littlewood's calculation. This result does not settle cases with many chambers at a fixed small p, where a cost-one cycle can be long enough to contribute to N^p.
