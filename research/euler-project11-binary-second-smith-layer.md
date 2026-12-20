# The second mixed Smith layer for one odd and one even translation

Over Z₂ on degree <N, take one odd shift and one even shift of valuation s≥1. The nonzero Smith factors with valuations exactly s and exactly s+1 occur with counts, respectively,

    floor(N/4),    floor((N+2)/8) + 1[N≡3 mod 4].

The first count was obtained in [the mixed first-layer calculation](https://github.com/eliottcassidy2000/math/blob/764e8b025b25ed17786200d85d4e64f7505c60a4/research/euler-project11-mixed-smith-first-layer-all-cutoffs.md). The second count is independent of the depth of the even shift, not just of its unit part.

Put T=Δ₁ in the ordinary polynomial lattice. An odd shift equals T times a commuting integral unit, by the translation geometric series. When s=1, the even shift equals (2T+T²) times a commuting integral unit: compare it with shift 2, and again use that the quotient step is an odd integer. Thus the operator reduces exactly to T²(2+T). In the monic falling-factorial basis, column e≥2 has entries
    
    2e(e−1) at row e−2,
    e(e−1)(e−2) at row e−3 when e≥3.

The latter is the only possible unit *after dividing by 2*, and it is a unit exactly at e≡3 mod 4. The former entry has valuation 1 after dividing by 2 exactly at e≡2 or 3 mod 4. In each complete pair of columns e=4j+2,4j+3, the unit in the second column shares its row with the first column's diagonal. Their other entry in the second column is even. Clear the shared row using the unit: the remaining diagonal in that pair becomes a multiple of 4. The first column can also have a superdiagonal, but at e=4j+2 its coefficient after dividing by 2 contains the additional factor e−2=4j, making it a multiple of 4 (or zero). Clearing the unit row cannot create any entry of valuation one elsewhere: the only other entry in the pivot column is even, and the only other column in the pivot row was even. Different pairs have different pivot rows. Among columns e≡0 or 1 mod 4, the diagonal is always divisible by 4 after dividing by 2, but the superdiagonal in a column e=4j+1 has valuation v₂(4j)−1. It has valuation one precisely when j is odd, i.e. e≡5 mod 8, and lands in row e−3≡2 mod 4, disjoint from the pivot rows and from the boundary entry. Together with the unpaired last column e≡2 mod 4 when N≡3 mod 4, these are all the residual valuation-one entries. They occur in distinct rows and columns, so dividing the residual by 2 and taking its mod-2 rank counts them. The number of columns 5,13,21,… below N is floor((N+2)/8).

The argument just computed valuations after dividing by 2. For a general even shift of depth s>1 one returns to the exact reduction Δ_even∼2^s D and Δ₂∼2D. Thus changing the depth multiplies every nonzero factor by 2^(s−1) up to integral equivalence; the two counts follow. This is an ordinary integral polynomial result, not a claim about higher Witt gluing.
