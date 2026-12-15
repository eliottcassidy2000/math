# Literal aligned dyadic cells realize almost optimally balanced cubic first panels

The [unrestricted cubic comparison benchmark](https://github.com/eliottcassidy2000/math/blob/688a4b218fe11759d600a9559ff2153a1bf0895c/research/comparison-series-cubic-core-exact-two-batch-budget.md) has first-panel lower bound ceil((N+x)/(3x)) on the largest series class when N+x cells are read. This note realizes it **within two edges** using only aligned dyadic comparisons for every split N=2^(a+b), a,b≥3, x=2^(a−1). It supplies the first panel, not an unrestricted repair bank disguised as dyadic comparisons.

## Three ports in a Gray fiber

Let L=2^b. Use the binary reflected cyclic Gray order g(i)=i XOR (i>>1) on a fiber Q_b. For any odd t between 3 and L−3, take i=(L−1−t)/2 and j=(L−1+t)/2. Then i and j are bitwise complements, so g(i) XOR g(j) is just the top bit. Thus the cycle has an actual aligned chord from i to j spanning t cyclic steps.

Use i as the hub. Keep the cycle, add this chord, and delete the step immediately before j along the t-step arc from i to j. Delete one additional cycle edge in the complementary arc. Now the spanning graph in the fiber is a tripod: one arm follows the first arc up to the first deleted edge, one starts with the new chord, and the remaining arm goes backward around the original cycle. The first arm has length t−1, the other two sum to L−t. Choose t−1 to be the nearest available even integer to (L−1)/3 (for L≥8 it lies in the permitted range), then put the second deletion so the remaining two lengths differ by at most one. The largest arm has length at most ceil((L−1)/3). When L≡1 mod 3 and (L−1)/3 is odd, use t−1 one *below* it, in which case the bound is ceil((L−1)/3)+1. In all cases the sharper uniform bound floor((L−1)/3)+1 holds. The three distinct endpoints are named ports.

## Core and comparison counts

On Q_a take a Gray cycle on Q_(a−1) in each of its two layers, plus corresponding matching edges. This is a cubic 3-edge-connected prism. Color the two cycle directions in alternate colors along each even cycle, and the matched layer direction with a third color, so every vertex has exactly one edge of each color.

Replace every core vertex by the *same* Gray tripod in its Q_b fiber. Join like-colored ports across the associated core edge. This is a one-bit move in the core coordinate since the fiber address is unchanged. Inside each fiber every tripod edge is one-bit as well. The resulting graph is a spanning subdivision of the cubic core, with N+x distinct aligned cells. Its series classes are exactly the replaced core edges. If arm lengths are l_1,l_2,l_3, their sizes are 2l_i+1, with mean (2L+1)/3. The largest is at most 2floor((L−1)/3)+3, at most two above ceil((2L+1)/3)=ceil((N+x)/(3x)). The three entire arc lengths, including the joins, are all explicitly physical, and clean transcripts stop after the first panel.

For an actual dyadic two-batch decoder one still needs a second-panel theorem: given a suspect subdivision chain, contract other edges and find enough interval tests whose representative vertices differ by an allowed dyadic stride. The non-dyadic second-panel optimum cannot be imported from the cubic lower bound. This note isolates the unresolved part to within-class queries rather than first-panel diagnosis and separates both from proving any property about integer prime gaps.
