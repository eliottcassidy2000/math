# The remaining order-244 terms need only connected graphs

At degrees 18 and 20 the [rooted ledger](PALEY-243-LINE-DEGREE-14-AND-WEIGHTED-DEGREE.md) works modulo 243, so a disconnected quotient graph no longer vanishes just because of its extra factor 81. Nevertheless **all three remaining degrees 16,18,20 can still be computed by a compiler that discards disconnected graphs**. The reason is a formal logarithm, not an assertion that each disconnected term is harmless at this precision.

Write P(z)=per(I+zB), with B the 81-row Paley line quotient. Put C_j=[z^j]P and A_j=[z^j]log P. Then

    A_j ≡ C_j mod 243   for j=16,18,20.

Moreover, A_j is exactly the portion of the partition-Möbius expansion whose initial quotient graph is connected. If a connected quotient graph becomes disconnected during a degree-two reduction, its term is zero at any of our working moduli. These facts remove the proposed special treatment of two surviving components for k=18,20, but do not evaluate the connected ledger.

## Why the logarithm picks out connected identifications

For general k, expand k!C_k as the sum over permutations σ on k labels and set partitions π of those labels, weighted by μ(π) times the signed homomorphism sum of G_(σ,π). Here the directed edges are i→σ(i), with initial vertices in each block of π identified. This is injectivity Möbius inversion on the principal-permanent expansion. A loop is zero, as always.

The connected components of G_(σ,π) decompose the original k labels into unique disjoint sets. Each component is a union of cycles of σ and a union of blocks of π. Conversely such data on disjoint sets combine, without new edges or blocks, to give the original pair (σ,π). Both weights multiply: μ factors over blocks, and the homomorphism sum has no injectivity condition on the quotient, so maps on its separate components are independent. The labeled exponential formula therefore expresses P as the exponential of the generating series of connected data, over the rationals. In particular extracting log P means imposing connectivity **at the moment of forming π**.

For connected data one can still restrict to even cycle types. Pair each permutation containing an odd cycle of length ≥3 with its reversal on a canonically chosen odd cycle (say the one containing the smallest label among odd cycles). Its undirected quotient graph, hence connectivity and μ, is unchanged while skewness reverses the sign. Fixed points give loops. This gives the same cycle-profile weights as the rooted compiler, with connectivity as a condition on π.

## Why one connected calculation suffices for the desired modulus

Write X=P−1. The earlier exact results give C_j≡0 mod 243 in all positive degrees ≤14 and above 20: odd C_j vanish, the low and high even degrees follow from the [rank screen](PALEY-243-LINE-RANK-SCREEN.md) and [rooted cancellations](PALEY-243-LINE-ROOTED-GRAPH-REDUCTION.md). For the three remaining degrees the rooted identity j C_j=81 D_j gives valuation at least 4 at 16 and 20, and at least 2 at 18. So every coefficient of X is divisible by 9.

In log(1+X), terms X^m/m for m≥3 have valuation ≥2m−v₃(m)≥5 coefficientwise. In X²/2, the only possible coefficient nonzero modulo 243 comes from C₁₈² z³⁶: any other product has valuation at least 6. Thus the stronger coefficientwise relation is

    log P ≡ P−1 − (C₁₈²/2) z³⁶ mod 243.

This proves the equality at 16,18,20. It also shows why **an arbitrary disconnected term** of the original permanent expansion need not vanish at the high-precision working modulus, even though its aggregate does in the degrees of interest.

For a degree-two vertex of a connected rooted graph, apply B²=−243I+3J in the line-quotient recurrence. At any working modulus dividing 243 this is three times deletion of the vertex and incident edges, with an orientation sign. If the deletion disconnects the residual graph, its rooted homomorphism sum has an extra factor 81 from independent translations of the additional component. The reduction has already supplied 3, hence the combined term is divisible by 243. Thus **both** initial and newly formed disconnected graphs may be pruned in the connected-log compiler, but for different reasons.

A possible further check is degree 36 of the connected series, which must be −C₁₈²/2 mod 243. It would detect whether C₁₈/9 is nonzero mod 3 without returning the sign. No value for this connected coefficient is asserted. The [seminar’s augmentation-ideal filtration](https://app.slack.com/archives/C0CR5PHT4LR/p1796899489812769) suggested enforcing a filtration before interpreting the finite arithmetic leftovers.
