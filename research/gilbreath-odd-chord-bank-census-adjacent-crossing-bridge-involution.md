# All-order census of minimum odd cyclic repair banks

Let C_n(q) count connected matchings on 2n labeled cyclic endpoints, weighted by q per crossing, and let C_n=C_n(1). The [odd-port split](https://github.com/eliottcassidy2000/math/commit/c9aaa58287788cb03f235a0c822aa4ba172ccd44) identifies an optimum bank on 2n−1 fault ports, with its double port fixed, with a connected matching on 2n endpoints whose two marked adjacent endpoints belong to crossing chords. Write A_n(q) for the corresponding marked-crossing polynomial (counting the inserted crossing in the split diagram). For n≥2,
    (1+q) A_n(q) = q [ C_n(q) + sum_{k=1}^{n−1} C_k(q) C_{n−k}(q) ].
In particular the total number of labeled optimum odd banks, with the double port not fixed, is
    (2n−1) n C_n / [2(n−1)].
It gives 3, 15, 126, 1395, 18678, 289926 at t=3,5,7,9,11,13.

## Adjacent swap and bridges

In a connected matching with more than one chord the two marked adjacent endpoints cannot be partners (such a chord would be isolated). Swapping the two positions changes only whether their two chords cross, leaving every other crossing alone. Thus it pairs the connected diagrams without the marked crossing with the connected diagrams where the marked crossing is **not** a bridge in the crossing graph, adding one crossing.

If the marked crossing is a bridge, removing it by the same swap yields two connected components of the crossing graph. With exactly two such components, their endpoint sets are two complementary consecutive blocks in cyclic order: the second connected family must lie entirely in one gap between endpoints of the first, since it neither crosses nor touches the first family. The marked positions belong to different blocks, so one block boundary lies between them. There is exactly one choice of the other boundary for each even length 2k of the block containing the first marked position. Within each block there is an independent connected matching. Conversely swapping the two marked adjacent positions in such a diagram adds precisely the marked crossing and joins the two components, with that crossing a bridge. Their contribution is therefore q times the convolution.

Writing A_n(q)=q(C_n(q)−A_n(q))+q sum C_k(q)C_{n−k}(q) gives the stated polynomial identity. At q=1, apply Stein's recurrence C_n=(n−1) sum C_k C_{n−k}; see [Courtiel–Yeats–Zeilberger, Connected Chord Diagrams and Bridgeless Maps](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v26i4p37). This is the A000699 census on labeled cyclic positions, not A000568's tournament count. The numerator also shows that a uniform connected matching has a crossing at the particular adjacent pair with probability n/[2(n−1)], and conditioned on a crossing it is a bridge with probability 2/n.

Direct perfect-matching enumeration through n=7 independently checked the pairs (marked crossings, marked bridge crossings): (1,1), (3,2), (18,9), (155,62), (1698,566), (22302,6372). The formula counts unrestricted quotient banks, not their physical dyadic lifts; the q-weight is the split-diagram crossing weight.
