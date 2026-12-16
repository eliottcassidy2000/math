# Two wraps already suffice for raw pentagon classification on the 30-wrap layout

There is a distinction between finding a class witness and minimizing its **number** of reads. The first [30-wrap rooted layout](https://github.com/eliottcassidy2000/math/blob/f48e4aea600b655a4541dd66407319269e13e28b/research/petersen-one-triple-query-six-adaptive-class-reads.md) admits a class decoder on either signed rail under the much smaller product cap P<3M, for every one of its six pentagon splits. It tolerates one wrong physical report and needs neither the hidden scale nor which of its two actual merger orders is present. The product cap P<2M, by contrast, makes the class unidentifiable even from every cell and with no errors. Thus the **minimum integer wrap cap is two** for this layout and objective, at sufficiently large roots. This does not optimize the reading budget at wrap two.

## General raw separability criterion

Let the finitely many scale pairs have m_i=α_i M+O(1) and m_i+12, distinct positive α_i with min α_i=1. Fix an integer W and the cap P<(W+1)M. Assume no α_i equals W+1, to avoid the bounded-offset boundary case. Every scale with α_i>W+1 is unwrapped for all allowed products once M is large. Their raw parity is just P mod 2, independent of the scale or branch. If two of them have opposite classes, no adaptive decoder can distinguish those hypotheses.

Conversely consider any pair α_i<α_j where α_i<W+1. Choose a fixed open interval with closure in

    (α_i, min(2α_i, α_j, W+1)).

For P/M in that interval, both branches at i have quotient 1 and both branches at j have quotient 0, uniformly once M is large. Because orders are odd, the cell residues at these scales have opposite parity; the same bit separates all four branch combinations across the two scales. There are arbitrarily many *distinct square products* with P/M in that interval for large M: the number of eligible consecutive integer coordinates grows proportionally to sqrt(M). Their coordinates are all far smaller than the minimum order, and one can choose different products for all finitely many scale pairs. For one report fault choose three distinct such cells per opposite-class scale pair (and for e faults choose 2e+1). Their receipt words have cross-class Hamming distance at least 2e+1, which is sufficient for deciding the class even in the presence of e wrong replies. No knowledge of hidden scale is used. Thus a finite reliable classifier exists **if and only if** the still-unwrapped scales lie in at most one of the two classes.

## Application to the concrete rooted layout

In the named vertex order 0,…,9, the leading ratios are

    (1,21/11,26/11,27/22,126/121,156/121,216/121,336/121,16/11,36/11).

The six pentagon partitions use shore masks 55,109,203,242,391,484, where bit i marks the first class. Above 2 there are three scales {2,7,9}, and each of the six masks splits that set between the classes. Above 3 there is only one scale, 9, so the criterion applies regardless of the partition. A direct construction uses at most 27 physical cells for one fault: for each of the nine scales below 3, choose three diagonal products just after its first-wrap slope, before any larger scale wraps and before its own second wrap. For a pair of opposite classes, the three cells of their smaller scale separate both branches of that pair. Each such interval has macroscopic width, so these products can all be distinct. This loose upper bound can be reduced by sharing raw witnesses and does not compete in read count with the [six-fixed-read raw proof](https://github.com/eliottcassidy2000/math/blob/d1e75c53f91a1755fb723a2befc8b0856f6b33c6/research/fermat-collatz-six-raw-parity-reads-and-petersen-third-endpoint.md) at a larger product cap.

The two rails change only the bounded offsets. For example the layout exists on the infinite root progressions M=223017 mod 371712 (plus) and M=148683 mod 371712 (minus); substitute the displayed affine orders and the usual offset reflection to check all ten congruences modulo 1536. The square witnesses do not impose extra congruence conditions, so are simultaneous on all sufficiently large roots in those progressions. No named edge or shared flip support is needed. This is why the full-support, calibrated-incidence, and raw-class minimum-wrap problems have different answers.
