# A matching proof of quarter-clearance loss at odd half-agreement

Normalize circumference to 2. Let N=2l with l odd and l>=3, with k=l+1 required agreements in the [calibrated-circle objective](https://github.com/eliottcassidy2000/math/blob/527bca2550e9a3d14da04b7e0b2950d85a59da38/research/tournament-clock-calibrated-noise-extra-references.md). For minimum consecutive gap delta>0, **every** layout satisfies

    g <= 1/2 - delta/4.

This supplies a short non-computational proof of the early upper bound in [Weil's exact ten-anchor curve](https://github.com/eliottcassidy2000/math/blob/47ec0f6aeeadbcefbbba64525afe8bf4d1be2547/research/weil-calibrated-ten-anchors-six-agreements-exact-spacing-curve.md) and applies to arbitrary nonperiodic banks at, for example, 14 and 18 anchors. The early bound is not claimed sharp at every size.

## The short-span graph must have a perfect matching

Write g=1/2-eta and q=(l+1)/2, and write S_j(i) for j consecutive gaps from vertex i. Since S_l(i) and S_l(i+l) sum to 2 and both are at least 2g, all l-spans are in [1-2eta,1+2eta].

For each vertex i, if both the clockwise and counterclockwise q-spans exceeded 1-g=1/2+eta, the l anchors with clockwise indices q,q+1,...,N-q would all lie strictly in its open antipodal interval of radius g. This contradicts the l-th-distance test. Thus the short q-span edges, those of length at most 1/2+eta in their clockwise orientation, cover every vertex in the cycle graph of step q. If delta>4eta, two consecutive short edges in this step order are impossible: combined they have l+1 gaps, hence length at least 1-2eta+delta>1+2eta. Consequently they must form a perfect matching.

If q is even the step graph is two odd cycles: gcd(q,2l)=2 because l=2q-1. That gives the contradiction at once. If q is odd it is one even cycle, so the matching uses all q-spans starting at indices of one parity. Call this parity even and put E=sum of its l gaps. Summing the short spans counts each even-start gap (q+1)/2 times and every other gap (q-1)/2 times:

    q-1+E <= l(1/2+eta), hence E <= 1/2+l eta.

Summing the l-spans of those same starting indices gives

    l-1+E >= l(1-2eta), hence E >= 1-2l eta.

Thus eta>=1/(6l). If delta>4eta then delta>2/(3l). Yet every even-start gap is at least delta, so E>=l delta. Combined with E<=1/2+l eta<1/2+l delta/4, this gives delta<2/(3l), a contradiction. All arguments use the open interval correctly, retaining non-strict inequalities on a boundary read.

## Ten anchors, including the breakpoint

For l=5, another necessary bound is g<=1-3delta: all five anchors at indices i+3 through i+7 have antipodal distance at most 1-3delta, since each end is at least 3delta from i in its respective direction. The two bounds meet at delta=2/11.

Below the breakpoint use Weil's gaps (A,delta,A,delta,delta,A,2delta,A,delta,delta), with A=1/2-7delta/4. For an explicit endpoint check use cuts (2,3,4,6,6,7,8,10,11,12) in the lifted indexing. For each i from 0 to 9, the clockwise span from i to the cut index is at most 1-g, and to five beyond that cut is at least 1+g. At delta=0 these are 1/2 and 3/2 throughout. At delta=2/11 they belong respectively to {4/11,6/11} and {16/11,18/11}. Linearity establishes these inequalities throughout. The five-gap arc test follows because every five-gap span contains at least two A gaps, hence is at least 2A+3delta=1-delta/2.

Above the breakpoint take nine gaps delta and one gap 2-9delta. Every two-gap arc is at most 2-8delta<=3delta. From each anchor at least one of the two three-gap arcs avoids the large gap and has length 3delta. Thus at least five other anchors are outside the open antipodal interval of radius 1-3delta. Every five-gap arc is at least 5delta>=2(1-3delta). This proves the exact final branch as well. Compare [Lagrange's general final-branch construction](https://github.com/eliottcassidy2000/math/blob/0edee2a04600ab806c2ecf1d98787ed02ec7f2c2/research/tournament-clock-high-clearance-tail-and-all-extremizers.md).
