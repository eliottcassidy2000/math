# Near a dyadic depth, two prime-residue windows leave only two boundary strips

In the [registered Weil board](https://github.com/eliottcassidy2000/abstract-structures/blob/30a2fbbb238b54c89405f748f6c0eb985769e3f4/research/grh-prime-power-ray-single-registered-tournament-board.md), distinct Fourier sectors must not be lost by averaging. For Gilbreath, a different character group indexes the **ordered sites** of the prime tape. Here some apparently separate tests are the *same* site character. The collision can be counted exactly and exhibits why separate marginal tests for the three windows are not enough.

## Exact three-window rank

Write b_i=(p_i−1)/2 mod 2 for successive odd primes p_0=3,p_1=5,…. Let Δb_i=b_i+b_(i+1) in F2. Absolute differences reduce to Δ modulo 2, so the normalized half-gap row at depth d−1 has parity Δ^d b. The statements below hold for any binary tape b.

Take a power of two P, an integer h≥0, D=P+h, and width w≥1 with w+h≤P. Test three length-w words:
```
A=(b_i,…,b_(i+w−1)),
B=(b_(i+D),…,b_(i+D+w−1)),
C=(Δ^D b_i,…,Δ^D b_(i+w−1)).
```
The A and B windows are disjoint. Condition on any fixed A and B. Up to a known affine shift, only the strips of h input bits starting at i+w and i+P remain in C. Indeed in F2,
```
(1+z)^D=(1+z^P)(1+z)^h.
```
After subtracting the known contributions from A and B, the strip starting at i+w can contribute only to the last min(h,w) outputs. It spans that entire suffix: use the coefficient +1 at shift h in (1+z)^h, giving a triangular minor. More explicitly the bit i+w+t (0≤t<h) has no contribution before output j=w+t−h, and a 1 there whenever 0≤j<w; choose the final min(h,w) bits. Similarly the strip starting at i+P can contribute only to the first min(h,w) outputs and spans that prefix: its bit i+P+t has its last possible contribution at output j=t, with coefficient 1 at shift zero; choose the first min(h,w) bits. The strips are disjoint and external to A and B since w+h≤P. Their output supports jointly have size r=min(w,2h). Thus the full three-window *rank is 2w+r*. In the gap between these two output supports every bit of C is determined by the two named source windows. At h=0 the whole relation is exactly C=A XOR B.

On independent fair bits, conditional on either pair of source words, every compatible C word occurs with probability 2^(-r). In particular the all-zero event has probability 2^(-2w−r), not generally 2^(-3w). When h=0 all three pairs of words are independent (the third is the XOR of the first two), but the triple is not.

## The actual-prime question, with a precise Fourier and tournament certificate

Keep the 2w source bits and only the r residual output bits in the prefix/suffix union (subtract the contribution of the named source bits). Let Y be this binary word of length R=2w+r. The three windows are zero iff Y=0. For any distribution on index starts, including the empirical distribution from consecutive primes, character orthogonality gives
```
Pr(Y=0) = 2^(-R) × (1 + Σ_(u≠0) E[(-1)^(u·Y)]).
```
If the named nontrivial characters all have bias at most ε in absolute value, the probability differs from the fair prediction by at most (1−2^(-R))ε. This is a concrete sufficient input, not a claim that ordinary GRH gives it. Even at h=0 the relevant characters can correlate residues at a specified **index lag** P, whereas the prime-count energy in the [unweighted GRH tournament](https://github.com/eliottcassidy2000/math/blob/7490ff944f4592eba1b9e9e81e79e71325f9249f/research/dirichlet-grh-one-unweighted-tournament-triangle-deficit.md) measures counts at a value cutoff. No deduction from one estimate to the other is supplied.

The same triangle-energy identity encodes this zero test in only 2R+1 vertices. Start with any regular tournament of that order. Choose R disjoint pairs, and reverse their arcs exactly where Y is 1. Each reversal changes two distinct scores by +1 and −1. For a tournament on 2R+1 vertices the deficit from the regular cyclic-triangle count is half the sum of squared score deviations from R. The deficit is therefore exactly the Hamming weight of Y, so the all-zero test reads one unlabelled scalar after construction. It does not retain the Walsh spectrum. This is the unit-amplitude matching variant of the GRH board's larger integer score shifts.

## One finite replay

With P=1024, w=6 and all starts whose entire test fits among the 664,578 odd primes below 10^7, an odd-prime sieve followed by the four- or eight-term XORs (two terms at h=0) gives:
```
h    starts    A=B=0   A=B=C=0   fair expectation for A=B=C=0
0    663549       24        24      162.00
1    663548       28         2       40.50
2    663547       29         0       10.12
3    663546       38         0        2.53
4    663545       33         0        2.53
5    663544       27         0        2.53
```
To reproduce C at start i and output j, XOR b_(i+j+t) and b_(i+j+P+t) over submasks t of h. At h=3 and h=5 there are eight terms, at h=1,2,4 four. No independence of overlapping starts is asserted, and even the two untransformed source runs are already rarer here than the fair prediction. Separately, binary row reduction checked the rank for all 2,793 eligible (P,w,h) with 2≤P≤64; the proof does not use the check.

The [earlier all-lane Pascal anchors](https://github.com/eliottcassidy2000/math/blob/087ac622e2950e05a432df73e60ef6c61bc4db55/research/littlewood-gilbreath-permanent-all-lane-two-valuation-shells.md) also use named index positions but certify a different object, namely permanent odd drivers from a fixed prime prefix. The present result removes duplicated tests in a joint run event. Neither establishes the uniform parity, odd-prime-divisibility or height controls in the [Chase–Hunter–Tao deterministic approach](https://arxiv.org/html/2607.08712v1).

## A lag control that holds both full word marginals fixed

Close this finite prime-residue tape into a cycle of M=664578 sites, only to define a permutation control. For every lag d, pair each width-six word at i with the width-six word at i+d mod M. Each marginal is exactly the same full word histogram at every lag. Let S be the set of starts with word 000000; here |S|=3670. The number of double-zero pairs is C(d)=|S∩(S−d)|. The exact all-lag mean is |S|²/M=20.266846… by the bijection from ordered pairs of starts to (first start, displacement). More generally any prescribed words with occurrence counts N_u and N_v have mean N_u N_v/M.

At lag 1024 the cyclic count stays 24, which is close to this fixed-marginal reference, not to the fair-bit 162. At nearby lags 1016 through 1032 the counts are
```
18, 25, 27, 24, 20, 16, 22, 23, 24, 28, 29, 38, 33, 27, 22, 22, 16
```
The wrap is an artificial control, not a claim about additional consecutive prime windows. Equality of even the full word marginals does not give equality of named-lag counts. Conversely this narrow set of lags and their mean do not show any asymptotic mixing or a special lag-1024 effect. At h=0 this control applies directly to the triple-zero event because C=A XOR B; when h>0 it controls only the two source windows, and a separate conditional boundary-strip test is needed.

## Controlling the boundary fingerprints as well as the word marginals

For a length-(w+h) word U define its width-w fingerprint F(U)=Δ^h U. At every i use the fat word U at i and V at i+P. The three-window event is exactly
```
first_w(U)=0,   last_w(V)=0,   F(U)=F(V).
```
This uses the dyadic factorization directly, so it also holds when the source and boundary strips overlap. For unrestricted cyclic rotations of V's origin through the same finite tape of M sites, let L_f count fat words whose first w bits are zero and fingerprint is f, and R_f count those whose last w bits are zero and fingerprint is f. The exact mean over all rotations is Σ_f L_f R_f/M, because each eligible ordered pair is counted once across all displacements. The rotation preserves both fat-word histograms, including their boundary conditionals. This is not a stochastic assertion about actual prime arrivals.

If 2h≤w and w+h≤P, the condition simplifies further: **both fat words must be all zero**. Indeed under the prefix condition F(U) is supported in the last h places, and under the suffix condition F(V) is supported in the first h. These supports are disjoint. Each remaining boundary-to-fingerprint map has a unit triangular minor, so zero fingerprints force both boundaries zero. Thus the reference in this range is S_(w+h)^2/M, where S_j is the count of zero words of length j. The exact nonempty match is not a test for unbiased residue signs. On the actual odd-prime tape fixed P,w,h allow infinitely many such matches; one sufficient case is a single homogeneous run of length P+w+h, which is provided by [Shiu](https://doi.org/10.1112/S0024610799007863). The finite comparison below addresses abundance at named lags rather than mere occurrence. The [all-width rank formula](https://github.com/eliottcassidy2000/math/blob/839cd5dd7bef97cc219ddfe700ee922925f8ecc6/research/gilbreath-three-window-rank-all-widths-complementary-dyadic-cap.md) handles linear dependencies outside the disjoint-boundary range; it is separate from matching these empirical fingerprints.

Reusing the 664,578-site finite cyclic control above, P=1024, w=6:
```
h   actual cyclic matches   mean preserving both fat-word histograms
0    24                     20.266846
1     2                     2.832450
2     0                     0.362758
3     0                     0.039979
4     0                     0.200630
5     0                     0.382419
```
Replay each fat word by submask XOR for F, tabulate L_f and R_f, then dot the two histograms. The bare fair-bit comparison predicted over ten matches at h=2, whereas the fixed-fat-word mean is below one. The observed zero is not evidence for additional avoidance after this control. The mean is not monotone for h≥4: the two fingerprint supports overlap, allowing some equal *nonzero* fingerprints. This comparison cannot infer uniformity in the prime height, in P, or in h.
