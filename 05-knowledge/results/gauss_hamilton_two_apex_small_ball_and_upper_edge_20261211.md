# Two-apex Hamilton compiler: uniform small balls and the upper-edge law

Use [Euclid's end-factor product](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1796989467457729) for iid fair mask words and two fixed wing vertices. The limiting normalized Hamilton count is 2Z, where Z=L L' for independent copies of the incoming first-contact probability L. The results below concern this limit, not deterministic Rule 30 masks or the integer range of counts.

Write r=2/3, a=log(2)/log(9/4), and b=log(2)/log(3/2).
* For each interval I of length delta, P(L in I) and P(Z in I) are O(delta^a), uniformly in I. Here a=0.8547556457..., and both limiting laws are atomless. The same bound holds with the first mask conditioned nonzero, for either factor and their independent product.
* Near the maximum, P(1-Z<=x) is asymptotic to P(D_1+D_2+D_3+D_4<=x), where the D_i are independent copies of (1/3) sum_j r^j epsilon_j for iid fair bits. The latter is x^(4b) times a continuous positive multiplicatively periodic function of x for small x, of multiplicative period r. In particular the upper-edge exponent is 4b=6.838045.... For one half replace four by two. The same exponents hold for guarded words. For two guarded ends the upper-edge equivalent is 16/9 times the unguarded one.

## A separated random subsequence inside a dependent first-contact probability

Sample the three possible run labels iid. Let T and S be the first indices of the two tested run labels, starting time at zero. Directly distinguishing the early first hit and forbidding the later label until its first hit gives
```
P(T=t,S=s) = 0                                   if s=t,
           = 2^(|t-s|-1)/3^(max(t,s)+1)            otherwise.
```
For fair independent rows A,B of the mask, L=sum_(s,t) A_t B_s P(T=t,S=s). Condition on B, put U=sum_s B_s/2^(s+1), and let c_t be the coefficient of A_t. The exact identity is
```
c_t = (1/3) r^t [sum_(s<t) B_s/2^(s+1)
                 + (2^(-t)/3) sum_(j>=0) B_(t+1+j)r^j].
```
The bracket differs from U by at most 2^(-t). The contribution at s=t is excluded even though the digits may both be 1.

First condition the initial mask to be nonzero. Fix that mask, choose a row with a first digit 1 as B, and condition on its entire continuation. Then U>=1/2. At indices t=8,10,12,... the coefficient ratios c_(t+2)/c_t are at most (4/9)(1+1/128)/(1-1/128)<1/2 and c_t is bounded above and below by universal positive multiples of r^t. Freeze the other A digits. For the remaining independent fair bits, if the first differing selected digit is at time t, the two sums differ by at least c_t minus the sum of later selected coefficients. The ratio bound makes this at least a fixed positive multiple of r^t. Thus cylinders of length k have mass 2^(-k) and separation at least a constant times (4/9)^k. Choosing a scale comparable to the interval length proves O(delta^a) for the conditional law, uniformly in B.

For unguarded L write L=3^(-K)Y with Y the above guarded law independent of K, the number of initial zero masks. Every accepted run assignment must use the neutral label until those zeros pass, and P(K>=k)=4^(-k). Summing the guarded interval bound costs E[3^(aK)]<infinity. To handle products it suffices to know E[L^(-a)] and E[Y^(-a)] are finite. In Y choose B_0=1. Restrict to a B-run hit at time 0, and the first A-run hit at the first later index t>=1 with A_t=1. That t is geometric with parameter 1/2 and Y is at least 2^(t-1)/3^(t+1), so E[Y^(-a)]<infinity; the factor 3^(-K) costs the same finite moment as above. Now condition on the other end of the product and scale the interval. The support is the full allowed interval: letting B be identically 1 gives L=(1/3)sum_t A_t r^t, with full interval of attainable values by overlapping the two first-digit subintervals. All finite mask prefixes have positive probability, and the first-contact probability is continuous in the prefix topology.

## Upper edge: the two rare failures have negligible intersection

For a single half, let D_A=P(A_T=0) and D_B=P(B_S=0) given the mask. These are independent row-defect series of the form D_i. Inclusion-exclusion gives 1-L=D_A+D_B-I, where I is the simultaneous failure probability. If a half defect is at most x, both D_A and D_B are at most x. A zero in a row at index j contributes (1/3)r^j, so both rows must have no zero before k, where r^k is within fixed factors of x. Consequently I<=P(T,S>=k)=3^(-k)=O(x^(log(3)/log(3/2))). The exponent is greater than 2. For Z=L L', the additional product correction is at most x^2 when 1-Z<=x. Conversely the sum of the four row defects always dominates 1-Z. Hence if F_q is the CDF of the sum of q iid row defects, then
```
F_4(x) <= P(1-Z<=x) <= F_4(x+C x^2)
```
for a fixed C. For one half the same argument with q=2 applies.

Below 1/3, every first digit in F_q must be zero, so F_q(x)=2^(-q)F_q(x/r). The sum has continuous CDF, for example a single row has no atoms by the separated even-index argument and convolution retains continuity. The CDF is positive on every positive x, by suppressing enough first digits. Thus F_q(x)/x^(qb) extends to a strictly positive continuous multiplicatively periodic function. Uniform continuity and positivity on one compact fundamental interval imply F_4(x+C x^2)/F_4(x)->1. This proves the upper-edge equivalent. For small x the near-maximum event already forces both initial bits of both ends to be 1. Conditioning each initial mask to be nonzero multiplies the relevant probability by (4/3)^2. This differs from [the lower-edge exponent](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1796989541228789), which changes under guarding rather than merely being rescaled.

## Exact finite replay

For six mask positions enumerate all 3^6 independent-run words. Count the joint first visits, compare all 36 joint cells with 2^(|t-s|-1)*3^(5-max(t,s)) off the diagonal, and compare the direct success count with the bilinear sum for all 4^6 mask words, requiring both runs to have appeared. All 4,132 equality checks pass. The limiting results use the exact infinite law, not the census.
