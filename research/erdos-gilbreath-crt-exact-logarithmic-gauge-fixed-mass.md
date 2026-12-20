# Exact logarithmic gauges in the fixed-mass CRT prime fiber

[Euler's fixed-mass binary family](https://github.com/eliottcassidy2000/math/blob/aeff534a1daaa085f2da1f4ceeeddf50ed522fb5/research/euler-gilbreath-crt-fixed-mass-cantor-fourth-read.md) has ordinary dimension zero, with a logarithmic covering upper bound. At each sufficiently small fixed mass there is a modified family with the **exact** cover order
```text
N(ε) ≍ [log(1/ε)]^(log B/log(4/3))
```
for any integer B>=2. Its Hausdorff measure for the inverse-log gauge of that exponent is strictly positive and finite. In particular the entire fixed-mass cube-spaced fourth-read fiber has infinite measure for every gauge h_s(ε)=[log(1/ε)]^(−s), s>0. This is compatible with zero ordinary dimension for the displayed subfamilies; it is not an ordinary-dimension result for the whole fiber.

## Fix both sides of the remainder scale

At remaining mass t put Y=27+1/t. Choose B distinct primes in [Y+Y^(2/3), Y+3Y^(2/3)] deterministically, e.g. the first B. For B=2, the existence of two at comparable distance is already given by taking two consecutive cube intervals in a comparable band, using [Dudek's theorem](https://arxiv.org/abs/1401.4233). For arbitrary fixed B in the exact displayed band, subdivide it into B subintervals and use the [Baker–Harman–Pintz theorem](https://londmathsoc.onlinelibrary.wiley.com/doi/10.1112/plms/83.3.532): their lengths eventually exceed the needed O(Y^(21/40)) prime interval. All choices leave comparable remainders:
```text
c t^(4/3) <= t − 1/(p−27) <= C t^(4/3).
```
This is just the reciprocal difference with p−Y comparable to Y^(2/3); c,C can be chosen independently of B. The resulting selected weights are cube-separated and the residuals decrease to zero, so every branch sums to the same starting mass. At a fixed initial mass, if necessary take a common finite prefix of strictly eligible nearest primes until the residual is small enough for B. For sufficiently small starting mass this also respects the same spacing law with a fixed constant: the short-interval theorem gives remainder O(t^(59/40)), eventually smaller than t^(4/3). Prefixing translates all fourth-order reads by one fixed additive constant.

## The first differing read persists uniformly

Let f4 be the [single-slot fourth-order read](https://github.com/eliottcassidy2000/math/blob/c1c9d454bed99742fa4d7c19b340740abab91171/research/erdos-gilbreath-crt-reconstruct-separated-tail-from-moment-reads.md), so f4(x)=24x^4+O(x^5). At any split, its B choices have weights comparable to t and pairwise differences at least c' t², by distinct even denominators. The first read difference is at least c'' t^5, since f4'(x) is comparable to t³. The entire read after that slot is O(t^(16/3)), smaller than the first difference. Thus cylinder gaps are at least a constant times t^5 at every split. A cylinder's whole remaining read diameter is at most a constant times t^4.

Putting α=4/3, the two-sided remainder law yields uniform bounds c0 α^n <= log(1/t_n) <= C0 α^n over all depth-n addresses: iterate the recurrence log(1/t_new)=α log(1/t)+O(1), taking the initial t sufficiently small. Depth-n cylinders therefore have diameter at most exp(−c1 α^n), and any two of them are separated by at least exp(−C1 α^n), after adjusting constants for the last shared depth. Comparing ε to these two scales proves the two-sided cover estimate.

## Gauge measure

Set d=log B/log α and h(ε)=[log(1/ε)]^(−d). Cover by all B^n depth-n cylinders: the sums of h(diameter) are uniformly bounded. Conversely assign uniform independent branch choices. A sufficiently small ball of radius ε intersects at most one of B^n cylinders when exp(−C1 α^n)>2ε. Taking the largest such n bounds its measure by B^(-n)≪h(ε). The mass distribution principle gives strictly positive h-Hausdorff measure. Finally for any fixed s choose B with d>s, then h_s/h_d tends to infinity, giving infinite h_s measure on that subfamily alone.

This is a fixed-mass ambiguity result for selected ordinary primes, not a construction of multiple optimal CRT banks, a decision of exact ties, or a statement about consecutive prime gaps.
