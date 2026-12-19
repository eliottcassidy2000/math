# Typical height of a uniformly sampled nested marked forest

Fix one symmetric leaf tag, and sample uniformly among all initial multisets of arity-list types with total leaf count n. This is not the one-level integer or labelled partition model. Write H_n for the number of strict automorphism stages. Let rho>1 satisfy zeta(rho)=2, put alpha=rho/(rho+1), and set
```
u_n = sqrt(2 alpha log_2 n).
```
Then
```
H_n = u_n + log_2 u_n + O_P(1).
```
In particular the typical height is a square root of a logarithm, well below the possible floor(log_2 n). This uses [Kalmár–Erdős ordered-factorization counting](https://www.renyi.hu/~p_erdos/1941-03.pdf) in the same positive-real generating parameter as the [nested-bank entropy census](https://github.com/eliottcassidy2000/math/blob/8771aa9495f22cb5250476a762432933ad6ed331/research/marked-permutation-towers-dyadic-band-entropy-gap.md), but counts the longest *typical* carry rather than maximal-height forests.

## Exact-size sampling and a local envelope

Let f(s) count arity-list types of leaf weight s, including the singleton at s=1. The summatory count is asymptotic to a positive constant times s^rho, and is O(s^rho). Under a grand-canonical parameter t>0 each named type of weight s has independently geometric multiplicity with P(Z=j)=(1-e^(-ts))e^(-ts j). Conditional on total weight T=n this is precisely the uniform multiset law. Choose t with E T=n. Expansion of the geometric kernels using the summatory law gives t asymptotic to a positive constant times n^(-1/(rho+1)), variance sigma² comparable to t^(-rho-2), and the third cumulant series bounded by O(t^(-rho-3)). For example expand the log partition function as sum_(s,k) f(s)e^(-kts)/k; differentiation of order j multiplies by (ks)^j, and the weighted Laplace asymptotic or bound leaves the summable factor k^(-rho-1).

Fourier inversion gives P(T=n)~1/(sqrt(2 pi) sigma), and uniformly removing any O(sqrt(log(1/t))) named types leaves a point mass at any integer bounded by O(1/sigma). Here is the uniform estimate. For |theta|<=c t use the band [1/t,2/t], which contains asymptotically a positive multiple of t^(-rho) types, even after removal. Each remaining type contributes modulus at most exp(-c' sin²(s theta/2)) because ts stays in [1,2]; hence the bound exp(-c'' sigma² theta²). For |theta|>=ct up to pi, keep one fixed color per integer weight in that band. The sum of sin²(s theta/2) over the consecutive weights is bounded below by a constant times 1/t: in the range theta/t bounded away from both zero and infinity use its Riemann integral; for theta/t large use the geometric-sum bound on sum exp(i s theta). The removed colors erase only O(sqrt(log(1/t))) terms. This yields exp(-c'''/t) on the large arc. For the full size law, the centered small-arc expansion at scale 1/sigma has third-order error o(1), yielding the Gaussian local constant. In particular conditioning on T=n increases the probability of any carry witness fixing O(sqrt(log(1/t))) multiplicities by at most an absolute factor.

## Counting long carries

By the [exact carry-path rule](https://github.com/eliottcassidy2000/math/blob/004d6540cbdcd9ec7f0885aada428ecddcb74590/research/gauss-marked-tower-one-tag-spectrum-and-carry-path-count.md), height at least h is witnessed by a source type of weight s with exactly m copies, m>=2, and h−1 parked singletons of the consecutive types having weights ms,2ms,...,2^(h−2)ms. Their grand-canonical probability is exactly
```
(1-e^(-ts)) * prod_(j=0)^(h−2) (1-e^(-2^j mts))
              * exp(-2^(h−1) mts).
```
In the range h comparable to sqrt(log(1/t)), the logarithmic upper bound on the expected witness count is
```
rho log(1/t) − (log 2) h²/2 + h log h + O(h).
```
Indeed replace each 1-e^(-x) by x, put K=2^(h−1), and sum over m and s with the factor 2^((h−2)(h−1)/2). The remaining summand is m^(-1)(mts)^h e^(-Kmts). Partial summation from the bound on sum f(s) gives
```
sum_s f(s) (a s)^h e^(-a s)
   <= const * a^(-rho) Gamma(h+rho+1),  a>0, h>=1.
```
For example differentiate u^h e^(-u) in the Stieltjes integral and bound its absolute derivative against u^rho. Use a=Kmt, sum the convergent m^(-rho−1), and apply Stirling. The conditioning estimate above permits the same witness union bound at exact size n.

For the matching lower estimate choose only m=2 and source weights s in [S,3S/2], S=h/(t2^h). There are asymptotically a positive constant times S^rho source types. All their witness paths use disjoint named types: intersection would force the seed weights into a ratio that is a power of two, impossible in this interval except equal weights, and at equal weights the types must already coincide. Thus these trials are independent. Using x e^(-x)<=1-e^(-x), each trial has log probability at least -(log 2) h²/2 + h log h - O(h). Indeed the log of the product of the linear factors gives the first two terms, and all exponential penalties sum to O(h). The log of their total mean therefore has the same displayed expression as the upper bound, with an O(h) error. The probability none occur is at most the negative exponential of this mean.

## Resolve the window

Put u=sqrt(2rho log(1/t)/log 2). At h=u+log_2 u+d with fixed d, the leading expression in the count becomes -(log 2)d u+O((log u)^2), before the O(h) error. Thus sufficiently large fixed positive d makes the conditioned upper bound vanish. Sufficiently large fixed negative d makes the independent-trial mean at least exp(cu); the grand-canonical failure probability exp(-exp(cu)) remains negligible even after division by P(T=n). Replacing u by u_n changes it by o(1). This proves the bounded-width statement. No assertion is made here about a limiting lattice profile inside that fixed-width window, or about typical heights of arbitrary finite automorphism towers.
