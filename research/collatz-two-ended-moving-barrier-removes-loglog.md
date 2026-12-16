# The exact logarithmic ballot factor for the two-ended Collatz charge

The [two-sided ballot occupancy estimate](https://github.com/eliottcassidy2000/math/blob/6b095eec591b2c751c786e2664c1f5c84379193f/research/collatz-two-sided-ballot-occupancy-refinement.md) gives L^theta (log log L)^2/(log L)^(3/2) for a single signed orbit in any translated interval. A barrier tied to the *nearer endpoint*, instead of just the forward time, removes both log log factors:
```
F(L) << L^theta/(log(2L))^(3/2),   theta=H_2(log_3 2).
```
This does not claim optimality or settle fixed-seed descent.

Use the same exact cohorts and affine carry bounds, with W_t=o_t log 3−t log 2. For k=floor(log_2 L), classify a start by its first crossing
```
W_t <= -D - c log(1+min(t,k−t)),  1<=t<=k,
```
where c>1/theta and D is sufficiently large. At fixed t and o_t, the slope is fixed and the landing width is at most L exp(W_t)+O(L^gamma+1), gamma=log_2(3/2)<1. Group as usual by t and successively smaller o_t. The induction cost is summable uniformly in k because at most two times have each particular min(t,k−t). Explicitly the large cohorts cost at most a constant times exp(-D theta) times the product of the convergent series sum_j (j+1)^(-c theta) and sum_j 3^(-j theta), while the O(k²) cohorts of size O(L^rho), gamma<rho<1, have negligible total cost. This remains true with the new target L^theta/(log L)^(3/2).

## Moving-barrier survival with no logarithmic loss

Let Z_j be a centered walk with bounded increments and fixed positive variance, and let g(j)=c log(1+j). For any a>=0 and n>=1,
```
h(n)=Pr(Z_j >= -a-g(j) for 1<=j<=n)
     <<_c (a+1)/sqrt(n).
```
The crude bound h(n)<< (a+g(n)+1)/sqrt(n) follows by replacing the moving boundary with the constant lower boundary at time n and using the elementary stopped-martingale survival estimate in the earlier proof.

To improve it, set m=floor(n/2), and let tau be the first fall below the moving boundary. Given survival to m, use a constant barrier -a-g(n) for the independent remaining increments. Their survival probability is at most a constant times (Z_m+a+g(n)+1)/sqrt(n), using the same constant-barrier estimate. Thus it remains to bound the expectation of that numerator on tau>m. Stopping the mean-zero martingale at tau or m gives
```
E[Z_m · 1_(tau>m)] = -E[Z_tau · 1_(tau<=m)]
 <= a+B+E[g(tau) · 1_(tau<=m)],
```
where B bounds the step size. Summing the increments of g at the stopping time bounds the last term by
```
sum_(j>=1) (g(j)-g(j-1)) h(j-1) <<_c a+1
```
using the crude bound and convergence of sum (1+log j)/j^(3/2). Finally (a+1)h(m)<=a+1 and g(n)h(m)<<_c a+1 by the crude bound. This proves the moving version. The proof applies equally to the negated increments.

## Two tilted endpoints

Tilt the parity symbols to Bernoulli(alpha); W is now centered. A survivor ends at z>-D. Split its word into three comparable parts. In the first, the barrier is -D-c log(t+1), so the improved survival estimate costs O((D+1)/sqrt k). In the last, reverse and negate the steps; the required barrier becomes -D-z-c log(u+1) at reverse time u, so its cost is O((D+z+1)/sqrt k). These exterior events are independent for a fixed target z. Conditional on both outer parts, the middle has point mass O(1/sqrt k) at the required endpoint by the binomial bound. Thus the endpoint atom costs O((D+1)(D+z+1)/k^(3/2)). Undo the tilt by the factor 2^(theta k) exp(-lambda z), where lambda=log(alpha/(1-alpha))/log 3. Sum over z>-D on the log 3 lattice, a convergent exponential sum with fixed D. This gives O(2^(theta k)/k^(3/2)) surviving words. At most two starts in I use any word. Together with the first-crossing charge this proves the asserted capacity by induction.

A useful quantitative consequence holds *at* the previous limiting log exponent with a controlled loss: for any increasing function omega(j) tending to infinity, the bare multiplier of a fixed nonrepeating orbit exceeds
```
j^(1/theta) (log j)^(3/(2 theta)) / omega(j)
```
at density-one times. Count exceptions in [delta N,N] using omega(delta N), and then let delta decrease to zero. With fixed omega the estimate gives a linear upper bound, not a density-one conclusion. The critical reciprocal-multiplier sum remains convergent, and this time a log weight (log(2+A_j))^q can be inserted for any q<1/2.

## The word sieve itself cannot improve the 3/2 exponent

Take only words of length k with o=ceil(alpha k) odd steps. Their total W_k is nonnegative and bounded in terms of log 3. For every word, cut the cyclic sequence immediately after a minimum of its partial sums over times 0,...,k−1. The rotated word then has every partial sum nonnegative: on the wrapped part the total W_k is added to a difference that was already nonnegative. Every rotation class has at most k words and has at least one such survivor. Thus there are at least
```
binom(k,ceil(alpha k))/k >> 2^(theta k)/k^(3/2)
```
survivors of **every nonpositive prefix barrier**, including the two-ended moving one. Combined with the upper count this is a matching order for the word filter, not a matching lower bound for occupation by a single actual trajectory. Any better bound by this route must exploit a condition on the common orbit or on the marked affine carries, rather than just optimize a nonpositive barrier for the bare multiplier.
