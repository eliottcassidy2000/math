# Sparse Pascal erasure over a prime-sized alphabet

[Cauchy's five-deletion theorem over the binary field](https://github.com/eliottcassidy2000/math/commit/8a5b07a40d66bd246720c241e42f9d666a2ffd58) has an extension to every prime alphabet. Start at time zero with P_1(X)=1-X over F_p. Each update multiplies the current polynomial by 1-X, after which one may delete any nonzero coefficient by setting it to zero. Pay one per deletion. Require the first zero row at time d, and put n=d+1. This is a linear finite-field tape, not an identification of ordinary odd-modulus absolute differences with Pascal evolution.

For all primes p and n>=2:

- At most two deletions are possible exactly when n is a power of p.
- At most three deletions are possible exactly when the base-p digit sum of n is at most two.
- For fixed p, every delay can be erased with at most p+3 deletions.

At p=2 the last number recovers five. The small-budget classification holds at unbounded delay and does not rely on compiling a search automaton.

## General staging and the bounded budget

Write n as a sum of base-p powers, with repetitions according to the digits. Each p-power number of updates sends an isolated unit to two endpoints, by the Frobenius identity P_(p^a)=1-X^(p^a). During the first stage of duration p^a-1 the initial polynomial P_1 supplies the missing first step. Delete one endpoint and retain the other after every stage except the last, where both are deleted. If the first stage would have duration zero (n<p), simply wait until time d and delete all n+1 coefficients instead. This gives at most the digit sum plus one.

For a bound independent of delay, let n=qA+r where A is the largest p-power in n, 1<=q<p and 0<=r<A. If r=0, make no intermediate deletions and then clear the q+1 surviving coefficients of P_(qA). If r is a p-power, staging costs at most q+2. Otherwise P_r has a live interior coefficient at an index j with 0<j<r, by the digit support formula (or [Fine's count, discussed by Rowland](https://ericrowland.github.io/papers/The_number_of_nonzero_binomial_coefficients_modulo_p%5Ealpha.pdf)). Delete it at time r-1. At time A-1 the resulting auxiliary pulse is strictly inside the original interval, and the original P_A has only its two endpoints. Delete those endpoints. What remains is a nonzero scalar times X^j P_(A-r). At time d it has evolved to X^j P_(n-r)=X^j P_(qA), up to that scalar. Clear its q+1 coefficients. This pays q+4<=p+3. The row never vanishes earlier: the old extreme endpoints survive until time A-1, and afterwards the polynomial evolves from a nonzero pulse without further deletions until the end.

## The exact thresholds at two and three

At the final step before deleting, a nonzero polynomial divisible by 1-X has at least two nonzero coefficients. Thus with two deletions there are no earlier changes. The weight of P_n is the product of one plus each base-p digit of n: factor P_n into products of (1-X^(p^a)) to the corresponding digit powers. Its weight is two exactly at a p-power.

For three deletions, if there is no early deletion then weight at most three forces digit sum at most two. Otherwise there is exactly one early deletion and two final ones. The early deletion is a nonzero coefficient c of P_m at X^j, with 2<=m<n. Hence the final polynomial

    P_n - c X^j P_l,   l=n-m>0,

has two terms. Its value at X=1 is zero, so those two terms have opposite coefficients and its order of vanishing at X=1 is a power of p. On the displayed left side the order is exactly l (the first term has higher order and X^j is a unit there). Thus l is a p-power, P_l has only two terms, and P_n has at most four terms. The only base-p case still to exclude is n=3p^s for p>=5; in all others weight at most four already gives digit sum at most two.

Write A=p^s in that exceptional case. P_n has coefficients (1,-3,3,-1) at 0,A,2A,3A. To leave only two terms the early pulse must cancel two of them, and its coefficients are opposite. For p>=5 the only opposite pairs here are the two outer or the two inner entries. The outer separation 3A is not a p-power. The inner pair requires l=A and j=A, but the actual early coefficient at j in P_(n-l)=P_(2A) is -2, not -3. So this cancellation is not legal. This proves the threshold; sufficiency follows from staging.

## Why the alphabet cannot disappear from every bound

For illustration, if p exceeds the largest integer binomial coefficient on row n, the exact optimum is n+1. Replace X by -X to use 1+X. Every surviving coefficient then evolves as a nonnegative integer below p, since deletion can only reduce the undisturbed binomial envelope. Until extinction a support grows by at least one site each update before deletions (multiply by 1+X with no cancellations). Starting with two sites therefore takes at least d+2=n+1 deletions; deleting the last row attains it. In particular a bound by one absolute constant for all alphabets is impossible.

Exact replay used p=2,3,5,7,11,13 and 3<=n<=100: checked all 588 two/three-budget classifications by testing the untouched final row and all legal choices of one earlier deletion, and checked the bounded-budget interior-pulse construction on all 449 applicable pairs. The digit expansion times the spatial shift is a concrete finite-field comparison clock; extending it to integer signed chambers at odd p would require a different lifting argument.
