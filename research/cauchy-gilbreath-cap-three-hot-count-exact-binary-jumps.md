# The exact jumps of the cap-three hot-lift count

Let H(T) count T-bit gate words admitting a hot apex at double time T from some height word in {0,1,2,3}. The [all-length exact lift census](https://github.com/eliottcassidy2000/math/blob/4523ffc1c394c6761e6485cff887df948fb2f117/research/gilbreath-cap-three-exact-hot-lift-count-all-lengths.md) gives a sum of T terms. Its finite-length fluctuations have a simple binary law. Write m=floor(log₂ T), l=v₂(T), and let b_t be bit t counting from zero. Then, for T≥1 and H(0)=1,

    H(T)−H(T−1) = l+1 + Σ_(l<t<m, b_t=0) 2^popcount(T mod 2^t).

In particular the count strictly increases. Over the whole octave 2^m≤T<2^(m+1), for m≥3 the largest increase is exactly **1+2^(m−1)**, attained precisely at

    T = 2^m+2^(m−2)−1   and   T = 2^m+2^(m−1)−1.

For example in the octave starting at 128, the largest increase is 65, attained at 159 and 191. This concerns counts of gate inputs, not realizations by primes.

## Digit recursion

Put F(v)=Σ_(i=0)^v 2^popcount(i). Group the known sum for H(T) by the least power P=2^p not less than its index d. If T=2^m+u with 0≤u<2^m, the partial highest block contributes F(u)−1, while d=1 and the all-zero tape contribute two. Each full block p≤m contributes the cyclic half-interval

    B_p(T) = Σ_(j=1)^(2^(p−1)) 2^popcount((T+j) mod 2^p).

Write T mod 2^p=b·2^(p−1)+v. The low half has total 3^(p−1), and weights in the high half are doubled. Splitting the interval at the half seam therefore gives

    B_p(T) = 3^(p−1)+F(v)   if b=0,
    B_p(T) = 2·3^(p−1)−F(v) if b=1.

This seam uses j=1, not j=0; changing the endpoint shifts both boundary terms. Combining the top block with F(u), and using F(2^(m−1)+v)=3^(m−1)+2F(v), yields for 0≤v<2^(m−1)

    H(2^m+v)           = H(2^(m−1)+v)+3^(m−1)+F(v),
    H(2^m+2^(m−1)+v)  = H(2^(m−1)+v)+3^m.

Together with the analogous binary recursion for F, this evaluates H(T) in O(log T) integer operations by maintaining F along the same nested remainders. This is a compressed read of the finite tape count, not a new integer-lift criterion.

## First differences and the sharp spikes

Inside either half, the difference follows the shorter octave. Stripping a zero immediately below the leading bit contributes F(v)−F(v−1)=2^popcount(v); stripping a one contributes zero. At a power of two the dyadic closed formula gives increment m+1. At the midpoint T=3·2^(m−1), subtracting the two recurrences gives increment m, since H(2^m−1)=(3^m+1)/2 by iterating the upper-half recurrence. Stripping stops at precisely the lowest set bit, where these endpoint or midpoint terms become l+1. This proves the formula.

For fixed l let z be the number of zero bits strictly between l and m. Each of those terms is at most 2^(m−l−z), with equality at every such term exactly when those z zeros come before all the intervening ones when reading from the top. For z≥1, the ratio z/2^z is largest at z=1,2. Thus the maximum for each l is at most l+1+2^(m−l−1) when there is a zero to count. For m≥3 this is strictly largest at l=0 among eligible l, and the zero-free values (at most m+1) are also smaller. Putting the one or two zeros immediately below the leading bit gives the stated two maximizers.

A direct exact replay compared the increment sum against the original cap-three census for every T≤4096. The [short-prefix lift reduction](https://github.com/eliottcassidy2000/math/blob/49d451a3fd23bf1415cc807f0e05e78530b86255/research/heraclitus-gilbreath-one-load-short-prefix-exact-lift.md) compresses a *named tape* by its last active row, whereas the present recursion compresses the total over tapes by stripping the leading length bits. The [one-active Pascal path census](https://github.com/eliottcassidy2000/math/blob/cac8aeef373d25ae5a37613d52ab4c651f88e302/research/gilbreath-one-active-pascal-gate-exact-binomial-census.md) has a different count because a path need not lift to compatible integer heights. Both share the [marked-prefix register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/README.md) distinction between a translated address and the underlying state.
