# The golden two-lag pool is globally optimal, even if the blocks need not be adjacent

The [golden-ratio optimum](https://github.com/eliottcassidy2000/math/blob/bba36130907262a16826f601f6b64a01d8f65e00/research/hardy-littlewood-two-lag-golden-ratio-exact-optimum.md) minimizes the inverse over weights when the two forward lags are 1 and 2. Allowing *arbitrary* positive integer lags does not help. The unique optimal ratio is **1:2**, with the same golden weights on the short and long lags. Every other detectable ratio has amplification at least **13/6**, strictly above (2+sqrt(5))/2. Overall dilation does not affect the inverse coefficient norm.

Let u<v be the lags divided by their gcd, p in (0,1) the weight on u and q=1−p that on v. The [positive-pool inverse](https://github.com/eliottcassidy2000/math/blob/0dd84f8f342402fa89d39e96ef4e84198eb74300/research/hardy-littlewood-positive-block-pools-parity-rigidity-and-sharp-noise.md) has sharp amplification ||H||_W, where H(z)=1/(1+p z^u+q z^v) and W is the sum of absolute Taylor coefficients. If both reduced lags are odd there is a blind alternating sequence and no stable inverse. Otherwise the series is absolutely summable. Replacing z by z^g does not change its W norm.

## No cancellation before the first collision

The formal expansion is the sum of (−1)^j (p z^u+q z^v)^j. If two distinct nonnegative multiplicity pairs give the same exponent, their difference is a nonzero multiple of (v,−u), so the first possible collision is at uv. Before that exponent, the contributions have their original absolute values.

If u≥3, every monomial through j=2 has exponent <=2v<uv. Its total mass is 1+1+1=3. Thus ||H||_W≥3.

If u=2, then v is odd. Only the long-long monomial q² at 2v needs to be discarded from the first three levels, so ||H||_W≥3−q². For q<=4/5 this is at least 59/25. For q>4/5, evaluation at z=−1 gives ||H||_W≥|H(−1)|=1/[2(1−q)]>5/2. Both exceed 13/6.

## When the shortest lag is one, use a frequency near minus one

The remaining alternative is u=1 and even v≥4. Before exponent v the inverse coefficients are just (−p)^j, so when p>=3/5 their first four magnitudes sum to at least 1+3/5+9/25+27/125=272/125>13/6.

When p<=3/5 use z=exp(iπ(1−1/v)). Here z^v=−1 and 1+pz+q z^v=p(1+z). Thus
    ||H||_W >= 1/[2p sin(π/(2v))] >= 1/[(6/5)sin(π/8)] > 13/6.
For the final inequality sin(π/8)=sqrt(2−sqrt(2))/2<5/13. This exhausts every detectable ratio other than (1,2). The sharp weights and value for that pair follow from the pinned golden-ratio proof above.

The separation is structural: if two lag paths cannot meet soon, the initial absolute coefficient mass is too large; if one lag is one and the longer lag is even, near-antipodal frequencies impose a competing cost. This optimizes inverse conditioning for the weighted four-prime test. It neither chooses lags by ease of estimating them arithmetically nor proves any of the needed prime estimates.
