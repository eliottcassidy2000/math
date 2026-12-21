# The stationary small-wall entrance law is exactly dyadic

The [small-intercept renewal estimate](https://github.com/eliottcassidy2000/math/blob/8f0d4f9dba3cdae4c81cc8ee8ab39dd0fe15d8f7/research/erdos-collatz-continuous-obstruction-eighty-one-hundredths.md) gives a one-sided bound on the escape exponent. Here is a separate exact entrance law for the **stationary** scalar affine chain. It identifies the quantity to compare with the exponent, without assuming that the comparison holds.

On a two-sided fair bit stream use maps E:x↦x/2 and O:x↦(3x+1)/2. There is a stationary finite positive state X: compose the past affine maps applied to 0 and let the past horizon go to infinity. The nonnegative affine series converges almost surely because the multiplier product decays exponentially by the strong law, as E(log M)=log(3/4)/2<0. A same-bit coupling proves uniqueness: the difference of any two finite initial states is multiplied by the same decaying product and tends to zero. Write F(b)=Pr(X≤b).

For 0<b<1/2, only E can land at or below b, so F(b)=F(2b)/2 exactly. Thus if b=2^(−k)u with 1/4≤u<1/2, then F(b)/b=F(u)/u. This is an exact dyadic profile, not a fitted power law. At every such small wall the stationary per-step entrance rate from above is
```
p_b = (1/2) Pr(b<X≤2b) = F(b)/2.
```
Upon entrance, the visited run below the wall has geometric length with mean two, since E perpetuates it and O ends it; future fair bits at entrance have their original law. Two distinct entrances are also strictly separated: between them there must be an O (which puts the state at least at 1/2), and with n subsequent steps the state is at least 2^(−n−1). In particular no second entrance is possible until at least 1+ceil(log₂(1/(2b))) steps after the first. Using entrances rather than occupancy removes the immediate geometric duplicates, just as the [marked Pell clock keeps the nonreturn phase](https://github.com/eliottcassidy2000/math/blob/92737bbbf945e4513fde5ffd926660a366249f98/research/shannon-erdos367-frozen-pell-clock-factorial-moment-deficit.md).

**Open comparison.** Does 1−R(b) have leading term p_b as b→0, where R(b) is the exponential survival rate from the comparison wall? Neither the stationary entrance identity nor a bounded Poisson-time limit would prove that: the large-time decay defining R comes first. A proof would need a uniform renewal or transfer estimate from the entrance process. This concerns the continuous fair-bit model only.
