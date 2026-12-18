# A digitwise read budget for modular cumulative moments

The [width-five integer moment repair](https://github.com/eliottcassidy2000/math/blob/12cf1d2d3f191c43b64815de6e97d2beeb095a86/research/gilbreath-width-five-first-moment-sign-wheel-counterexample.md) recovers two ordered free cumulative sites from their sum and sum of squares. To use those moments modulo powers of two, keep the valuation of the separation. The [Witt Hasse-digit test](https://github.com/eliottcassidy2000/math/blob/829c6f9ac3bdb1e5934ebdec0b815aa4ffce4f8d/research/witt-rectification-one-center-hasse-jets-lucas-erosion.md) supplies a parallel example: the visibility threshold depends on the marked valuation, not just the degree.

Let the two sites be u<v, with exact sum S, second moment M=u²+v², and separation d=v−u>0. Then 2M−S²=d². Suppose two candidate tapes have the same exact S and their separations have the same known valuation a=v₂(d). For k≥2 the following is exact:

    M ≡ M' mod 2^(2a+k)
      iff
    d/2^a ≡ ±d'/2^a mod 2^k.

Indeed the moment congruence is equivalent to d²≡d'² mod 2^(2a+k+1). Divide by 2^(2a); for the odd quotients exactly one of their sum and difference is 2 mod 4. Hence the other factor must be zero mod 2^k. This includes coinciding quotients. For k≥3 one fewer digit can fail: the odd quotients 1 and 2^(k−1)−1 are not congruent up to sign mod 2^k, while their squared difference has valuation exactly k. Take a common S of the right parity larger than both candidate separations to realize positive increasing integer sites.

Thus if an independent bound d<2^(a+k−1) is available, the congruence determines d exactly: take the smaller nonnegative distance of the recovered odd sign class from zero and multiply by 2^a. Together with S this recovers both sites. Without a bound, the read recovers only the sign class, not the actual fold height. The bound is on the **difference between the two unknown sites**, not the overall tape span; a large common translation costs nothing if S stays marked exactly. This is an integer information bound, not a claim that wheel data imply such a bound or prove Gilbreath.
