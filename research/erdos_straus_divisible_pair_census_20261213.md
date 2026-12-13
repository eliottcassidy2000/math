# Two divisible-denominator charts through one billion

In the [primitive-port graph](erdos_straus_primitive_port_geometry_20261213.md), set u=1 and allow both readings. This restricts the two denominators with the same p-divisibility status to be an integer multiple of one another. The combined restriction holds for every odd prime through 10^9 in the [exact census](erdos_straus_divisible_pair_census_20261213.cjs). This is not a universal theorem.

For p=3 mod 4 take Type II t=w=1, v=(p+1)/4. For p=1 mod 4 the census works as follows.

* Type II: p=4tv-w and 1≤w≤v+1, so 3v≤p+1. For a fixed v there is at most one t, determined as ceil((p+1)/(4v)): the allowable interval has length v/(4v)<1. Check that w=4tv-p divides v+1.
* Type I: put h=(v+1)/w, so p+h=(4th-p)v. Since w=3 mod 4, w≥3, so v≥2 and 3h≤v+1. Consequently h<v and h is the unique positive lift of -p modulo v in [1,v]. Positivity of 4th-p gives v≤p+h≤p+(v+1)/3, i.e. 2v≤3p+1. Check h|v+1 and 4v|pw+1, which recovers t.

There are 25,423,491 primes p=1 mod 4 through 10^9. Only 193, 2521, 66529 lack Type II u=1 (the same exclusions were already recorded below 10^7 in [this computer-aided survey](https://aixiv.online/pdf/2611.00365v1)). The replay confirms exact Type I repairs:

| p | (v,t,w) | denominators |
|---|---|---|
| 193 | (5,29,3) | (58,290,27985) |
| 2521 | (29,326,15) | (652,18908,23833534) |
| 66529 | (41,1217,3) | (17038,698558,3319597513) |

Each repair uses integer arithmetic and a cross-multiplied BigInt verification. The [unconditional sieve estimate](erdos_straus_divisible_pair_sieve_20261213.md) shows that the Type II slice has at most O(X exp(-c sqrt(log X))) exceptions but does not exclude further exceptions to either slice.

## Conditional joint boundary for bounded h

Fix positive H and let M=lcm_{h≤H}4h(h+1), p=1+Mn. Consider the finite linear tuple

    P(n) = 1+Mn,
    Q_h(n) = (hp+1)/(h+1) = 1+(hM/(h+1))n,
    R_h(n) = (p+h)/(h+1) = 1+(M/(h+1))n.

It is admissible: for each prime ℓ, the choice n=0 modulo ℓ makes every entry 1 modulo ℓ. Dickson's conjecture would make all distinct entries prime on infinitely many n. On such n, Q_h and R_h are 1 modulo 4h. Every positive divisor of hp+1=(h+1)Q_h or p+h=(h+1)R_h is congruent modulo 4h to a divisor of h+1, so none is -1 modulo 4h.

But the Type II chart with u=1 needs the divisor 4th-1 of hp+1, and the Type I chart needs the divisor 4th-p of p+h, each -1 modulo 4h. Hence on these conditional prime inputs no u=1 witness in either chart has h≤H. This does not say a larger h fails or even that the combined u=1 chart fails: it shows a hypothetical universal proof must use adaptive common scale, under Dickson. This is the exact future-prime condition, not a statistical extrapolation from the census.
