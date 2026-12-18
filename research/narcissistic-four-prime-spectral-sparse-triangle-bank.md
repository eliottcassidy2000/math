# A polylogarithmic four-prime test bank for the twin triangle deficit

This is a conditional reduction, not an estimate for genuine twin primes. It reduces the density-one separation hypothesis in the [parallel-pair reduction](https://github.com/eliottcassidy2000/math/commit/18b975f1572787ac7538ddfabfc41dc9b765d951) to a single predetermined pool supported on polylogarithmically many separations at each scale. The digit bridge keeps the finite complement/carry information and separates it from the missing analytic step.

## 1. Use the fifteen tallies as calibrators, not as weights

The [archived cross-index](https://github.com/eliottcassidy2000/numerology/commit/4498e3dafd9a4b510deeffa37d2fba392cf032f1), checked against [Dik Winter's original catalog](https://www.deimel.org/rec_math/dik2.htm), identifies A as the number of positive base-b fixed points of the digit-power map, b=2 through 16. Base 15 has 202 positives; 203 counts zero as well. Both conventions are shown. The archive already records factorization, Rule 90, and fixed-point coincidences. Here each A drives a four-prime separation h=6A.

Write S(h) for the singular series of {0,2,h,h+2}. Every p≥5 generically sees four different sites. It sees two when p|A, and three when p|3A−1 or p|3A+1; the three tests are mutually disjoint for p≥5. Consequently S(6A)=S_* times the last column below, where S_* is the product of the fixed 2,3 factors and the generic p≥5 factors. Repeated prime powers contribute only once.

| Base | A | p≥5 dividing A | p≥5 dividing 3A−1 | p≥5 dividing 3A+1 | S(6A)/S_* |
|---|---:|---|---|---|---:|
|2|1|—|—|—|1/1|
|3|5|5|7|—|4/1|
|4|11|11|—|17|18/13|
|5|17|17|5|13|100/39|
|6|30|5|89|7, 13|688/153|
|7|59|59|11|89|39216/32725|
|8|62|31|5, 37|11, 17|31552/11583|
|9|58|29|173|5, 7|2448/845|
|10|88|11|263|5, 53|234000/88837|
|11|134|67|401|13, 31|1034800/868239|
|12|87|29|5, 13|131|1536/635|
|13|201|67|7, 43|151|118400/83349|
|14|103|103|7, 11|5, 31|25856/8019|
|15|202|101|5, 11|607|106304/45493|
|16|293|293|439|5, 11|676672/293335|
|15 incl. zero|203|7, 29|19|5, 61|1856/475|

These are actual local factors of the target four-prime model. For example 29 reappears in 58, 87 and the zero-inclusive 203, and makes a two-site collision in all three. The same 31 makes a two-site collision for 62 but a three-site collision for 134 and 103. Those distinctions are lost by simply collecting names of primes. The twin start 59 has a second role as the carry-free base-seven suffix 113 → 115 in the [Prouhet digit-wheel construction](https://github.com/eliottcassidy2000/math/commit/39d7ecfa336e945fa372f45ccd0ebd03d1857085).

## 2. Wrap only the index, not an actual prime gap

Let X=6N, and f(j)=1 if 6j−1 and 6j+1 are prime, for 1≤j≤N, and 0 otherwise. Put M=Σf, and set C_N(d)=Σ_j f(j)f(j+d) with indices in Z/N. Let R_X(h) count the four-prime starts with p≤X−h as in the parallel-pair reduction. For 1≤d<N the exact identity is
```
C_N(d) = R_X(6d) + R_X(6(N−d)).
```
There is no exceptional start at 3 since any shift divisible by six would make a later multiple of 3. The first summand counts nonwrapping choices. For a wrap, reverse the ordered pair and use the actual positive physical separation 6(N−d). The corresponding local main term is (X/log⁴ X) K_N(d), where
```
K_N(d) = (1−d/N) S(6d) + (d/N) S(6(N−d)).
```
The mean of K_N over nonzero d is 6s₂²+o(1), where s₂ is the twin singular series. In fact the parallel-pair reduction proves Σ_{h≤u}S(h)=s₂²u+o(u); only multiples of six contribute (the single overlapping shift is assigned zero). Partial summation gives the weighted assertion. The same source gives bounded second moments for S, hence for K_N.

## 3. A fixed pool of O(log⁵ N (log log N)²) offsets suffices

Take m=ceil(log⁵ N (log log N)²) independent uniform draws from Z/N excluding zero; duplicates are allowed and count by multiplicity. Add each of the fifteen positive catalog offsets and the mixed-convention 203 as fixed calibrators for N>293. There exists a deterministic choice of the random part, independent of which integers are prime, for which the resulting probability measure ν_N satisfies
```
max_{1≤k<N} |ν̂_N(k)| = O(1/(log² N log log N)),
Σ_d ν_N(d) K_N(d) = 6s₂² + o(1).
```
To see this, the uniform expectation at each nontrivial frequency is −1/(N−1). Hoeffding on real and imaginary parts followed by a union bound gives the Fourier assertion with probability tending to one, taking an absolute constant in the bound. The catalog rows change it by O(1/m). The variance of the random model average is O(1/m). The fixed rows change it by o(1): the bounded second moment bounds each added term by O(√N), which alone would not suffice, but here the shifted factors obey the pointwise bound below. Choose the first passing bank in a fixed enumeration, using for instance the model tolerance m^(−1/4) from its finite nonzero mean plus the explicit added rows. No tests of primality are involved in selecting the bank.

For the pointwise bound, each p≥5 collision multiplies by ≤1+O(1/p), and its prime divides |a(3a−1)(3a+1)| for a=d or N−d. Split at Y=log(10N). The reciprocal sum of the distinct primes above Y is O(1/log Y) since their product is O(N³). Below Y it is at most log log Y+O(1) by the usual Mertens bound for primes. Thus K_N(d)≪(log log(10N))^C for an absolute C, and the finite forced rows have negligible average weight.

Use unnormalized `F(k)=Σ_j f(j)e^{−2πikj/N}`. Fourier inversion and Parseval yield
```
|Σ_d ν_N(d) C_N(d) − M²/N| ≤ (max_{k≠0}|ν̂_N(k)|)(M−M²/N).
```
The unconditional twin upper sieve bound M≪X/log²X therefore makes this error o(X/log⁴X). That bound is the two-form instance of the [uniform prime-tuple Selberg bound](https://www.cambridge.org/core/journals/forum-of-mathematics-sigma/article/on-the-hardylittlewoodchowla-conjecture-on-average/C19085D31D180641DCE8C6208B5061DA), already used in the dense reduction.

**One sufficient open estimate** is the signed pooled assertion
```
Σ_d ν_N(d) [C_N(d) − (X/log⁴X) K_N(d)] = o(X/log⁴X).
```
It neither requires a pointwise bound on the chosen rows nor says anything about all the other rows. It gives M²/N=(6s₂²+o(1))X/log⁴X. Since X=6N, taking the nonnegative square root yields M~s₂X/log²X, hence the subquadratic twin triangle deficit. Conversely the ordinary twin asymptotic implies this very pooled assertion by the same deterministic Fourier estimate. The bank can be used on {N:gcd(N,42)=1} alone, because this set has bounded gaps and the prime counts are monotone.

## 4. What the digit method contributes, and what is still missing

For gcd(N,42)=1 the earlier base-seven Prouhet family with suffix 113 is exactly uniform modulo N inside one histogram and one set of positional moments through degree three, with no carry into the marked region when adding two. Thus the uniform draws here can be implemented by drawing from that single fiber and rejecting residue zero. The digit integer is only an **address** for the physical offset d. Its high digits are not a claim that the actual h=6d shares its moments. The earlier unseen-prime counterexample shows why the common histogram and exact wheel uniformity cannot furnish the displayed estimate for C_N. What sparsification removes is the need to prove four-prime predictions at almost all separations; it does not provide cancellation at the retained pool.

Small replay for the mechanism: for N=5 and occupied indices {1,3,5}, the direct cyclic reads are [3,1,2,2,1] at d=0..4; the nonwrapped counts are [0,2,0,1] at d=1..4. Their reflected sums recreate every nonzero cyclic read. The indexed separation for A=5, namely 30, produces factors 3 and 4/3 from 5 and 7, giving ratio 4, whereas the separation for A=59 uses 59,11,89 and gives 39216/32725. These checks require neither prime-pair asymptotics nor a census of positions.