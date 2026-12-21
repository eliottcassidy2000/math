# Optimizing the two-equal-run three-short sieve

**PROVED within the stated sieve family.** The [two-equal-run construction](https://github.com/eliottcassidy2000/math/blob/19208e13055376a997d456dedb3a9ccef71a6a8f/research/littlewood-gilbreath-three-short-unequal-runs-19-over-50.md) has a closed variational minimum. For (r₁,r₂,r₃)/M→(s,s,3−2s) with 1<s<6/5, using the known tail law above its arc-order cutoff and the [orthogonal degree rule](https://github.com/eliottcassidy2000/math/blob/81dc08534a2c9cd6674c37eeaf27894c13b756c1/research/lagrange-gilbreath-three-short-orthogonal-sieve-log-three-halves.md), the best achievable threshold coefficient by this test is the unique solution s* of
    s* = (3/2)·[(3−s*) log((6−3s*)/(3−s*)) + log(3/(6−3s*))].
It lies between 1.13943 and 1.13944. Thus limsup log B_min/t ≤ s*/3 = 0.37981185… in the same odd-dyadic three-short wheel setting, slightly improving 0.38. This optimizes the particular two-equal-run sieve parameters below; it does not claim an optimum over all layouts or all sieves.

## Why the cutoff and the longest run balance exactly

Write v=3−2s, a=3−s, z=6−3s. For tail wheel coordinate x=p/M≥a, the arc calculation of the cited source applies with variable s: the forward-covering interval has lower endpoint (x−v)/2 and upper min(s,x/2). In reverse order the first interval has length (s−x/2)_+, and the other has length ((x+s)/2−(x−v))_+. The inequalities used there hold throughout 1<s<6/5: x≥s+v and x≥2s−v. Their sum is 3a/2−x for a≤x≤z, and (3−x)/2 for z≤x≤3. Thus the actual limiting forbidden fraction q_s(x) is this length divided by x. In particular q_s(a)=1/2 and q_s(x)<1/2 for x>a.

Aligning through α≥a spends CRT exponent α−b if the long gap is a primorial through bM. The sieve threshold is b>max(s, α/2+∫_α^3 q_s(x)dx). The derivative in α of the second term is 1/2−q_s(α), so the least permitted cutoff α=a minimizes it. Substituting and evaluating the integral gives
    F(s)=(3/2)[a log(z/a)+log(3/z)].
A useful cancellation is z=3a−3: differentiation gives F′(s)=−(3/2)log(z/a)<0 on the whole range. The longest-run requirement b≥s increases. At s=1, F(s)=3 log(3/2)>1; at s=6/5, F(s)=1.11038…<6/5. Therefore their maximum is uniquely minimized at the crossing. The two stated rational brackets can be checked from the convergent log expansion log x=2Σ_(j≥0)((x−1)/(x+1))^(2j+1)/(2j+1), using ten terms and a geometric remainder. Taking any b>s* supplies a positive margin in the sieve for these fixed run proportions.

The [three-short unequal-endpoint construction](https://github.com/eliottcassidy2000/math/blob/0022750e1e5ed97158d459277145021f7086d6a7/research/erdos-gilbreath-three-short-unequal-runs-improve-orthogonal-sieve.md) instead narrows just one of the two tail orders while keeping a different alignment range. Here the two leading runs equalize the early phase and make the alignment cutoff itself cheaper. Neither construction supplies actual consecutive primes.
