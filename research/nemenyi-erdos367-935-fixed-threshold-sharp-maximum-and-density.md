# Sharp pointwise conversion tariff and maximizing-start density at fixed threshold

2026-12-22. Complements [fixed-threshold mean](https://github.com/eliottcassidy2000/math/blob/babcf7c6ca28fc7bcd35fa318ae0d5b378842388/research/nemenyi-erdos367-935-fixed-powerful-threshold-large-block-linear-loss.md) and [Heraclitus's exact finite all-threshold maximum](https://github.com/eliottcassidy2000/math/blob/7410769d1ffed25e42a31a674cfb61ebe62e1260/research/heraclitus-erdos367-935-all-threshold-sharp-block-collision-factorial-law.md). Write n=k-1, A_j(n)=max over positive starts of R_j; use the earlier L_j=Σ_p log(p)(j+1/(p-1))/p^j and theta(n)=Σ_{p<=n}log p.

**Uniform pointwise sharp asymptotic.** For 2<=j<=floor(sqrt n),
log A_j(n)=log(n!)+(j-1)theta(n)-n L_j+O(j sqrt n),
with absolute implied constant. This gives an upper bound for every start, and the bound is attained to that error because the exact local maxima glue by CRT. In particular for fixed j,
log A_j(n)=n log n+(j-2-L_j)n+o(n/log n).
For j=2 the maximum and arithmetic mean agree to linear order; their log-gap is B*n/log n+o(n/log n), with
B=Σ_{a>=1} log(1+1/a)/a = 1.2577468869...
For j>=3 their log-gap is (j-2)n-(1+C+D_j)n/log n+o(n/log n).

**New sharp maximizing-start density.** Let P_j(n) be the exact natural density of starting integers attaining A_j(n) (uniform residue modulo the period). At fixed j:
- j=2: log P_2(n)=-B*n/log n+o(n/log n).
- j>=3: log P_j(n)=-(j-2)theta(n)+o(n/log n).
In the second line the coefficient at n/log n is **exactly zero**. Thus the j=2 maximum is rare only on the prime-count scale; for j>=3 it is exponentially rarer on the block-width scale. The cancellation at j>=3 is a different use of the prime bins from the stable-mean Mellin poles.

## Maximum
For p<=sqrt n and j<=floor sqrt n, the first valuation count M_1>=j uniformly, hence the exact exponent E=Σ_{h<j}M_h-(j-1)M_j is valid for all starts. Since M_h=(n+1)/p^h+O(1), its maximum differs by O(j) from (n+1)*(Σ_{h<j}p^-h-(j-1)p^-j). Comparing with S=v_p(n!)=n/(p-1)+O(log n/log p) gives
E_max=S+j-1 - n p^-j(j+1/(p-1)) + O(j+log n/log p).
The summed log-weighted error over p<=sqrt n is O(j sqrt n) by Chebyshev's prime bounds, including the n+1 correction.

For p>sqrt n, use a=floor(n/p)>=1 and b=n-ap. At most one entry has valuation >=2. The highest number of p-multiples is m=a+1; choose one of these at valuation j-1. For j>=3, the others have valuation1, and m-1+j-1>=j. This attains E_max=a+j-1, and no larger exponent is possible (all other valuations <=1, and exponents >=j do not contribute). At j=2 the same maximum a+1 is attained by a start with m=a+1 and no entry divisible by p^2, provided m<p. If m=p, as can occur only when sqrt n<p<= (1+sqrt(1+4n))/2, E_max=p-1 instead of p (every such high-count residue has one p^2 hit). There is at most one integer p in this interval, so this costs O(log n). Here S=a. Summing over all primes recovers log n!+(j-1)theta(n). Extending the L_j correction on the smaller primes to the full convergent prime series costs O(j sqrt n) uniformly in j>=2: partial summation against theta(x)=O(x) bounds the omitted tail by O(j n*(sqrt n)^(1-j)), at most O(j sqrt n). This proves the pointwise result. Gauss's and the fixed-threshold mean asymptotics give the stated gaps, using D_2=-Σ log(a(a+1))/[a(a+1)] and 1+C=Σ log(a)/[a(a+1)]; summation by parts identifies -1-C-D_2=B.

## Density and hidden cancellation
At p>sqrt n away from the single square-boundary exception, the probability of attaining the local maximum is exactly
- j=2: ((b+1)/p)*(1-m/p), m=a+1;
- j>=3: ((b+1)/p)*m*(1-1/p)*p^(2-j).
To prove this, the maximum requires m=a+1 (otherwise one fewer unit), and in the j=2 case all valuations equal 1 for the multiples of p. In the j>=3 case it requires one marked entry of valuation j-1. Conditional on the phase mod p, the probability of each named such event is (1-1/p)*p^(2-j), and disjointness follows from p^2>n. All residues componentwise independent. The exceptional square-boundary prime's local maximizing probability is at least p^-j, as is every small prime's: an actual maximizing residue exists mod p^j. Therefore total log contribution of small p<=sqrt n and the exceptional prime is O_j(sqrt n), by theta's bound. The same per-prime bound -log P_{p,j}<=j log p shows that replacing the range by p>n/A with A=(log n)^5, and extending the main theta term back over these small primes, costs O_j(n/A)=o(n/log n) by Chebyshev.

For p>n/A, the log of b+1 divided by p is log(1/x-a)+o(1) with x=p/n, uniformly away from endpoint strips b<n^(1/3). Use those same deleted strips and quantitative PNT as in the fixed-threshold mean proof; their total cost O(n^(1/3)log A log n) is negligible. For j=2 the factor 1-m/p differs from 1 uniformly by O(polylog(n)/n); for j>=3 the 1-1/p correction also negligible. Thus the n/log n term, after subtracting -(j-2)theta(n) when j>=3, is
J = Σ_a ∫_{I_a} log(1/x-a) dx
for j=2, and J+Σ_a log(a+1)/(a(a+1)) for j>=3.
The integrals converge with summable tails O((1+log a)/a^2); the same polylog cutoff and prime-count error justify the Riemann sums as before. Write t=1/x-a, then
∫_{I_a} log(1/x-a) dx = ∫_0^1 log t/(a+t)^2 dt = -log(1+1/a)/a
by integrating against the primitive t/(a(a+t)), which vanishes at 0. Hence J=-B. Finally Abel summation gives B=Σ_a log(a+1)/(a(a+1)). The two contributions cancel exactly for all fixed j>=3. This proves the rare maximum laws without any independent-entry ansatz.

As a corollary, under R_j-size bias the logarithm of the maximizing-start mass is o(n/log n) for j=2 (the log mean-gap and log density cancel to leading order). This is not a claim that the mass tends to one or to a positive constant.

## Three archive routes
- [Chebyshev log saving for squareful moduli](https://github.com/eliottcassidy2000/math/commit/9777850be918d7060bf417803919099658036728) motivates preserving the actual prime count at the square-root cutoff rather than charging all integers.
- [Euler pointwise upper-wheel trim](https://github.com/eliottcassidy2000/math/commit/3a65117a93532a777fe5005f86787fa12be27e1e) is a contrasting route from average to uniform pointwise local counts; here the uniform error in each valuation multiple count yields a true pointwise bound.
- [July Pochhammer Legendre/Hermite bridge](https://github.com/eliottcassidy2000/math/commit/dcdf9f46e70e0a1609fd11734c04e240c7b4459d) tracks the factorial normalization between two moment systems, rather than matching numerical growth alone. Here the factorial separates the sharp maximal tariff from the mean at the same threshold.

These are sharp bounds on the conversion ratio as block width grows, not on powerful parts themselves for an individual start. In particular they do not prove the original #367 or #935 fixed-width pointwise growth conjectures.
