# A uniform linear ray for odd Chebyshev multipliers on the Pell companion rail

**Proved.** For odd l=2m+1≥3 and d≥3m+1, the integer
```
A_(4dl) / A_(4d) = Q_l(A_(4d)),     Q_l(X)=T_l(X)/X
```
is not a square. Here (1+√2)^j=A_j+P_j√2, and T_l is the usual Chebyshev polynomial. This replaces the finite list of certified multipliers in [the odd-multiplier fence](https://github.com/eliottcassidy2000/math/blob/a73054b4b0e8fe9e59080e0c709e5f00069ec70d/research/erdos935-companion-pell-odd-multiplier-fence.md) by one uniform ray. In particular, a remaining twice-prime start on the [Pell companion rail](https://github.com/eliottcassidy2000/math/blob/2156e88ea67698a925a8a25736e4170dfab64d17/research/littlewood-erdos935-twice-prime-kernel-remaining-pell-rail.md) cannot have an index j with an odd prime divisor l not congruent to 1 mod 16 and j ≥ l(3l−1)/2. This is a square-root-scale exclusion for those prime divisors, not a classification of the indices.

## Clear denominators by degree, not by the full polynomial's height

The roots of T_l are simple and lie strictly in (−1,1). Removing 0 and pairing opposite roots leaves
```
Q_l(X) = 2^(2m) X^(2m) F(X^(−2))²,
F(t) = ∏_(i=1)^m (1−r_i² t)^(1/2) = ∑_(i≥0) b_i t^i
```
with 0<r_i<1 and the analytic branch F(0)=1. On |t|=1/2, |F(t)|≤(3/2)^(m/2)≤2^m; hence |b_i|≤2^(m+i).

The coefficient of X^(l−2i) in T_l(X) is (−1)^i 2^(l−2i−1) times the integer binom(l−i,i)+binom(l−i−1,i−1), with the i=0 convention. This follows from the usual Chebyshev recursion or its explicit binomial expansion. Thus the coefficient of t^i in F(t)² has denominator dividing 2^(2i). In the formal square root use (1+u)^(1/2); binom(1/2,h) has denominator dividing 4^h, and a term contributing to t^i uses h≤i and coefficients whose total index is i. Therefore b_i has denominator dividing 2^(4i). Set D=2^(2m) and S(X)=2^m∑_(0≤i≤floor(m/2)) b_i X^(m−2i). Then DS has integer coefficients, bounded in absolute value by 2^(5m).

## The gap lasts along the whole ray

For x≥2, the geometric tail gives
```
|D sqrt(Q_l(x)) − D S(x)| ≤ 2^((9/2)m+2) / x.
```
Indeed bound the first omitted coefficient by 2^(m+floor(m/2)+1), use x^(m−2(floor(m/2)+1))≤1/x, and bound the remaining geometric sum by 2. The polynomial R=D²Q_l−(DS)² is nonzero because Q_l has simple roots. Its integer coefficients have absolute value at most 2^(13m): the coefficients of Q_l are bounded by 2^(3m) using its factored form, and those of (DS)² by (m+1)2^(10m). The elementary root bound gives |z|≤1+2^(13m) for every root z of R. For integer x≥2^(14m+1), the displayed error is strictly between 0 and 1 in absolute value. It is impossible for D sqrt(Q_l(x)) to be an integer, since DS(x) is one; in particular Q_l(x) is not a square.

Here A_(4d)=((1+√2)^(4d)+(1+√2)^(−4d))/2>2^(5d−1), since (1+√2)^4>32. Thus d≥3m+1 puts x above the required ray. The proof only uses integer square exclusion; it does not assert that each Q_l is prime or rule out much smaller d.

## Application to the named prime fence

Let l be an odd prime divisor of j with l≠1 mod 16 and put d=j/l. Every odd prime divisor of A_(4d) is 1 mod 16 by the [marked-order lemma](https://github.com/eliottcassidy2000/math/blob/a73054b4b0e8fe9e59080e0c709e5f00069ec70d/research/erdos935-companion-pell-odd-multiplier-fence.md), while gcd(A_(4d),Q_l(A_(4d))) divides l because Q_l(0)=±l. Thus the factors are coprime. A_(4d) is an odd nonsquare by the elementary quartic argument in the same note. Once j ≥ l(3l−1)/2, both factors are odd nonsquares, so the center has at least two distinct odd primes of odd valuation. This excludes squarefree kernel 2p at such an index. The exceptional residue class l≡1 mod 16, indices with no small odd divisor, and the full #935 limit remain open.
