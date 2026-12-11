# The #699 all-column row certificate has a sharper CRT exceptional bound

Euler's full-power rail certificate passes every column once the part of n-1 supported above the first-index cutoff exceeds one quarter of the square of the small-prime part of n. The smooth-part exceptional estimate improves from a Hölder exponent 1/3 to a direct truncated-CRT exponent 1/2. For logarithmic cutoffs it also gives a polynomial saving in the number of uncertified rows.

Let n lie in [X,2X], 2<=y<=sqrt(X), and write m_0,m_1 for the y-smooth parts of n,n-1 (full powers). If
```
m_0² m_1 < 4(n-1)
```
then for every 2<=i<=y and i<j<=n/2, a common prime greater than y divides the two binomial coefficients. Indeed if no such prime from n and n-1 gives a carry, Kummer up through the full prime powers gives D_0|j and D_1|j(j-1) with D_0=n/m_0, D_1=(n-1)/m_1. Every corresponding p>y already gives a first-digit carry for i. Write j=tD_0. As n=1 modulo D_1, one gets D_1|t(t-m_0), whereas 0<t<=m_0/2 and |t(t-m_0)|<=m_0²/4.

## Direct joint truncated sieve

Let n be uniform on the integer rows in [X,2X]. For 1<=Z and yZ<=X, and 0<beta<1, one has the uniform bound
```
P(m_0 m_1 >= Z)
  <= 3 Z^-beta prod_{p<=y} [(1-1/p)/(1-p^(beta-1))]².
```
To prove it, pick divisors d|m_0, e|m_1 by multiplying individual prime factors, stopping as soon as de>=Z. This ensures de<=yZ. Define the multiplicative nonnegative divisor weight g_beta by g_beta(1)=1 and g_beta(p^k)=p^(k beta)-p^((k-1)beta). The sum of g_beta(d')g_beta(e') over divisors of d,e is (de)^beta. Therefore the truncated sum over d'|n,e'|n-1 smooth and d'e'<=yZ is at least Z^beta on the bad event. For each pair in the truncated sum, the congruences are inconsistent unless gcd(d',e')=1, and otherwise have probability O(1/(d'e')) by CRT, with upper constant 3 since d'e'<=X. Drop the coprimality restriction for an upper bound and extend to the convergent Euler products. This retains the normalized local factors: simply counting divisors instead would pay an unnecessary log y baseline.

For an uncertified row, m_0 m_1>=2 sqrt(n-1), so take Z=sqrt X. Let u=log X/log y->infinity. If log y>=3 log u, set beta=(log u-2log log u)/log y, for large enough u. The logarithm of the Euler product is O(t e^t), t=beta log y: differentiate each log local factor or bound it by a constant times beta (log p) p^(beta-1), using beta<=1/2. Mertens' sum of (log p)/p gives the bound. It is o(u log u). Thus
```
# uncertified rows / X <= exp(-(1/2-o(1)) u log u).
```
This counts rows, and all j simultaneously on each retained row; it is not a bound on the actual counterexamples to #699.

## Fixed and logarithmic first-index cutoffs

For fixed y take beta=1-epsilon or use the direct CRT count to get O_y(sqrt X (log X)^O_y(1)) uncertified rows. In detail, choose d,e as above and count candidate pairs with both y-smooth and de<=y sqrt X; their total number is polylogarithmic for fixed y, and each CRT class has at most O(sqrt X) rows since de>=sqrt X.

More generally, for y=(log X)^A with fixed A>0, take any fixed beta<min(1,1/A). The logarithmic Euler product is O_beta(y^beta) = o(log X), bounding the number of uncertified rows by
```
X^(1 - min(1,1/A)/2 + o(1)).
```
This exponent follows by taking beta up to its limiting value. It applies to every i up to the cutoff on the same rows.

Archive prompts: Berggren addresses in the Fermat fibers (0e26eef4), Pollock prime-power valuation rails (d653b91a), and dense-certificate covariance via quotient and remainder (4c370138). They suggested stopping a factor address before the CRT modulus becomes too tall, rather than estimating the two untruncated smooth parts separately.
