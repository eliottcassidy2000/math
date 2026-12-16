# Actual prime banks can hide a growing number of CRT moments

The [fixed-order actual-prime alias](https://github.com/eliottcassidy2000/math/blob/4d50d8c8800338a8fe2ad412168d2e79d120ee2e/research/gilbreath-clean-tail-disjoint-actual-prime-banks-same-full-law.md) gives disjoint equal-law banks for each fixed m. Averaging the two-form sieve losses lets m grow with the prime interval.

**Theorem.** Fix a positive integer L. For all sufficiently large X and all integers 0≤m≤c log X/log log X, for a sufficiently small absolute c>0, there are disjoint sets A,B of distinct primes in (X/2,X], of equal size ≫X/log X, with
```
product_(p in A) (p-L-j) = product_(p in B) (p-L-j)   (0≤j≤m).
```
In particular their unnormalized marked CRT survivor laws agree on up to m sites whenever the endpoint and live addresses are distinct modulo every bank prime. One sufficient geometry is a board of span less than X/2 with L marked endpoints. This does not assert actual prime endpoint packets.

## 1. An averaged smoothness loss, uniform in the number of shifts

For integer k,b≥1 put G(n)=product_{odd prime l|n}(l-1)/(l-2). For k≤K with K polylogarithmic in X, and b≤L+m, the number of rejected primes represented by p=kq+b, q prime and q>X/K, is
```
O( G(kb) X / (k log^2 X) ).
```
Here and below the constants can be taken absolute when X is sufficiently large for fixed L. If gcd(k,b)>1 there are no such primes in (X/2,X], since each candidate is divisible by a prime factor of b≤L+m. Otherwise, put T=X/k, R=T^(1/10) and use the [Selberg upper-bound sieve, Theorem 30](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/) on 1≤q≤T, dropping the prime 2 from the sieve. At odd l, the number of roots of q(kq+b) is two if l∤kb and one otherwise. All counted primes q and p are larger than R: in fact p>X/2 and q=(p-b)/k≥T/3 for large X. The squarefree remainder at d is bounded by 2^omega(d). In the Selberg sum use only primes l≤z=R^delta for a small absolute delta. Writing h(l)=ν(l)/(l-ν(l)) gives J=sum_{d≤R} h(d). In the probability distribution on squarefree d induced by the Euler product, E(log d)=sum_{l≤z} ν(l)log(l)/l≪log z. Choosing delta small, at least half the Euler-product mass has d≤R by Markov. Mertens' product then gives J≫(log R)^2/G(kb): away from primes dividing kb the factors differ from (1-1/l)^(-2) by a convergent product, and each bad prime changes a two-root factor to a one-root factor by the reciprocal of G's local factor. The remainder sum is O(R²(log R)^5), since for squarefree d the weight τ3(d)2^omega(d) equals τ6(d). This is dominated by T/log²T. Since k≤K is polylogarithmic, log T is comparable to log X, proving the uniform estimate.

If a shift p-b has a prime factor above X/K, write p=kq+b with k≤K and apply this bound. The union over b=L,…,L+m and k≤K costs
```
O( X/log²X · (m+1) · (1+log K) ).
```
Indeed G(kb)≤G(k)G(b), while sum_{n≤Y}G(n)=O(Y) follows by expanding
G(n)=sum_{d|n} w(d), w squarefree supported on odd primes, w(l)=1/(l-2): the product for sum w(d)/d converges. This also gives sum_{k≤K} G(k)/k=O(1+log K). For fixed L, sum_{L≤b≤L+m}G(b) is O(m+1) with an absolute constant once m≥L (or use the subset of the longest shift interval below).

## 2. A signature count uniform at that order

It suffices to construct banks for m=floor(c log X/log log X), then use the same banks for smaller m. Take K=ceil(D(m+1)log(2m+2)) with D a large absolute constant. For c small, the preceding cost is less than X/(8 log X), and the prime number theorem leaves N≫X/log X primes all of whose m+1 shifts have prime factors ≤X/K.

For a subset of those N primes, record its m+1 valuation vectors of the products. As in the fixed-order proof, the logarithm of the number of signatures is at most
```
(m+1) sum_(l≤X/K prime) log(1+X/(l-1)).
```
For l≤sqrt(X) this is O((m+1)sqrt(X)log X)=o(X/log X). Above sqrt(X), dyadic blocks descending from X/K give O((m+1)(1+log K)X/(K log X)) using π(y)≪y/log y. Choose D large enough that the total is at most N log(2)/4. The choice of c can then be made small enough for the sieve loss; the growth of K is still O(log X).

In the middle layer of subsets some signature fiber has at least 2^(3N/4)/(N+1) members. A Hamming ball of radius N/10 contains at most exp(N H(1/10)) members, with H(1/10)<(3/4)log 2, so two equal-sized subsets in this fiber differ in more than N/10 positions. Cancel their common part. This leaves disjoint A,B of equal size >N/20 and preserves all product equalities. Normalizing by the j=0 identity and applying inclusion–exclusion gives the entire labeled law on at most m sites, not just its mean and variance.

## Limits

This extends the number of invisible reads, not the search for short literal aliases. It does not determine whether order larger than log X/log log X is possible, or say anything about the primality of the marked endpoints of a start drawn from either wheel.
