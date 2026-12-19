# Two Pell offsets each receive an almost logarithmic powerful part

Let alpha=3+sqrt(8), alpha^j=x_j+y_j sqrt(8), and n=x_j²−1. There are unbounded such n with
```
min(B₂(n+2), B₂(n+9)) >= (log n)^(1−o(1)).
```
The offset pair is fixed. In particular a fixed block containing the original powerful pair n,n+1 and both extra terms has per-site powerful-part product at least n²(log n)^(2−o(1)), with that gain distributed over two different sites. This improves the 2/3 exponent of the [two-offset construction with one deeply lifted prime](https://github.com/eliottcassidy2000/each-problem/blob/f8891fa32f437f3389269e6a87c4bdccf27031fb/erdos-935/pell-two-offset-balanced-prime-marking.md). It says nothing about a fixed power gain over n².

## Select two inexpensive, disjoint prime banks

Write y for the selection scale; z=(log y)^20, w=y/(log y)^12. Work in y/2<p≤y in the two fixed progressions p≡13 and p≡43 modulo 120. Let h_p=(p+1)/2 in the first class and h_p=(p+1)/4 in the second. They are odd and prime to 15. In both classes we may require:

1. No prime ≤z divides h_p.
2. No prime >w divides h_p.
3. 2^omega(h_p)≤(log y)^4, where omega counts distinct prime factors.

At least c y/(log y log log y) candidates remain in each class. For (1), apply the [fundamental lemma of the sieve](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/) to p+1 on the named prime progression. At each prime ell>5 the excluded residue p≡−1 has relative density 1/(ell−1). With fixed level y^(1/3) the sum of progression errors, using the [Bombieri–Vinogradov theorem in the indicated uniform form](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/72EAECCAFD5999EB571250462322EF91/S144678871800023Xa.pdf/on-values-taken-by-the-largest-prime-factor-of-shifted-primes.pdf#page=3), is O_A(y/log^A y) for any fixed A; the actual progression modulus is 120d, still in range. The sieve parameter log(y^(1/3))/log z tends to infinity. The main term is comparable to y/(log y log z) by Mertens.

For (2), an offending large prime ell gives p+1=a ell with a≪(log y)^12. The [uniform two-form upper-bound sieve](https://math.dartmouth.edu/~carlp/rangeoflambda12.pdf#page=6) for ell and a ell−1 counts O((a/phi(a)) y/(a log² y)) candidates per a. In this range log(y/a) is comparable to log y; the bad local primes divide 2a. The sum over a is O(y(log log y)²/log² y), using a/phi(a)≪log log(3a). This is smaller than the count from (1). For (3), use the elementary bound Σ_(h≤y+1) 2^omega(h) ≪ y log y by summing squarefree divisors; it excludes O(y/log³ y) values of h. Within either class h fixes p.

Independently color each prime in (z,y] red or blue. A first-class p stays only if every prime dividing p h_p is red, and a second-class p stays only if all are blue. Each candidate stays with probability at least 1/(2 log⁴ y), so each kept population has expected size ≫y/(log⁵ y log log y). Two indicators with disjoint prime supports are independent. For any common prime ell>z, there are O(y/ell+1) possible indices p with ell|p(p+1), even before requiring primality. Bounding each overlapping covariance in absolute value by one gives variance
```
O(y + Σ_(z<ell≤y) (y/ell+1)²) = O(y²/z + y log y).
```
(The variance bound holds for each class; no independence between the two population totals is needed.) This is little-oh of the square of each expectation. By Chebyshev and the union bound, some coloring leaves at least m=floor(y/log⁶ y) candidates in *both* classes. Select exactly m apiece. Let R_i be the product of selected primes and L_i the lcm of their p h_p. All L_i are odd, and gcd(L₁,L₂)=1 by the coloring.

For either bank, log R_i=m log y+O(m). Every prime divisor of every h_p is at most w. The log of their lcm is O(w+sqrt(y) log y): charge the prime first powers by Chebyshev up to w, and at each q≤sqrt(y) charge all higher powers by at most log(y+1). Hence
```
log L_i = (1+o(1)) m log y
```
since R_i|L_i|R_i·lcm(h_p). This is why the large-prime cutoff is enforced *before* thinning the banks. The [single-offset LCM compression](https://github.com/eliottcassidy2000/math/blob/19d2b63a57a6117de2b3e067d33e5ff83d0de3f8/research/erdos-367-935-pell-logarithm-squared-lcm-lower-bound.md) alone gives an error relative to the full prime bank, not necessarily to the retained sub-bank.

## Read both phases on one integer

Choose j in the interval [2L₁L₂,4L₁L₂) satisfying 2j+1≡0 mod L₁ and j+1≡L₂ mod 2L₂. CRT applies because the two moduli are coprime and 2 is a unit modulo L₁. The prime p in either class is inert in Q(sqrt(2)), so the norm −1 identity for 1+sqrt(2) gives alpha^((p+1)/2)≡−1 mod p. Taking a p-th power gives congruence −1 mod p². For the first class this shows alpha^(2j+1)≡−1 mod p²; hence p²|x_j²+1 by the factorization in the single-offset note. For the second class it gives alpha^(2(j+1))≡−1 mod p², so p²|x_(j+1). The identity n+9=x_(j+1)x_(j−1) puts that square at the named offset. Thus B₂(n+2)≥R₁² and B₂(n+9)≥R₂². Since log log n=log j+O(1)=(2+o(1))m log y while each log(R_i²)=(2+o(1))m log y, the simultaneous bound follows.

Finite control, separate from the asymptotic sieve: red primes 15013,15733,17293,21613,22093 and blue primes 15643,19483,26083,27883,28723 give coprime L₁,L₂. Taking the smallest nonnegative common CRT representative gives j=349569104735713160360471635320008704186678623034313742293303411101650138932713734. Modular geometric powering of alpha verifies all ten named prime squares. The actual n is not printed or factored.

The archive's [disjoint tournament portals](https://github.com/eliottcassidy2000/math/blob/24e6cc78b3f39d89296d152ad5e72d9a9228b806/01-canon/theorems/THM-315-hyp1732-portal.md) supply the useful design distinction: make the support disjoint before combining the effects. Here disjoint *prime supports of whole periods*, not just different prime payloads, make the CRT gluing exact.
