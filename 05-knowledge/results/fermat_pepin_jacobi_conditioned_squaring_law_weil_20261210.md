# Pépin squaring ladders: what Jacobi conditioning can and cannot change

**Status:** PROVED exact CRT laws, checked on known factorizations. No new Fermat factor or primality result.

Write N=F_n=2^K+1, K=2^n, n≥2, and E=(N−1)/2=2^(K−1). [Pépin's test](https://webspace.science.uu.nl/~beuke106/getaltheorie/getalscript.pdf#page=41) reads a^E≡−1 mod N for a Jacobi-negative base (classically 3). For a composite F_n the stronger negative statement holds:
```
gcd(a^E+1,N)=1 for every integer a.
```
Indeed any prime q|N then satisfies q≤N/3, so v₂(q−1)≤K−2. If q∤a, raising to E therefore leaves an element of odd order mod q, never −1. If q|a, the sum is 1 mod q. A failed Pépin comparison cannot yield even a proper divisor on the minus-one side. On the plus-one side gcd(a^E−1,N) instead gives a random product of odd-order-coordinate kernels, whose exact law does not depend on the Jacobi sign.

## Exact joint law at each squaring depth

Write N=∏ q_i^e_i with s_i=v₂(q_i−1). Sample a uniformly among units modulo N. For t≥0 and 1≤f≤e_i define
```
A_i^−(f)=P(a^(2^t)=1 mod q_i^f)=2^min(t,s_i)/φ(q_i^f).
A_i^+(f)=P(a^(2^t)=−1 mod q_i^f)
       = [t<s_i]·2^t/φ(q_i^f).
```
The superscript here is the sign in the gcd expression (minus or plus 1). The group of units mod an odd prime power is cyclic, so the first equation has exactly the indicated kernel size, and the second has an equally large fiber if and only if −1 is in the image. For f=0 let A_i=1 (no condition).

Let χ_i be the local quadratic character. On the kernel side, the χ_i-weighted mass agrees with the probability when t<s_i, and is zero when t≥s_i: a proper subgroup of the 2-Sylow consists of squares, while the full 2-Sylow is sign-balanced. On the −1 side, if it is nonempty, the corresponding mass equals the probability with sign + when t+1<s_i, sign − when t+1=s_i. This follows by writing a generator to exponent j: the equation 2^t j≡φ(q_i^f)/2 forces j to be odd precisely at the latter depth. With no condition the weighted mass is zero.

For any collection of local requests, define B_i to be that weighted mass if e_i is odd, or simply A_i if e_i is even. Then the probability that all requests hold conditional on Jacobi sign σ=±1 is exactly
```
∏ A_i + σ∏ B_i.
```
This follows from the CRT product and the indicator (1+σ∏χ_i^e_i)/2. The Jacobi sign is fair because N lies strictly between consecutive squares, hence at least one e_i is odd. The formula handles mixed choices of plus and minus side at distinct primes; choosing all minus gives the joint survival function of the prime-power exponents in gcd(a^(2^t)−1,N).

For t≥max s_i the plus side is empty for any positive threshold. On the minus side the B-product is zero for every threshold vector because each odd-exponent coordinate is sign-balanced, with or without its local kernel request. Thus the *whole* gcd distribution is independent of the Jacobi sign, not just its mean. In particular the probability of a proper nontrivial minus-side gcd is
```
1 − ∏_i (1 − 2^s_i/(q_i−1)) − ∏_i (2^s_i/φ(q_i^e_i)).
```
At Pépin depth t=K−1 this applies to every composite F_n. This is a precise random-base description of the pure power-of-two part of a p−1-style gcd check; it does not assert practical performance without knowing the odd cofactors of q_i−1.

## Known-factor controls

For F₅=641·6700417 the two s_i are 7 and the odd cofactors of q_i−1 are 5 and 52,347. The proper-gcd probability is 52,350/261,735≈0.20001146. Seven squarings of base 5 give 635070751 mod F₅, whose minus-side gcd is 641. The base is Jacobi-negative (F₅≡2 mod 5). For F₆=274177·67280421310721 the s_i are both 8 and the odd cofactors are 1071 and 262814145745, giving 262814146814/281473950092895≈0.00093371. These known decompositions are in [Beukers's factor table](https://webspace.science.uu.nl/~beuke106/getaltheorie/getalscript.pdf#page=41); the displayed probabilities and small modular replay are exact.

The distinction between whole-bank and separate local filters, raised by the [weighted covering-block discussion](https://github.com/eliottcassidy2000/math/commit/d11e2bebfd4ef4a4586942b18c1390790eb405e4), is especially clear here: the global Jacobi conditioning can matter early in the squaring ladder, but loses all leverage exactly when the local sign bits become independent of the minus-side coordinates.
