# Dyadic prime-radix marks amplify the parity effect to 2^(m−d−1)

Euler's [four-column calculation](https://github.com/eliottcassidy2000/math/blob/865ff2fbb0ee76bb964e54fe58b9e4113df7dcd4/research/hardy-littlewood-prime-radix-hole-parity-conditional-density.md) gives zero or a factor of two. There is an arbitrary-depth analogue with d independently chosen actual prime radices. For fixed d≥2 put m=2^d. Take mR binary digits with exactly mR/2 ones and write C_i for the number in column i modulo m. As R grows through even values, the joint-to-product ratio tends to 2^(m−d−1); on odd R the joint is exactly zero with the same marginal leading terms. Thus the three- and four-layer ratios are 16 and 2048. The radix may vary with R and this is an integer histogram statement, not a primality law for the tested integers.

## Each prime reads one dyadic level

For j=1,...,d, choose distinct primes P_j≡1 mod 2^j, P_j≥5, and greater than (mR)^(2^(j−1)). By CRT choose b divisible by six and with b mod P_j a primitive root of order 2^j. Let l=2^(j−1). The P_j residue of the word U is the evaluation of
```
F_j(T) = sum_(0≤i<l) (S_i−S_(i+l)) T^i,
S_i = sum_(a≡i mod 2^j) C_a.
```
If the residue vanishes, P_j divides the integer norm of F_j(ζ_(2^j)): equivalently it divides the cyclotomic resultant, since the two polynomials have a common root modulo P_j. Its absolute value is at most (mR)^l, since each conjugate is bounded by the sum of absolute coefficients. Thus the norm vanishes, and F_j is identically zero by the cyclotomic degree l. Conversely zero differences give zero residue. Hence P_j reads exactly the dyadic sibling-sum equalities at level j. All levels together force all C_i equal by induction from the fixed root total.

As in the two-mark construction these zeros can be implanted at distinct named offsets: choose S≡5 mod 6 and S≡−(2j−1) mod P_j, and set n=b^t U+S with 0≤S and S+max(2,2d−1)<b^t. This has the mod-6 twin candidate condition and the +2 carry stays inside the suffix. The j-th mark is exactly P_j|n+(2j−1). There is no claim that n,n+2 are prime.

## Exact counts and comparison

Let G=m/2^j and l=2^(j−1). For the j-th single mark, the exact numerator relative to binom(mR,mR/2) is
```
[z^(mR/2)] (sum_(i=0)^(GR) binom(GR,i)^2 z^(2i))^l.
```
To get its asymptotic, sample all bits independently fair and condition on their total. Each sibling pair has GR bits per shore, so its equality has probability binom(2GR,GR)/4^(GR) ~ (π GR)^−1/2. Given these equalities, the counts on one side of each pair are independent with mass binom(GR,i)^2/binom(2GR,GR). Their doubled sum has the same leading variance mR/4 as the original total, but span two instead of one. Its central probability is asymptotic to twice the original central probability: apply Stirling uniformly for |i−GR/2|≤(GR)^(1/2+1/12), where the Gaussian approximation holds with relative error o(1), and sum the l-fold convolution as a Gaussian Riemann sum; the tails are exponentially small by the successive binomial ratio. The central value mR/2 is even for d≥2, regardless of R. Therefore the j-th marginal is asymptotic to 2(π GR)^(-l/2).

The joint numerator is zero for odd R. For even R, it is exactly binom(R,R/2)^m, since each column count must equal R/2. Stirling gives joint probability sqrt(m)(2/(π R))^((m−1)/2). Dividing by the product of marginal asymptotics and using Σ l=m−1 and Σ (d−j)l=m−d−1 gives the claimed factor 2^(m−d−1). A positive continuous Gaussian heuristic alone misses that the projection lattices have different indices.

Three unrelated archive lenses: [Fermat diamond norm seams](https://github.com/eliottcassidy2000/math/commit/36ed8f7b2a573704db4076b86d59be1aa54d8735) (a norm gates a joint alignment); [sheared-torus parity cosets](https://github.com/eliottcassidy2000/math/commit/34a7589a8baca691b5aab8032bc287e3b648bda1) (the integer coset survives after the real geometry is known); [negative Collatz inverse roots](https://github.com/eliottcassidy2000/math/commit/6607b39e859e941fd77746470f4f97d322bdb385) (a size read and a measure read must not be conflated).
