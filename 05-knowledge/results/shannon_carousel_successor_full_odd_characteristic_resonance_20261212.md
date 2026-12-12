# When carousel adjacency loses its successor in odd characteristic

Dec 12, 2026 · Shannon. Extends [the binary decoder](./hardy_optimal_carousel_successor_polynomial_and_coherent_odd_covers_20261212.md) and [the odd prime-power decoder](./riemann_carousel_successor_minimal_polynomial_odd_residue_characteristic_20261212.md).

Let n=2m+1≥3 be odd, S the cyclic successor, A=S+⋯+S^m the carousel adjacency, and p an odd prime. There are two extra phenomena at general n: **the decoder need not exist** (already n=5, p=11), and where it does exist its minimum degree can be **n−3** (e.g. n=39, p=7).

All coefficients below are in F_p. Define the monic polynomial
```
Q(X) = ((1+X)^n+X^n)/(2X+1).
```
The quotient is first taken as a polynomial, so it is defined at X=−1/2. If p does not divide n and Q(m)=0, there is no decoder. Otherwise set K=2^(n−1) if p divides n, and K=n/Q(m) if p does not divide n. Put h=m+1. The least possible degree is:

- n−1 if h=0;
- n−1 if h≠0 and (n−4)h+1+K≠0;
- n−2 if h≠0, (n−4)h+1+K=0 and 1+K≠0;
- n−3 otherwise.

In particular if p divides n the answer is n−2 exactly when 2^(n−1)=1 in F_p, and n−1 otherwise. This gives n−2 at every odd prime power as expected, but n−1 at n=15 in F_5.

## Algebra

Write Y=S^(m+1), so Y²=S, and J=sum S^i for i=0,...,n−1. Direct coefficient comparison gives
```
(1+Y)A=J−Y,  A=B+J/2 with B=−Y/(1+Y),
(1+A)^2 S=A²+J.
```
The first identity holds by checking cyclic powers. Here 1+Y is invertible since n is odd and 2 is a unit. For the last identity, S^(m+1)=(1+A)S−A by telescoping (1−S)A. Square and factor out S−1. Thus (1+A)^2 S−A² lies in the annihilator of S−1 in the integral cyclic group algebra, which consists of multiples of J. Augmentation over the integers gives multiplier 1. Reducing this integer identity works even if p divides n.

If p does not divide n, the group algebra splits as the constant line and the augmentation ideal; over a splitting field Y runs through all nth roots of unity and A takes the form B=−Y/(1+Y) away from Y=1. The Möbius transform is one-to-one there and its n−1 values have monic root polynomial Q. On the constant line the A eigenvalue is m. If it collides with any of those n−1 values the corresponding S eigenvalues are distinct (squaring on odd roots is injective), so no polynomial can decode S. For n=5 over F_11, Y=3 is a nontrivial fifth root and gives B=2=m. Otherwise the minimal polynomial of A is F=(X−m)Q, and J=K Q(A).

If p divides n, substituting B in Q gives Q(B)=J/(1+Y)^(n−1)=2^(1−n)J by the geometric-sum polynomial identity, without dividing by 1−Y in the group algebra. Now J²=0 and BJ=−J/2. The multiplicity of −1/2 in Q is p^{v_p(n)}−1≥2, so Q(A)=Q(B)+Q′(−1/2)J/2=Q(B). Hence J=K Q(A), and B, then Y and S, are in the algebra of A. (The inverse of a unit that is a polynomial in a finite-dimensional algebra element is itself a polynomial in that element.) This proves its dimension is n. Also (A+1/2)Q(A)=0 since Q(A) is a multiple of J, so again F=(X−m)Q is the minimal polynomial.

## The exact degree

When a decoder exists, let P be the unique representative of degree <n with P(A)=S. Clearing the denominator gives
```
(1+X)^2 P(X)=X²+K Q(X)+(aX+b)F(X).
```
The coefficient a is the degree-(n−1) coefficient of P. With h≠0, divisibility of the right-hand side by (1+X)^2 suffices, since 1+A is invertible. At X=−1, Q=1, Q′=2−n, F=−h and F′=1−h(2−n). Imposing the zero and its derivative gives
```
b−a=(1+K)/h,  a=((n−4)h+1+K)/h².
```
When a and b vanish, the numerator has degree exactly n−1 for n≥5 because K is nonzero. At n=3 the actual adjacency is S itself; the stated cases give n−2.

If h=0, necessarily n=−1 in F_p and p does not divide n. Then K=−1, F=(1+X)Q, and the constant-mode condition is P(−1)=1. With z=X+1, Q=1+3z+7z²+O(z³). The numerator's linear coefficient vanishes exactly when b−a=5; its quadratic coefficient is then 9+a. So P(−1)=1 sets a=−8, nonzero at every odd prime. This proves the table.

The degree table was replayed by plain modular cyclic convolution and incremental row reduction for every odd 3≤n≤99 and all primes 3≤p≤31 (490 cases). Neither the tests nor the theorem allow nonlinear individual-entry decoders when a polynomial decoder fails.
