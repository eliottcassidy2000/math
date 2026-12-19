# Exactly two consecutive triples have an odd-prime squarefree kernel

For positive n, the squarefree kernel of n(n+1)(n+2) is an odd prime precisely at **n=8 and n=9800**, giving primes 5 and 29 respectively. This is an unconditional complete classification of Littlewood's [moving odd-prime twist](littlewood-erdos935-prime-twist-two-pell-rails.md), not a classification of twists with several prime factors or a proof of the all-start powerful-part bounds.

## Reduction to the two marked rails

If n is odd the three terms are coprime, so two would have to be positive squares within distance two, impossible. If n is even, one endpoint has 2-adic valuation one. The other has odd 2-adic valuation because the overall kernel is odd. The odd prime p cannot belong to the center's squareclass: then both endpoints would be twice squares differing by two, impossible for positive squares. Therefore the center is a square, and the two endpoints have squareclasses 2 and 2p, in either order. These are the two Pell rails of the linked note.

Use u=1+√2 and write u^i=A_i+P_i√2. Here P_i are the Pell numbers 0,1,2,5,… . Use [Ljunggren's theorem, also stated in Cohn, Perfect Pell Powers](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/FC63F15647E84273C77B910D003C0192/S0017089500031207a.pdf/perfect_pell_powers.pdf#page=1): the only square Pell values are P₀=0, P₁=1, P₇=169.

## Forward rail

The positive Pell equation forces n=A_(2j)^2−1, j≥1. Multiplying the two odd-index unit coefficients gives the exact factorization
```
n+2 = A_(2j)^2+1 = 2 P_(2j−1) P_(2j+1).
```
For instance use 2√2 P_i=u^i+u^(-i) at odd i; multiplying gives u^(4j)+u^(-4j)+u²+u^(-2), and u²+u^(-2)=6. Strong divisibility of the Pell recurrence gives gcd(P_(2j−1),P_(2j+1))=1: the indices have gcd one. The same fact follows by reducing the invertible Pell recurrence and applying its addition formula as the Euclidean algorithm on indices.

Since the product after dividing by two must be p times a square, at least one of those two coprime Pell numbers is square. Ljunggren leaves j=1,3,4. The pair values are (1,5),(29,169),(169,985); the third pair has kernel 985=5·197, not a prime. The first two give exactly n=8 and n=9800.

## Reverse rail

The negative Pell equation forces n=A_(2j+1)^2−1 for j≥0. Expand adjacent unit products:
```
(A_(2j+1) + (−1)^j)/2 = A_j A_(j+1),
(A_(2j+1) − (−1)^j)/2 = 2 P_j P_(j+1).
```
Thus n=8 A_j A_(j+1) P_j P_(j+1). For j≥1 the four displayed factors are positive and pairwise coprime: use A_i²−2P_i²=(−1)^i, A_i odd, and the transitions A_(j+1)=A_j+2P_j, P_(j+1)=A_j+P_j. Since n must have squareclass 2p, at most one of the four factors can be nonsquare. In particular one of P_j and P_(j+1) is square, so j∈{1,6,7}, after omitting j=0 with n=0. At j=1 the factors A₂=3 and P₂=2 are already both nonsquare. At j=6 use A₆=99 and P₆=70; at j=7 use A₇=239 and P₈=408. Thus the reverse rail has no examples.

The proof keeps both adjacent unit indices marked. In particular there is no moving one-odd-prime twist left on which an eventual counterexample could hide. As before, arbitrarily growing squarefree cores with several prime factors are a different case.
