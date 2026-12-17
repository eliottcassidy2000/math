# Exact universal period of the carry-corrected Gilbreath row

The [aggregate carry theorem](https://github.com/eliottcassidy2000/math/blob/c57f4a1d6f19404efdb45d8792e425618859a7e1/research/littlewood-gilbreath-carry-corrected-prime-gap-periods.md) corrects the folded row to the ordinary order-d difference. It gives a lifted dyadic period for any output phase Q and proves sharpness at Q=1. The general polynomial period is also sharp, at **every prime, output phase, and precision**, without any case split at p=2.

Let p be prime, k,d,Q>=1, u=p^v_p(Q), q=Q/u, and V the least power of p at least d+u. In (Z/p^k)[S], put f=(S−1)^d(S^Q−1). Then the least positive T with f dividing S^T−1 is
```
T = q V p^(k-1).
```
This is also the exact universal period on infinite tapes annihilated by f. On a finite window the same divisibility gives agreement everywhere the T-step comparison fits.

## Sharpness at the last digit

Write t=S−1 and g=(1+t)^Q−1. Over F_p the first nonzero term of g has degree u, and the other roots of S^Q−1 (over a splitting field) also have multiplicity u. The root 1 has multiplicity d+u in f. Thus the order of S in the quotient modulo p is exactly L=qV. The upper bound follows from S^L=1+pA in the quotient, then taking p-th powers repeatedly. Since the order divides L p^(k−1) and is a multiple of L, it remains only to show that T/p is not an order.

For k=1 this follows from the first digit. For k>=2 let V=u p^h, h>=1; then d>u(p^(h−1)−1). The proposed smaller exponent is Q p^m with m=k+h−2. Its numerator has the exact factorization
```
(S^(Q p^m)−1)/g = sum_(l=1)^(p^m) binom(p^m,l) g^(l−1).
```
Divisibility by f is equivalent to divisibility of this quotient by t^d, because the monic g cancels even over Z/p^k. Put l*=p^(h−1) and j=u(l*−1)<d. The coefficient of t^j in the term l=l* has valuation exactly k−1: the bracket coefficient in g^(l*−1) is a unit, and v_p(binom(p^m,l*))=m−v_p(l*)=k−1. For l<l*, the binomial valuation is at least k. For l>l*, any monomial of degree j in g^(l−1) uses at least l−l* factors of degree below u, each divisible by p. Hence its total valuation is at least
```
m−v_p(l)+l−l* >= k.
```
For the inequality, if v_p(l)<=h−1 it is immediate; otherwise writing v_p(l)=h−1+r gives l−l* >= p^(h−1)(p^r−1)>=r+1 except p=2,r=1,h=1, where l−l*=1. In that exceptional borderline, the degree j is zero and every g^(l−1) is divisible by t, so the contribution is zero. More directly for h>=2, l−l* is a positive multiple of p^(h−1) when v_p(l)>=h, and already large enough. Therefore the displayed low coefficient survives, and T/p fails.

The monic recurrence quotient supplies witness tapes: multiplication by S on its free basis is invertible, since f has a unit constant term. For any nonzero remainder S^s−1, choose a coordinate functional lambda detecting it and take the tape i -> lambda(S^i). This tape obeys f but fails the s-step comparison at zero. Thus the least common period among all tapes is exactly T. No assertion that a witness is a prime gap tape is needed.

## What transfers to prime runs

If a named corrected row is Q-periodic modulo p^k, its input residues have this T-step period. If their band labels separately have period P and band plus residue identifies the actual half-gap, the exact input period divides lcm(P,T). A bank of coprime precisions works likewise by taking the lcm of the individual periods and the band period, not the product. The integer-period boundary primes then satisfy the earlier [prime-run/primorial cap](https://github.com/eliottcassidy2000/math/blob/6d9398c27b8bf2de6b81c82b90d6e44a1b6b20ca/research/prime-runs-jacobsthal-dickson-and-periodic-gap-bounds.md). The corrected-row periodicity is a hypothesis, not a result for arbitrary primes.
