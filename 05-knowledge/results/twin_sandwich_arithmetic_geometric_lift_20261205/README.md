# Arithmetic and geometric phase means as twin-prime sandwiches

In the [blue/black mean model](https://github.com/eliottcassidy2000/math/commit/d7f84cb885e85e4dadc50f358c4b8d9318ed2997), \(r\) mirror pairs give \(\mathrm{AM}(\chi)=2^{-r}\) and \(\mathrm{GM}(\chi)=4^{-r}\). Their reciprocal centers are \(m=2^r\) and \(m^2=4^r\). This is a way to assign arithmetic addresses to a phase statistic, not a claim that primality predicts the color. Compare the [previous dyadic twin gate](https://github.com/eliottcassidy2000/math/commit/7a35dee6c01f8db6c2c417d0c79fa2727ec75947).

## The square lift packages both old flanks in one new flank

For any even \(m\ge4\),
\[
m^2-1=(m-1)(m+1),\qquad \gcd(m-1,m+1)=1.
\]
Thus, writing \(\Omega\) for prime factors with multiplicity,
\[
m-1,\ m+1\text{ are twin primes}\quad\Longleftrightarrow\quad
\Omega(m^2-1)=2
\quad\Longleftrightarrow\quad
\varphi(m^2-1)=m(m-2).
\]
For the first equivalence both factors are greater than 1. For the second, coprimality gives the product of totients, and \(\varphi(a)\le a-1\) with equality just for primes \(a>1\). Also \(\Omega(m^2-1)=\Omega(m-1)+\Omega(m+1)\), so the lift preserves the total prime-factor complexity additively under the product map while forgetting the position unless the center is retained.

For \(r=1,2,3,4\) the arithmetic-to-geometric center map gives:
- \(2\to4\): flanks \(1,3\) become \(3,5\); the unit at 1 contributed no prime.
- \(4\to16\): flanks \(3,5\) become \(15,17\); the lower flank records the successful twins as \(3\cdot5\).
- \(8\to64\): flanks \(7,9\) become \(63,65\); \(63=7\cdot9=3\cdot21\), and \(65=5\cdot13\). The first factorization remembers the rejected twin candidate; the second happens to display the \(7\to21\to63\) numerical thread (\(7\) and \(21\) are path-spectrum gaps, not requirements of this identity).
- \(16\to256\): flanks \(15,17\) become \(255,257\); \(255=3\cdot5\cdot17\).

The dyadic arithmetic centers are all off the multiple-of-six rail. The one forbidden flank alternates sides by the parity of \(r\): it is \(2^r-1\) for \(r\) even and \(2^r+1\) for \(r\) odd. The geometric centers have exponent \(2r\) and therefore always put the factor 3 on the lower flank. The sole true dyadic twin midpoint remains 4.

## The next factor-count class

For \(r\ge2\), exactly two prime factors in \(4^r-1\) occur only at \(r=2\). Exactly three occur precisely at \(r=4\), or when \(r\) is an odd prime for which both \(2^r-1\) and \((2^r+1)/3\) are prime. For odd composite \(r\), the lower Mersenne flank factors and the upper flank is a composite multiple of 3, so there are at least four factors. For odd prime \(r\) the upper flank is always a composite multiple of 3 and the claimed test is necessary and sufficient. For even \(r\ge4\) the lower flank factors. If the upper one is prime, \(r=2^s\), by factoring a sum of an odd power and 1 whenever \(r\) has an odd divisor greater than one. Then \(2^r-1\) has at least \(s\) factors from the \(s\) Fermat factors; \(s=2\) gives \(r=4\) and all \(s\ge3\) exceed the budget with the upper prime included. If the upper flank was composite, again the total is at least four. The prime conditions here are not asserted to hold infinitely often.

## Alphabet size, not a change of radix

The [radix dictionary](https://github.com/eliottcassidy2000/math/commit/56de710a8fca32b19108e17a441469c9b8005437) keeps binary tiles and changes the radix of their labels; that does not replace the 2 in the means. A different construction takes paired independent digits uniform on \(\{0,\ldots,q-1\}\) and reads their differences in a radix at least \(q\). The zero mark again requires all digit differences zero, and has mass \(q^{-r}\). Each phase factor is \(\lvert 1+z+\cdots+z^{q-1}\rvert^2/q^2\) on the unit circle, at the relevant positional argument. Its circle geometric mean is \(q^{-2}\): the numerator is monic with roots on the unit circle, whose logarithmic circle means vanish. Thus the reciprocal means are \(q^r\) and \(q^{2r}\), and the same square-lift factorization operates for every alphabet. It does not turn a \(q>2\) ensemble into an ordinary tournament.
