# Uniform short-marker sieve with a growing discard budget

Combine the [joint growing-discard count](https://github.com/eliottcassidy2000/math/blob/0456fc3f07eb9f54d67651449e4ac5aff270b735/research/erdos935-growing-discard-marked-determinant-count.md) with the [fixed-budget coefficient-pair sieve](https://github.com/eliottcassidy2000/math/blob/d2ac0a842397f6c4e337344f3f0190b6b45f803f/research/erdos935-threshold12-two-short-coefficient-sieve.md). For the marked fourth-power anchor and \(v=13\) or \(17\), let \(H\) bound the predecessor discard, with \(2\le H\le X^{1/100}\). Put
\[
 B(X,H)=\log(2H)\left(\frac{\log\log(9H)}{\log X}\right)^{3/2}.
\]
Then the number of starts through \(X\) is
\[
 \ll X^{1/[2(12+v)]}H^{1-1/v}
       B(X,H)^{(v-12)/(v+12)} .
\]
For fixed \(H\) this recovers the coefficient-sieve logarithm. For growing \(H\) it retains a gain on top of charging the two discarded factors by their *product*. No discard bound on the other neighbor is needed, and the preprint-based spectral height inequality is not used.

## Uniform rectangle

In a root shell \(W\asymp Y\), write \(W-1=c_- a^v u^{12}\), \(W+1=c_+ b^v w^{12}\), with \(c_\pm=d_\pm 2^{j_\pm}\), \(0\le j_\pm<12\), odd discarded factors \(d_-d_+\le H\), and \(a,b\) odd squarefree. Fix a coefficient cutoff \(T\); the small pair box is a rectangle with sides \(M=(T/c_-)^{1/v}\) and \(N=(T/c_+)^{1/v}\). The determinant lemma gives at most one root in this shell per such ordered pair of coefficients.

The local obstruction on \(a,b\) at \(p\nmid6c_-c_+\) has
\[
 \rho(p)=2(p-1)(1-1/\gcd(12,p-1))+1
\]
forbidden cells modulo \(p\). It is uniform in the two coefficients: exactly the same coset-size argument works, although the coset itself changes. Put \(Q=\min(M,N)\) and sieve to \(z=Q^{1/100}\) with weights of length \(R=Q^{1/10}\), as in the fixed-budget proof. For modulus \(m\), the rectangle error is \(O(\rho(m)((M+N)/m+1))\). Using \(|\lambda_d|\le1\), \(\rho(m)\le m^2\), and \([d,e]\le R^2\), the total error is
\[
 O\big((M+N)R^4+R^6\big)=O(MN\,Q^{-3/5}),
\]
since \(MN\ge Q^2\). Thus even highly unequal side lengths are harmless if the shorter side has positive power size.

Removing the primes dividing \(\Delta=6c_-c_+\) costs only \(O((\log\log(9H))^{3/2})\) in the Euler product. Indeed \(\Delta\ll H\). For primes up to \(\log(3\Delta)\) use the full dimension-\(3/2\) product ([Mertens in progressions](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf)); the remaining prime divisors of \(\Delta\) have bounded total reciprocals, by counting them with \(\log\Delta\). As before, truncating the Selberg normalizer retains a fixed fraction of the full \(h\)-weight by the expected log divisor bound; removing primes can only lower that expectation. The uniform small-box count for fixed \(c_-,c_+\) is consequently
\[
 \ll MN\left(\frac{\log\log(9H)}{\log Q}\right)^{3/2}.
\]

## Sum and balance

First restrict to \(Y\ge X^{1/8}\), so \(H\le Y^{2/25}\). The choice of \(T\) below has \(T=Y^{v/(12+v)}\) up to powers of \(\log X\), so \(Q\) has positive power size in \(Y\) and \(\log Q\asymp\log X\). Sum the small-box estimate over \(d_-d_+\le H\) and the bounded 2-primary exponents. This costs
\[
 H^{1-1/v}\log(2H)\,T^{2/v}
      \left(\frac{\log\log(9H)}{\log X}\right)^{3/2}.
\]
For either large coefficient, the [one-marker tail](https://github.com/eliottcassidy2000/math/blob/0456fc3f07eb9f54d67651449e4ac5aff270b735/research/erdos935-growing-discard-marked-determinant-count.md) costs \(H^{1-1/v}Y^{1/12}T^{1/v-1/12}\); importantly it does not pay the other discarded cofactor. Balance the terms with
\[
 T=Y^{v/(12+v)}B(X,H)^{-12v/(12+v)}.
\]
Summing the large shells gives the claimed bound. The smaller shells together contribute at most \(O(X^{1/[4(12+v)]}H^{1-1/v}\log(2H))\) by the growing-discard count without a sieve, which is smaller by a power of \(X\). This proves the stated uniform range.
