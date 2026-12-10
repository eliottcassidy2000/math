# The prime-gap sandwich reads the Pell step exactly
December 10, 2026. The [semiprime sandwich test](triangular_semiprime_square_multiplier_prime_gap_20261210.md) gives a unique potential centered input from the primes. The inverse direction gives an exact, sparse classification of **possible gaps**, with no primitive-divisor theorem needed.

Write \(S_0(Y)=0,\ S_1(Y)=1,\ S_{j+1}(Y)=2Y S_j(Y)-S_{j-1}(Y)\), where \(Y\ge3\) is odd. For an odd semiprime square-multiplier base \(Q=pP\), \(p<P\) prime, write their gap as \(P-p=2k\) and midpoint as \(M=(P+p)/2\). Then for one integer \(r\ge1\),
\[
 \boxed{k=S_r(Y),\qquad M=S_{r+1}(Y),\qquad 2r+1\ \text{is prime}.}
\]
Conversely any such \(Y,r\) for which \(S_{r+1}(Y)-S_r(Y)\) and \(S_{r+1}(Y)+S_r(Y)\) are primes gives the stated triangular pair, and it gives a hexagonal pair exactly for \(Y\equiv3\bmod4\).

## Why both halves of the gap have to use the same step

By the [Pell classification](planar_figurate_square_multiplier_pell_dictionary_20261210.md), \(Q=S_{2r+1}(Y)\) at the odd step \(2r+1\). Its coprime factors are \(S_{r+1}-S_r\) and \(S_{r+1}+S_r\), so a semiprime makes both factors prime. The midpoint and half-gap identities follow. If \(2r+1\) were composite, choose a proper divisor \(j>1\). Each of the two Lehmer factors at \(j\) divides the corresponding factor at \(2r+1\): write them as \((\eta^j\pm\eta^{-j})/(\eta\pm\eta^{-1})\), where \(\eta^2=Y+\sqrt{Y^2-1}\), and apply the same integer recurrence to the power \(\eta^j\) and the odd quotient \((2r+1)/j\). The quotient factors exceed one. That contradicts primality of both factors, so the step \(\ell=2r+1\) is prime.

In fact both \(p\) and \(P\) satisfy a splitting constraint:
\[
 p\equiv\left(\frac{Y^2-1}{p}\right)\pmod{2\ell},
 \qquad
 P\equiv\left(\frac{Y^2-1}{P}\right)\pmod{2\ell}.
\]
For either prime \(v\), note first that \(\ell<v\), since the smaller factor \(S_{r+1}-S_r\) starts at \(2Y-1\ge5\) for \(r=1\) and increases by more than two at each step. Neither prime divides \(Y^2-1\): evaluating the two factors at \(Y=1,-1\) gives, up to sign, \(1,\ell\). Hence a root \(\alpha\) of \(X^2-2YX+1\) modulo \(v\) is not \(\pm1\), and \(v\mid S_\ell\) implies \(\alpha^{2\ell}=1\). Its order is \(\ell\) or \(2\ell\); in the split case it divides \(v-1\), and otherwise it divides \(v+1\) by Frobenius conjugation. This gives the signed residues modulo \(2\ell\), since \(v\) is odd. If the signs at the two primes agree, \(\ell\mid k\); if they disagree, \(\ell\mid M\). For a nontwin gap the earlier \(M\mid k^2-1\) then gives \(\ell\mid k(k^2-1)\).

## The small transitions and a sparse infinite complement

* \(r=1\) is exactly the twin-prime branch: \(k=1\), primes \(2Y-1,2Y+1\).
* \(r=2\) is exactly the next branch: \(k=2Y\equiv2\bmod4,\ k\ge6\); the primes have to be \(4Y^2-1-2Y\) and \(4Y^2-1+2Y\). At \(Y=3\) this is \(29,41\), and it is hexagonal. In this branch \(\ell=5\), and the two primes automatically have signed residues modulo 10 as above.
* All other branches have \(r\ge3\). There are only \(O(\sqrt K)\) candidate half-gaps \(k\le K\) from them, *even before* testing the two primes. Indeed \(S_r(Y)\ge(2Y-1)^{r-1}\) by its increasing recurrence, so \(r=O(\log K)\), and the number of possible odd \(Y\)'s is \(O(K^{1/(r-1)})\) at each \(r\). Sum the \(r=3\) term and then bound the remaining terms by \(O(K^{1/3}\log K)\). Each \(S_r(Y)\) is strictly increasing in \(Y\ge3\): its expression as \(\sum_{h=0}^{r-1}\alpha^{r-1-2h}\) pairs into increasing hyperbolic cosines. Thus an exact search for a specified nontwin gap only needs \(O(\log k)\) candidate steps and monotone inversion for their \(Y\)'s.

Consequently apart from twins and the one quadratic-prime branch \(k\equiv2\bmod4\), only a zero-density family of half-gaps can ever occur. No infinitude of prime pairs in either explicit branch is asserted.
