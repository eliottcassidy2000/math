# The first prime beyond an even edge norm is a Wieferich test

For any odd prime $p=2n+1$, the neighboring even-rail norm satisfies the exact congruence
\[
 N_n\equiv(-1)^{n+1}q_p(2)\pmod p,\qquad
 q_p(2)=\frac{2^{p-1}-1}{p}\pmod p.
\]
Thus the first possible odd prime just beyond the factorial exclusion window divides the norm **if and only if it is base-2 Wieferich** (that is, $2^{p-1}\equiv1\bmod p^2$). The even edge norm is not merely a root-count test mod $p$; at this address it reads a carry mod $p^2$.

## Proof by the missing endpoint of the arcsine sum

Let $n=(p-1)/2$. The norm is
\[
 N_n=(p-2)!\sum_{j=0}^{n-1}
       \frac{\binom{2j}j}{4^j(2j+1)}.
\]
Wilson gives $(p-2)!\equiv1$. Using $\binom{2j}j/4^j=(-1)^j\binom{-1/2}{j}\equiv(-1)^j\binom n j$ and reversing $k=n-j$,
\[
 N_n\equiv\frac{(-1)^{n+1}}2\sum_{k=1}^n\frac{(-1)^k}{k}\binom n k
       =\frac{(-1)^n}{2}H_n .
\]
The alternating binomial sum identity follows by integrating $((1-x)^n-1)/x$ termwise or writing its geometric-series form after the substitution $y=1-x$.

Finally the binomial expansion of $2^p$ gives
\[
 2q_p(2)\equiv\sum_{j=1}^{p-1}\frac{(-1)^{j-1}}j=-H_n\pmod p:
\]
the full harmonic sum vanishes and the even-index sum is $H_n/2$. Substitution proves the result.

## A Fermat-number consequence

If $p$ divides $F_j=2^{2^j}+1$, put $c=F_j/p$ and $t=(p-1)/2^{j+1}$, an integer because 2 has exact order $2^{j+1}$ mod $p$. Then
\[
 2^{2^{j+1}}=(pc-1)^2\equiv1-2pc\pmod{p^2},
 \qquad q_p(2)\equiv-2tc\pmod p.
\]
Since $t$ is a unit mod $p$, the neighboring even norm vanishes mod $p$ exactly when $p^2$ divides the Fermat number. In particular if $F_j$ itself is prime, its neighboring even norm is nonzero mod that prime. This is a square-multiplicity certificate for a specified Fermat divisor, not a restriction excluding further Fermat primes.

## One further carry: the exact modulus $p^2$ for the normalized norm

For $p\ge5$, the stronger congruence is
\[
 \frac{N_n}{(p-2)!}\equiv(-1)^{n+1}q_p(2)\pmod {p^2}.
\]
In particular $p^2\mid N_n$ exactly when $2^{p-1}\equiv1\bmod p^3$.

To verify it, expand $\binom{-1/2}{j}=\binom{n-p/2}{j}$ to first order as $\binom nj[1-(p/2)(H_n-H_{n-j})]$, and reverse $k=n-j$ as before. Also expand $(p-2k)^{-1}=-(2k)^{-1}-p/(4k^2)$. With $H_n^{(2)}=\sum_{k=1}^n k^{-2}$ this gives
\[
 \frac{N_n}{(p-2)!}\equiv\frac{(-1)^{n+1}}2
 \left[-H_n+\frac p4\bigl(H_n^2-3H_n^{(2)}\bigr)\right]\pmod{p^2}.
\]
For completeness, the binomial identities used are $\sum(-1)^k\binom nk/k=-H_n$, $\sum(-1)^k\binom nk/k^2=-(H_n^2+H_n^{(2)})/2$, and $\sum(-1)^k\binom nk H_k/k=-H_n^{(2)}$, all summed from 1 to $n$. The latter two follow by taking consecutive differences in $n$; for the last one, the binomial sum against $H_k$ with no $1/k$ equals $-1/n$ by the integral representation of $H_k$. Now $H_n^{(2)}\equiv0\bmod p$ by pairing the two halves of the full reciprocal-square sum, and [Lehmer's half-harmonic congruence](https://doi.org/10.2307/1968791) gives $H_n\equiv-2q_p(2)+p q_p(2)^2\bmod p^2$. The square correction cancels the quadratic term exactly. The factorial in the denominator is a $p$-adic unit, so the stated divisibility equivalence follows.
