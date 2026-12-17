# Exact odd-prime valuations of the two-strip ladder side

The [two-strip asymptotic](https://github.com/eliottcassidy2000/abstract-structures/blob/8cc16264a137656ece951dd7014abddccef9d025/concepts/guarded-computation/mondrian-two-strip-primitive-side-prime-number-asymptotic.md) forces the large odd primes and bounds their powers. Here is the exact odd-prime exponent, including when a prime square cancels. This sizes the specified ladder, not all tilings.

Let \(k_0\) be the seed count, \(k\ge k_0+2\) on its parity ladder, and \(D_k\) the primitive side. Fix an odd prime \(p>k_0+2\) not dividing the seed's primitive side. Let \(e\) and \(o\) be the even and odd members of \(\{k-1,k\}\), and define
\[
 S_p(n)=\sum_{r\ge1}\bigl(\lfloor n/p^r\rfloor\bmod 2\bigr),\qquad
 R_p(e)=\#\{r\ge1:p^r\le e\}.
\]
Then
\[
 \boxed{v_p(D_k)=\max\{R_p(e)-S_p(e),\,S_p(o)\}.}
\]
For example at \(k=3200,p=47\), both readings \(S_p(3200),S_p(3199)\) are one and \(R_p(3200)=2\). Thus **47 divides the primitive side but \(47^2\) does not**, even though \(47^2\le3200\).

## Signed suffixes

In the two-strip recurrence the bottom strip born at \(j\) has final height
\[
 \frac{\prod_{i=j+1,j+3,\ldots,k-1}i}
 {\prod_{i=j,j+2,\ldots,k}i}.
\]
The right strip born at \(j\) has final width
\[
 \frac{\prod_{i=j,j+2,\ldots,k-2}i}
 {\prod_{i=j-1,j+1,\ldots,k-1}i}.
\]
The other side of either strip has denominator dividing that of its partner in the other strip: the bottom width is \(j-1\) times the right width, and the right height is \(j-1\) times the bottom height. We need only these two signed suffixes and the inherited seed.

For an odd prime, the alternating valuation prefix is exactly
\[
 \sum_{i=1}^{n}(-1)^i v_p(i)=-S_p(n).
\]
Indeed among multiples of \(p^r\) the alternating signs start negative and alternate, so their sum is minus the parity of their count. A signed suffix \([s,t]\) with \(s,t\) the same parity and denominator at \(s,s+2,\ldots,t\) consequently has signed denominator exponent \(S_p(s-1)-S_p(t)\) when \(t\) is even and \(S_p(t)-S_p(s-1)\) when \(t\) is odd. The actual reduced denominator takes the positive part.

For \(t=e\), the maximum of \(S_p(s-1)\) is \(R_p(e)\) if \(p\le e\): take the odd \(s-1=p^{R_p(e)}<e\). This predecessor is already beyond the seed where the relevant birth is available. No predecessor can have more than \(R_p(e)\) nonzero terms. If \(e<p\) all readings vanish. For \(t=o\), the minimum of \(S_p(s-1)\) is zero: use the first birth on the relevant axis, whose predecessor is an even member of \(\{k_0,k_0+1\}\), below \(p\). Inherited seed sides correspond to the same alternating suffix signs with an earlier lower cutoff below \(p\), so cannot raise either maximum. An inherited numerator cannot raise a denominator valuation. Taking the lcm over side denominators proves the formula.

When \(p>\sqrt k\), these values recover the exact exponent one for \(p\le k\). More generally all higher-power cancellations in the nonseed odd primes are decided by the parities of the base-\(p\) quotient digits at the two final stages. In particular if \(p^r<k\) and \(p\nmid k(k-1)\), the two readings coincide and the exponent is between \(\lceil R_p(e)/2\rceil\) and \(R_p(e)\), with the minimum attained at a reading nearest half. This explains why a last-multiple witness for primes should not simply be reused for their powers.
