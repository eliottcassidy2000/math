# The aliquot–binary triangle (20,41,42), and the \(F=U+S\) boundary

Call \(n\) a source if \(P=\sigma(n)-1\) is prime and
\(\operatorname{ord}_{P}(2)=n\). Call \(nP\) its landing. Then \(P>n\),
so \(P\) is coprime to \(n\), and \(\sigma(nP)=\sigma(n)^2\).
Conversely the square return with a coprime prime multiplier forces
\(P=\sigma(n)-1\), but does not force the order. These are two readers
of the same prime label, one multiplicative in the divisor factors and
one cyclic. The gap between their information is the useful part of
the abstract triangle.

## Complete two-prime source branch

For \(n=Aq,\ A=2^a,\ a\ge1,\ q\) odd prime, order requires
\(Aq\mid(2A-1)(q+1)-2\). Thus \(q\mid2A-3\). Setting
\(t=(2A-3)/q\) forces \(2A-1+t=0\bmod A\). Since \(0<t<A\),
\(t=1\). So every source on this branch must satisfy
\[
q=2^{a+1}-3,\quad n=2^a q,\quad P=2n+1=q^2+3q+1,\quad \sigma(n)=P+1.
\]
Both \(q\) and \(P\) must be prime. For \(a\ge2\), \(P=1\bmod 8\),
so [the supplementary law for 2](https://www.maths.dur.ac.uk/users/jack.g.shotton/Teaching/number-theory/notes.html)
and Euler's criterion give \(2^n=1\bmod P\).
The maximal proper divisors of \(n=2^a q\) are \(n/2\) and \(2^a\);
excluding them by modular exponentiation is necessary and sufficient.
The norm reading \(P=N_{\mathbb Q(\sqrt5)/\mathbb Q}(q+\varphi^2)\)
follows from trace 3 and norm 1 of \(\varphi^2\). Equivalently
\((2q+3)^2-4P=5\). Here the golden connection comes from the same
elimination, not by matching the digits afterward.

The replay checks all exponents through 18 with trial-division
primality certificates and gives (a,n,P,sigma(n)):
(2,20,41,42), (4,464,929,930), (8,130304,260609,260610).
For example, \(2^{10}=-1\bmod41\) and \(2^4\ne1\bmod41\),
so the first row really has order 20. Seeing 2,4,8 in this range
does not prove a power-of-two law. Mod 5 does explain two exclusions:
\(a=1\bmod4\) gives \(5\mid P\), and \(a=2\bmod4\) gives \(5\mid q\)
(the exception \(a=2\) has \(q=5\)).

## What the old divisor ledger remembers and forgets

Use the [old balance ledger](../collatz_mod6_20260917_divisor_balance_family.md):
\(F\) counts proper divisors other than 1, \(U\) counts their primes,
and \(S\) counts their squarefree elements (thus primes are counted in
both \(U\) and \(S\)). The balanced shapes are \(p,p^3,p^2qr\) with
three distinct primes in the last shape. In the mixed case \((F,U,S)\)
is \((10,3,7)\). In particular both \(220=2^2\cdot5\cdot11\) and
\(820=2^2\cdot5\cdot41\) read the same ledger. The clock does not:
\(\operatorname{ord}_{11}(2)=10\) while \(\operatorname{ord}_{41}(2)=20\).
The three dyadic examples above all land in the wider shape \(2^a qP\),
whose ledger is \((4a+2,3,7)\). Hence only the first balances.

In fact **820 is the unique balanced landing, and no source itself
balances**. Here are the all-order arguments.

A balanced landing must be mixed, with the new prime \(P\) one of the
two single-exponent factors because it is coprime to \(n\).
Thus its source must have shape \(p^2q\).
If \(p=2\), the dyadic classification above forces \(a=2,q=5\).
If \(p,q\) are odd, \(1<(\sigma(n)-2)/n<2\) by
\(\sigma(n)/n\le(1+1/3+1/9)(1+1/3)<2\).
If \(p\) is odd and \(q=2\), the only case that can reach 2 is \(p=3\);
at \(n=18\), \(\sigma(n)-2=37\) is not divisible by 18.

A prime source \(p\) is impossible since \(\sigma(p)-2=p-1\); a
\(p^3\) source is impossible since \(0<p^2+p-1<p^3\).
For a source of mixed shape \(p^2qr\) with all primes odd,
\(\sigma(n)/n\le (1+1/3+1/9)(1+1/5)(1+1/7)=208/105<2\):
on any given prime triple, the squared slot has largest effect on its
smallest prime. Also \(\sigma(n)-2>n\), so divisibility fails.
If \(p=2\), then \(4\mid\sigma(n)\), so \(4\nmid\sigma(n)-2\)
although \(4\mid n\). The same obstruction works whenever \(4\mid n\)
and two distinct odd primes have odd exponents.
The remaining source shape is \(n=2p^2r\) with odd primes \(p,r\).
Here \(1<(\sigma(n)-2)/n<3\), since even the crude bound using
both odd primes at least 3 gives \(26/9<3\). Integral ratio would have
to be 2, giving \(P=2n+1=5\bmod8\). Then \(2^n=-1\bmod P\)
by quadratic reciprocity whenever \(P\) is prime, so the order fails.
The arithmetic near miss in this last case is real: at \(n=650\),
\(\sigma(n)=1302\) and \(P=1301\) is prime.

Two recurring structures are therefore distinct. The clock/divisor
triangle has multiple examples (and an exact one-parameter candidate
family); its intersection with the balanced divisor shape is a
single, proved boundary point. No infinitude follows.
