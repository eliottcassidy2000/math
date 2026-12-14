# Small-base fresh powers: exact overlap and unbounded exponent families

The [large-base exclusion](https://github.com/eliottcassidy2000/math/blob/366457645e503a59fee2e687e96d24e26c2cec73/research/erdos_straus_full_cofactor_overlap_excludes_large_prime_cubes_20261214.md) rules out fresh exponent \(e\ge3\) for prime \(q>m\) in the fixed \(+1\) Type II prefix. For small bases there really is different behavior: one prime layer can already be shared with the prefix, yet arbitrarily high odd terminal exponents can still succeed as the numerator varies.

### Which layer actually occurred?

Suppose \(D=mY-1=sq^e\), the displayed prime power is exact and fresh, and \(q^e>m\). Then \(1\le s<m\) is the least positive multiplier for \(sq^e\equiv-1\bmod m\), and \(s\mid L\) for the prefix lcm \(L\), since \(Y>s\). Define
\[
 j_0=\min\{j\ge1:sq^j>m\}.
\]
Then \(j_0\le e\) and the exact overlap is
\[
                   \gcd(D,L)=s\,q^{e-j_0}.
\]
Indeed for \(0\le j<e\), the least positive multiplier of \(q^{e-j}\) yielding residue \(-1\bmod m\) is the least positive residue of \(sq^j\bmod m\). This produces an earlier row if and only if that multiplier is strictly smaller than \(sq^j\), i.e. if and only if \(sq^j>m\). Equality cannot occur because \(sq^j\) is a unit modulo \(m\). The largest earlier exponent is therefore \(e-j_0\), with exponent zero meaning that \(q\) did not appear in the prefix. Coprimality of \(s\) and \(q\) gives the formula.

In particular, the [complete Lucas-square descent](https://github.com/eliottcassidy2000/math/blob/8568168a06ab1c20cd2e3edf8fb7637ccd780aa2/research/erdos_straus_fresh_square_complete_lucas_descent_20261214.md) applies whenever the overlap is \(sq\), regardless of the inequality \(q>m\): after that overlap is known, its descent uses only the row equations. For example, under \(q^2>m\) it applies if \(sq>m\); if \(sq<m\), the \(q\)-layer is absent and the same Vieta restriction does not follow.

### Infinite families at fixed rows 4 and 6

For \(q=3\) or \(5\) and any odd \(e\ge3\), set
\[
       Y=q+1,\qquad m=(q^e+1)/(q+1),\qquad D=q^e.
\]
The numerator is integral since \(e\) is odd. Direct comparison gives \(q^{e-2}<m<q^{e-1}\) for these \(q,e\): for the lower inequality, \(q^e>q^{e-2}(q+1)\) when \(q\ge3\); for the upper, \(1<q^{e-1}\). Here \(s=1\), \(q^e\equiv-1\bmod m\), and the overlap formula gives \(g=q\). At \(q=3\), the coprime pair \((1,2)\) has product dividing \(Y=4\) and sum 3. At \(q=5\), \((2,3)\) has product \(Y=6\) and sum 5. The [exact terminal criterion](https://github.com/eliottcassidy2000/math/blob/9fde635800083cf2605ba4ca4e250ef3cd898e94/research/erdos_straus_composite_first_type_ii_prefix_compatibility_20261214.md) therefore gives infinitely many primes \(p\) for each such fixed numerator and row, with the full prefix excluded.

These families have unbounded fresh exponent while retaining a shared prime layer—unlike the easy row-2 family where nothing is shared. They vary the numerator and do not show an unbounded exponent for any one fixed numerator. They are not a statement about all Type II prefixes or the Erdős–Straus conjecture.
