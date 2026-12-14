# All sufficiently fresh square terminals in the fixed Type II prefix are Lucas squares

Fix \(m\ge4\), \(Y\ge2\), \(D=mY-1\), and \(L=\operatorname{lcm}(mv-1:1\le v<Y)\). Use the fixed prefix \(p\equiv1\bmod mL\), as in the [composite terminal criterion](https://github.com/eliottcassidy2000/math/blob/9fde635800083cf2605ba4ca4e250ef3cd898e94/research/erdos_straus_composite_first_type_ii_prefix_compatibility_20261214.md). Suppose \(q>m\) is prime, \(q^2\Vert D\), and \(q^2\nmid L\). Then a first terminal hit is possible in this prefix **if and only if**
\[
 m=5,\quad D=q^2,\quad q=L_{2j}\text{ is prime},\quad q>5.
\]
Here \(L_i\) are Lucas numbers. In particular \(2j\) must be a power of two. The pair is forced, up to order, to be \((F_{2j-1},F_{2j+1})\). This is not just a full-factorization ansatz: Vieta descent forces both the full factorization and the smallest permitted sum. It classifies the fresh-square terminal lane, not every Type II row or the Erdős–Straus conjecture.

## Strip the prefix and descend

Write \(D=sq^2\). The least positive multiplier of \(q^2\) congruent to \(-1\bmod m\) must be \(s\), or the power would appear in an earlier row. Thus \(s<m\) and \(\gcd(s,m)=1\). The shared gcd with \(L\) is exactly \(sq\): a suitable positive multiple of \(s\) is at most \(ms<D\), as is a suitable multiple of \(q\) at most \(mq<D\). Hence the earlier rows see all of \(s\) and one power of \(q\), but not \(q^2\). This is the marked divisor step: knowing \(D\) as a square times a cofactor is not enough without retaining which power survives in the prefix.

The terminal test is therefore \(ac\mid Y,\ \gcd(a,c)=1,\ sq\mid a+c\). Put \(Y=rac\), \(a+c=ksq\) with \(k,r\ge1\). The equations imply
\[
 a^2+c^2-(mrs k^2-2)ac=-s k^2.
\]
Fix \(m,r,s,k\) and take a positive integer solution of this equation with the smallest possible maximum coordinate, ordered \(a\le c\). We may descend in the unconstrained positive solution set: no need to preserve the prime \(q\) or the original prefix while deriving the contradiction. Let \(T=mrs k^2-2\). The other root \(c'=Ta-c\) is a positive integer since \(cc'=a^2+s k^2\). Minimality implies \(c'\ge a\). As also \(c\ge a\), both roots are at most \(a+s k^2/a\). Thus
\[
 (mrs k^2-4)a^2\le 2s k^2,\qquad mr\le 2+\frac4{s k^2}.
\]
If \(s k^2\ge3\), this contradicts \(m\ge4\). If \(s k^2=2\), then \(s=2,k=1,m=4,r=1\), but \(2q^2\not\equiv-1\bmod4\). Therefore \(s=k=1\), \(r=1\), and \(m\le6\). The congruence \(q^2\equiv-1\bmod m\) rules out 4 and 6, leaving only \(m=5\).

## Identify and recover all surviving marks

For \(m=5\) the equation is \(a^2+c^2-3ac=-1\). Order \(a\le c\). If \(a\ge2\), the same bound shows \(3a-c<a\) (otherwise \(a^2\le2\)), and positivity of the jump follows from \(cc'=a^2+1\). At \(a=1\) the ordered solutions are \((1,1)\) and \((1,2)\), joined by a jump. Undoing the jumps gives exactly \((F_{2j-1},F_{2j+1})\), \(j\ge1\), since two Fibonacci steps on the odd subsequence take \(c\) to \(3c-a\). The Lucas identity \(F_{n-1}+F_{n+1}=L_n\) gives \(q=L_{2j}\).

If \(2j=2^t u\) with \(u>1\) odd, \(L_{2^t}\) divides \(L_{2j}\) properly. Indeed \(L_d=\varphi^d+\psi^d\), \(d=2^t\) even, and \(X+Y\) divides \(X^u+Y^u\) for odd \(u\); the quotient at the conjugate pair is a rational algebraic integer. Properness follows from monotonicity of Lucas numbers at these indices. Conversely if \(q=L_{2j}>5\) is prime, the Fibonacci pair is coprime (the odd subsequence jumps preserve gcd), has \(a+c=q\), and obeys \(5ac-1=q^2\). In particular \(q^2\equiv-1\bmod5\) and this is the first multiple of \(q^2\) in that residue class. The terminal test is met. The CRT and Dirichlet step of the cited criterion then provides infinitely many positive primes for this *fixed row*. The argument does not establish infinitely many such rows, which would require infinitely many primes in the indicated Lucas subsequence.

Small independent check: testing the exact terminal condition on 9,019 prime \(q<200{,}000\) with \(q>5\), \(q\equiv2,3\bmod5\) found exactly \((q,Y,a,c)=(7,10,2,5),(47,442,13,34),(2207,974170,610,1597)\). The [explicit first-hit witness at \(q=7\)](https://github.com/eliottcassidy2000/math/blob/dec91911977d43dc506cf1b662a5345b02e6a0c0/research/erdos_straus_fresh_even_powers_quadratic_character_20261214.md) belongs to this list. The descent, not the finite check, rules out every other cofactor and every proper factorization for prime \(q>m\).
