# Equality at the Type II cubic cutoff is equivalent to a prime one above a square

The [cubic cutoff](https://github.com/eliottcassidy2000/math/blob/b2555d777f3429b445c774b3619e1b68ddc68f78/research/erdos_straus_fresh_power_cubic_cutoff_and_small_base_cubes_20261214.md) for a successful higher fresh power in the fixed \(+1\) Type II prefix is \(D\le(m-1)^3\). **Equality holds precisely when \(q=m-1=t^2+1\) is prime for a positive even \(t\)**. The primitive terminal pair is unique up to order: \((q-t,q+t)\). Thus infinitely many equalities are equivalent to infinitude of primes of the form \(t^2+1\), not just implied by it.

For equality the cutoff proof forces \(s=1,\ q=m-1,\ e=3\), since \(D\ge m^2\) and \(D\le q(m-1)^2/s\). Conversely when \(m=q+1\) and \(D=q^3\), the row is \(Y=q^2-q+1\), and the prefix overlap is exactly \(q\): the least admissible multiplier of \(q^2\) is \(q\) itself. Since \(m\ge4\), a candidate prime \(q=m-1\) is odd and at least 3; the argument below also covers the small case \(q=3\).

## The inhomogeneous Vieta jump forces the pair

Write \(a+c=kq\), \(Y=rac\). Then
\[
 a^2+c^2-(rk^2-2)ac-k(a+c)+k^2=0.
\]
Fix \(k,r\) and descend among positive integer solutions of this equation. At a smallest ordered pair \(a\le c\) (minimizing its larger coordinate), the other root is a positive integer because \(cc'=a^2-ka+k^2>0\). Minimality implies \(c'\ge a\), and both \(c,c'\) are at most \((a^2-ka+k^2)/a\). Their sum is \((rk^2-2)a+k\). Hence
\[
 (r-4/k^2)a^2+3a/k\le2.
\]
If \(k=1\), the original pair gives \(r\ge 4(q^2-q+1)/q^2\) by the product bound. For \(q\ge5\) this is greater than 3, so \(r\ge4\), contradicting the inequality. For \(q=3\) directly \(Y=7\), whose possible primitive pairs are \((1,1),(1,7)\), neither summing to a multiple of 3. If \(k\ge2\) and \(r\ge2\), the left side is at least \(2-4/k^2+3/k>2\). Thus \(r=1\).

If \(k\ge3\) the same inequality forces \(a=1\): at \(a=2\) the left side exceeds 2 and is increasing thereafter. But the quadratic in \(c\) at \(a=1\) is
\[
 c^2-(k^2+k-2)c+(k^2-k+1).
\]
It is positive at 0 and negative at 1, so one root lies strictly between 0 and 1. Both roots would have to be integers. Hence \(k=2\). The original pair now has sum \(2q\) and product \(q^2-q+1\), giving \(a,c=q\pm\sqrt{q-1}\). Conversely for prime \(q=t^2+1\) the pair \(q\pm t\) is positive and coprime (it is odd and its gcd divides \(2t\) and \(2q\)); it meets the terminal test.

## Two terminal extensions, with a shifted reflection

The two ordered pairs give exactly two classes for the input prime \(p\) modulo \(q^3\):
\[
 p\equiv 1-2q(1+q)a
 \quad\text{or}\quad
 p\equiv 1-2q(1+q)c \pmod{q^3}.
\]
For example, \(-a/c=1-(a+c)/c\), and \(1/c\equiv a(1+q)\bmod q^2\) follows from \(ac=q^2-q+1\). The two classes differ already modulo \(q^2\) since \(q\nmid a-c\). They are multiplicative inverses and are reflected about \(1-2q^2\) modulo \(q^3\), not about \(1\) as on the [Lucas square lane](https://github.com/eliottcassidy2000/math/blob/a3c903a515c447b238c140a4cad0dea025517db7/research/erdos_straus_lucas_square_successive_prefix_incompatibility_20261214.md). Each is a reduced lift of the prefix, which already fixes \(p\equiv1\bmod q\). By the prime number theorem for fixed arithmetic progressions, the union has relative density \(2/q^2\) among the primes obeying \(p\equiv1\bmod mL\).

This identifies exactly which numerators meet the cutoff and which divisors and congruences do the work. It does not prove infinitely many primes one above a square or the unrestricted Erdős–Straus conjecture.
