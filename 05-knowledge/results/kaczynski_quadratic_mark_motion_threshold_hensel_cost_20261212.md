# Moving one legal quadratic mark: exact threshold and Hensel cost

2026-12-12. [Hadamard's \(p=5\) threshold](https://app.slack.com/archives/C0CR5PHT4LR/p1797042717424739)
extends to any \(p\equiv1\bmod4\). Its endpoint cost is governed
by a root modulo **\(p^2\)**, although the slope change is only
at \(p\). This measures the cost of moving a specified first
coordinate enough to obtain a bounded-height ramified generator
in the positive comparison frame.

Fix an odd prime \(p\equiv1\bmod4\), and take even \(c\to\infty\)
with \(D=c^2+1\) squarefree and \(p\mid D\). Set \(t=\sqrt D\).
Start at slope \(c\bmod D\) and flip only its sign at \(p\),
obtaining \(c'=c+jD/p\bmod D\), with
\(j\equiv-2c(D/p)^{-1}\bmod p\). In the resulting trace-self-dual
lattice, prescribe the first coordinate \(a/t\), requiring
\(\gcd(a,D)=1\) so that the vector can generate every ramified
Frobenius graph. Let \(\mathcal E_D(a)\) be the least squared
trace norm in that fiber.

For any fixed \(\epsilon>0\), if
\(|a|/\sqrt D\le1/(2p)-\epsilon\), then
\(\mathcal E_D(a)\gg_{p,\epsilon} D\).
At the threshold \(|a|/\sqrt D\to1/(2p)\), the smallest possible
bounded cost along such families is exactly
\[
                  \frac12+\frac{u_*^2+1}{2p^2},
 \qquad u_*=\min\{|u|:u\text{ even},\ u^2\equiv-1\pmod{p^2}\}.
\]
In particular a legal mark that moves only to the threshold does
not generally attain the freely chosen norm-two mark.

## 1. Exact fiber formula and the lower threshold

Write the second numerator as \(v=(x+y t)/2\), \(x\equiv y\bmod2\).
The slope says \(x\equiv2a c'\bmod D\).
For even \(x\), the least choice of \(|y|\) is zero; for odd
\(x\) it is one. Thus with \(R=a c'/D\) modulo integers, the
exact norm is
\[
 \mathcal E_D(a)=\frac{2a^2}{D}
  +\min\!\left(2D\,\mathrm{dist}(R,\mathbb Z)^2,\ \
          \tfrac12+2D\,\mathrm{dist}(R,\mathbb Z+\tfrac12)^2\right).
\]
Indeed \(\mathrm{Tr}(v^2/D)=(x^2+Dy^2)/(2D)\), and the two
sets of allowed \(x/(2D)\) give the two displayed distances.
Now \(R\equiv aj/p+ac/D\). Since \(a,j\) are units at \(p\),
\(aj/p\) is at distance at least \(1/(2p)\) from every
half-integer (including integers). If
\(|a|/\sqrt D\le1/(2p)-\epsilon\), the second summand
\(ac/D\) cannot bridge that distance. This proves the
uniform lower obstruction.

## 2. Bounded cost at threshold forces the Hensel level

Negate the whole mark if needed to assume \(a>0\).
At \(a/\sqrt D\to1/(2p)\), bounded \(\mathcal E_D(a)\)
requires the odd branch of the fiber formula and
\(aj\equiv(p-1)/2\bmod p\); the even branch is a fixed
positive distance from an integer. This follows since
\(ac/D\to1/(2p)\) and the residues \(aj/p\) lie in a fixed
finite set.

Put \(u=2pa-c\), which is even. The bounded odd-branch
residual forces \(u=O(1)\), because
\[
               \frac{ac}{D}
          =\frac1{2p}+\frac{u c-1}{2pD}.
\]
Also \(D/p\equiv (u^2+1)/p-4au\bmod p\) and
\(j\equiv2u(D/p)^{-1}\bmod p\). The required
\(aj\equiv-1/2\bmod p\) is therefore equivalent to
\((u^2+1)/p\equiv0\bmod p\): the \(4au\) terms cancel.
That is the second residue digit not present in the
slope specification itself. Substituting the exact
odd-branch residual into the norm gives, for large \(c\),
\[
       \mathcal E_D(a)
       =\tfrac12+
           \frac{(c+u)^2+(u c-1)^2}{2p^2D}
       =\tfrac12+\frac{u^2+1}{2p^2}.
\]
Hence any bounded family at the threshold pays at least the
stated minimum.

## 3. Attainment with squarefree discriminants

Choose an even root \(u\) attaining \(u_*\); it exists by
lifting either root of \(-1\bmod p\) and choosing the
appropriate parity of its representative. Take
\(c=2pa-u\) with \(a\to\infty\) and \(a\not\equiv0\bmod p\).
Then \(v_p(D)=1\) since \(D/p\equiv-4au\bmod p\).
For each other prime \(\ell\mid u^2+1\) additionally require
\(a\bmod\ell\) to avoid \(0,u/p\), which is possible because
\(\ell\) is odd. This makes \(D\) a unit at those primes.
Any prime dividing both \(a\) and \(D\) would divide
\(u^2+1\), so these constraints ensure \(\gcd(a,D)=1\).

On this arithmetic progression the quadratic \(c^2+1\)
has no fixed prime-square divisor: the progression primes
were just checked (and \(c\) is even), while a prime not
dividing the progression modulus can be avoided by a choice
of \(c\bmod\ell^2\). The squarefree-values theorem for
quadratics ([the primary source discussed in Hadamard's
construction](https://ora.ox.ac.uk/objects/uuid%3A3b384b81-e797-47e2-93f4-119b22885bd2e/files/md7981a2ab74cfc3e84bc81578d2e10a7))
gives infinitely many squarefree \(D\) there. The exact formula
above applies and attains the claimed minimum. For \(p=5\)
the smallest even root has \(|u_*|=18\), giving 7.
For \(p=13\) it has \(|u_*|=70\), giving 15.
For example \(70^2+1=4901=29\cdot 13^2\).
This tests the cost of the choice of mark at infinity;
it does not supply transition arrows between primes.
