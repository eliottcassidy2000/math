# Eighth-power residues of every divisor of the preceding Fermat product

**PROVED.** Let \(F_j=2^{2^j}+1\), \(n\ge3\), and set
\[
 P=F_n,\quad B=F_{n-2}-1,\quad A=B^2,\quad E=(P-1)/8,
 \qquad \epsilon=\begin{cases}-1& n=3,\\1& n\ge4.\end{cases}
\]
Thus \(P=A^2+1=1+ B^4\), and \(P-2=\prod_{m<n}F_m\).
For **every** positive divisor \(d\mid (P-2)/15\), put
\[
 a=\gcd(d,F_{n-1}),\qquad
 s(d)=(-1)^{(d-1)/16+(a-1)/2^{n+1}} .
\]
If \(P\) is prime, one has simultaneously, modulo \(P\),
\[
 \boxed{\left(d^E,(3d)^E,(5d)^E,(15d)^E\right)
       =s(d)\left(1,B^3,\epsilon B,-\epsilon\right).}            \tag{1}
\]
These four columns cover all divisors of \(P-2\) since the Fermat
numbers are pairwise coprime. Squaring gives the quartic values
\((1,-A,A,1)\) at exponent \((P-1)/4\).

Either the \(3d\) or the \(5d\) entry of (1), even singly, is an **iff**
test for primality. Its fourth power gives a base \(u\) with
\(u^{(P-1)/2}\equiv-1\pmod P\). Modulo any prime dividing \(P\)
the order of \(u\) is then \(P-1\), a power of two. Such a prime
must be at least \(P\). This is the sufficiency direction of
[Pépin's test](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/fermat-numbers-and-factors.pdf).

In fact **every entry with target other than 1 is an iff test**.
For target \(-1\), modulo every prime divisor of \(P\) the order
must equal \(2E=(P-1)/4\). This would put every prime divisor
strictly above \(\sqrt P\), which excludes composite \(P\).

In particular, for \(n\ge4\) primality is equivalent to
\(15^E=-1\pmod P\) and separately to \(17^E=-1\pmod P\).
Any such prime must satisfy
\[
          17^E=-1,\qquad F_m^E=1\quad(3\le m\le n-2)
          \pmod P.                                             \tag{2}
\]
The adjacent term \(F_{n-1}^E=1\) is blind to compositeness.
Indeed \((1+A)^2\equiv 2A\) and \(2^{2^{n+1}}\equiv1\pmod P\),
while \(2^{n+1}\mid E/2\) for \(n\ge3\).
At \(n=3\), 17 itself is the adjacent term.

The general study of octic residues via the representations
\(P=X^2+Y^2=C^2+2D^2\) is classical. See
[Evans, *Residuacity of Primes*, Theorem 5.1](https://mathweb.ucsd.edu/~revans/Residuacity.pdf).
Here both representations are explicit and the calculation gives the
oriented eighth roots for the entire preceding product. No priority
claim is made. These congruences give no bound on the number of Fermat
primes. The two fewer squarings relative to Pépin at base 3 are a
constant saving only.

## Two Jacobi sums with their signs

Assume \(P\) prime. Put \(\zeta=\exp(2\pi i/8)\),
\(i=\zeta^2\), and \(\delta=\zeta+\zeta^3\), so \(\delta^2=-2\).
Define the order-eight character \(\chi\) on the field of \(P\) elements
by requiring that its value at \(x\) reduce to \(x^E\) under
\(\zeta\mapsto B\), taking character values zero at zero.
This is well defined since \(B\) has order eight modulo \(P\).
Put \(\phi=\chi^4\), the quadratic character.
All these characters take value 1 at \(-1\) and \(\chi(4)=1\),
since \(2^{n+1}\mid 2E\).

Write \(J(\lambda,\mu)=\sum_t\lambda(t)\mu(1-t)\).
For \(\psi=\chi,\chi^2\) we have
\[
 J(\psi,\psi)=J(\psi,\phi).
\]
Indeed \(4t(1-t)=z\) has \(1+\phi(1-z)\) preimages, and
\(\sum_z\psi(z)=0\). The substitution \(t\mapsto t/(t-1)\) also
gives \(J(\chi,\phi)=J(\chi,\chi^3)\). Thus
\(J_8=J(\chi,\chi)\) is fixed by \(\zeta\mapsto\zeta^3\)
by symmetry of the last sum. Expanding in the basis
\(1,\zeta,\zeta^2,\zeta^3\) gives \(J_8\in\mathbb Z[\delta]\).
Likewise \(J_4=J(\chi^2,\chi^2)\in\mathbb Z[i]\).

For use here and below work in
\[
 R=\mathbb Z[\zeta][X]/(1+X+\cdots+X^{P-1}),\qquad
 g(\lambda)=\sum_t\lambda(t)X^t .
\]
For nontrivial powers of \(\chi\),
\(g(\lambda)g(\bar\lambda)=\lambda(-1)P\) and
\(g(\lambda)g(\mu)=J(\lambda,\mu)g(\lambda\mu)\) if
\(\lambda\mu\ne1\). To see this, group the terms by the sum
of the two exponents modulo \(P\), dividing both exponents by
that sum when it is nonzero. For inverse characters the coefficient
at zero is \((P-1)\lambda(-1)\) and at every other exponent
\(-\lambda(-1)\), by summing \(\lambda(t/(1-t))\).
Consequently \(J_j\overline{J_j}=P\) for \(j=4,8\).

Both sums map to zero under \(\zeta\mapsto B\) in the field,
since the resulting polynomial sums are over positive powers of
degree at most \(4E<P-1\). Their real parts are \(-1\bmod4\).
Indeed in \(J(\psi,\phi)\) consider just the terms with
\(\psi(t)=\pm1\). For order eight the other terms have zero total
real contribution since the real part is an integer and their real
parts are multiples of \(\sqrt2/2\) or zero. The two classes
have equal size, and \(t=1\) removes one positive term.
Changes from \(\phi(1-t)=-1\) occur in pairs under inversion,
because \(\phi(t)=1\) in these classes and
\(\phi(2)=1\) at the other fixed point \(-1\).

These properties determine the sums exactly,
\[
                   J_4=-1-Ai,\qquad J_8=A-1-B\delta.           \tag{3}
\]
The displayed candidates have the required norms, signs of the
real parts modulo 4, and reductions, using
\(B\delta\mapsto A(1+A)=A-1\) modulo \(P\).
For uniqueness, if two coefficient vectors \((u,v)\) of norm
\(u^2+kv^2=P\), \(k=1,2\), map to zero, their determinant is
divisible by \(P\) and has absolute value at most \(P/\sqrt{k}\).
At \(k=1\) equality would give a perpendicular vector with even real
part. Thus they agree up to sign and the real part fixes the sign.

## Reading the preceding divisors

Set \(g=g(\chi)\), \(h=g(\phi)\). The identities above give
\[
                 g^4=J_8^2J_4 h,\qquad g^8=PJ_4^2J_8^4 .
\]
For every odd prime \(q\mid P-2\), in \(R/qR\) one has
\[
                  g^q=\chi(q)^{-q}g(\chi^q)                    \tag{4}
\]
by Frobenius and relabeling exponents. All sums canceled below
are units since their products with their conjugate-character
partners are \(P\). The coefficients \(\mathbb Z[\zeta]/(q)\)
inject into this quotient since
the defining polynomial is monic. Distinct eighth roots remain
distinct even after reduction to a field above \(q\) since
\(\zeta^4=-1\) in odd characteristic.

For \(q=3\) multiply (4) by \(g\) and use
\(g\,g(\chi^3)=J_8 h\). This gives
\(\chi(3)^{-3}=J_8J_4=\delta(1+i)=2\zeta^3=\zeta^7\)
modulo 3, since \(A,B\equiv1\). Thus \(\chi(3)=\zeta^3\).
For \(q=5\), use \(g h=J_8g(\chi^5)\) to get
\(\chi(5)^{-5}=J_8^3J_4=-4\epsilon\zeta^3=\epsilon\zeta^3\)
modulo 5, since \(A\equiv1, B\equiv\epsilon\). Hence
\(\chi(5)=\epsilon\zeta\).

Every other \(q\) divides some \(F_m\), \(2\le m<n\).
The order of 2 modulo \(q\) is \(2^{m+1}\), so \(q\equiv1\pmod8\).
As 2 is therefore a square, \(2^{m+2}\mid q-1\). In particular
\(q\equiv1\pmod{16}\) and (4) gives
\[
               \chi(q)^{-1}=(PJ_4^2J_8^4)^{(q-1)/8}\pmod q .
\]

* If \(m\le n-2\), then \(A\equiv1\pmod q\), so the base on
  the right is \(16i\). Since \(16^{(q-1)/8}=1\) modulo \(q\),
  this gives \(\chi(q)=(-1)^{(q-1)/16}\).
* If \(m=n-1\), then \(A\equiv-1\pmod q\). In a field above \(q\)
  the base is \(-4iJ_8^4\) and \(J_8=-2\pm\sqrt2\).
  Both values are squares in \(\mathbb F_q\). Indeed for a primitive
  sixteenth root \(r\) the squares \((r+r^{-1})^2\) and
  \((r^3+r^{-3})^2\) give \(2\pm\sqrt2\), and \(-1\) is a
  square. Thus \(J_8^{(q-1)/2}=1\). Using the order of 2 yields
  \[
   \chi(q)=(-1)^{(q-1)/16}2^{(q-1)/4}
      =(-1)^{(q-1)/16+(q-1)/2^{n+1}}\pmod q.
  \]

Multiplying over prime factors with multiplicity gives
\(\chi(d)=s(d)\), since \((xy-1)/M\) is the sum of
\((x-1)/M,(y-1)/M\) modulo two when \(M\) is even and
\(x,y\equiv1\pmod M\). Reducing the character values under
\(\zeta\mapsto B\) proves (1).

## Checks and limits

**FINITE-EXACT.** The checker computes both Jacobi sums directly
and tests every divisor of \(P-2\) at \(n=3,4\). The sign at 5
really changes, as \(5^{32}=253\pmod{257}\). At \(n=2\)
the proposed base-3 value would be 8 while \(3^2=9\pmod{17}\).
For \(5\le n\le12\), bases 3, 5, 15, 17 and every individual
\(F_m\) with \(3\le m\le n-2\) fail their respective predictions.
For instance \(17^{(F_5-1)/8}=3423775113\pmod{F_5}\).
The adjacent term passes every time. No extrapolation beyond
the checked range follows.

Run the [checker](../04-computation/experiments/fermat_octic_residues.py) with Python 3.10 or later.

    python3 -B 04-computation/experiments/fermat_octic_residues.py
    python3 -OB 04-computation/experiments/fermat_octic_residues.py

Both modes give the same standard output, with SHA-256
`fb2dd4e3867d18cccf32ad97847da61f6777b270e1cf631a17d6cdcbb9629330`.

    n 3 all divisors 8 Jacobi sums verified
    n 4 all divisors 16 Jacobi sums verified
    n = 5 through 12 fail 3, 5, 15, 17 and all middle terms
    the adjacent term always passes
