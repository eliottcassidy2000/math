# Cullen–Woodall twins on the Pollock collision torus

**PROVED**: a single norm-one certificate for both candidate signs, exact
integer families of marked five-tetrahedron representations for both
signs, and a cyclotomic local obstruction. **FINITE-EXACT** controls in
the replay. No assertion of infinitely many primes of either sign, or
of an index where both signs are prime.

Inheritance: the [signed Collatz clock](../cullen_woodall_signed_collatz_clocks_20261127/README.md)
keeps the shared center and radius 1; the [split-complex trace ladder](../cullen_woodall_split_complex_trace_ladder_20261127/README.md)
tests the two signs at consecutive rungs with a variable discriminant.
The [factor-planting result](../cullen_woodall_prime_certificate_and_sieve_barrier_20261127/README.md)
shows why a certificate is not a prime generator. The
[quintic Pollock packet](../quintic_tate_fermat_pollock_packets_20261129/README.md)
gives one broken slot for every modulus but no exact height bound.
The results below connect the surviving structures, rather than
redoing the previous clock or sieve.

## 1. One fixed torus, one rung, two candidate primes

Write $X=n2^n=k2^e$ with $k$ odd; $C=X+1$ is Cullen and $W=X-1$
is Woodall. Take $n\ge2$. If both are prime, $3\mid n$:
otherwise one is divisible by 3 and both exceed 3.
Assume $3\mid n$ for the rest of this section.

The conic used to count tetrahedral-polynomial collisions is
$x^2+xy+y^2=1$, equivalently $(2x+y)^2+3y^2=4$. This is the
**norm-one torus of the quadratic algebra of discriminant class $-3$**.
Over a prime field $\mathbb F_p$ with $p\ne 2,3$, it has order $p-1$
when $p\equiv1\bmod3$ and $p+1$ when $p\equiv-1\bmod3$.
Indeed the algebra splits precisely when there are nontrivial cubic
roots of unity in the field, using the polynomial $u^2+u+1$.
Thus **if $C,W$ are prime, both tori have exactly order $X$**:
the Cullen side is split and the Woodall side is nonsplit.

Use $D^2=-3$, $M=CW$, and the norm-one parameter
$$
z(t)=\frac{1+tD}{1-tD}
=\frac{1-3t^2+2tD}{1+3t^2}.
$$
Only accept parameters for which the denominator is a unit mod $M$.
Then both $C$ and $W$ are prime **if and only if** some $t\bmod M$
satisfies $z(t)^{X/2}=-1$ in the rank-two algebra mod $M$.
The exponent and the quadratic algebra are the same on both channels.

For soundness, reduce at any prime divisor $q$ of $M$. It is neither
2 nor 3. The condition forces exact 2-part $2^e$ in the order of
$z(t)$: $z(t)^{k2^{e-1}}=-1$ and $z(t)^{k2^e}=1$.
Whether the local algebra splits or not, $q\ge2^e-1$.
This exceeds $\sqrt C$: the squared difference is
$2^e(2^e-2-k)>0$, using $n\ge3$ and $k\le n<2^n-2$.
So each of $C,W$ has no prime divisor at most its square root.
The same implication is valid one candidate at a time.

For completeness, over either prime field the parameterization
covers the norm-one group except $-1$. Its inverse is
$t=y/(1+x)$ on a group point $x+yD\ne-1$; no denominator vanishes
there. Exactly $X/2$ group elements pass the half-power test, and
$-1$ is not one of them since $X/2$ is even. CRT gives a **single**
parameter on both candidates, and exactly $X^2/4$ successful
residue classes mod $CW$ when both candidates are prime.
Equivalently start a Lucas trace at $\tau_0=\operatorname{Tr}(z(t)^k)$
and iterate $\tau_{j+1}=\tau_j^2-2$: the common stopping rung is
$\tau_{e-2}=0$ on both sides. In the rank-two algebra of a unit
norm element $w$, trace zero implies $w^2=-1$. Conversely if
$w^2=-1$ and norm one, the characteristic identity gives
$\operatorname{Tr}(w)w=0$, and $w$ is a unit. Thus this version
holds over the candidate rings too, without cancellation by a
possible zero divisor.

The same conic is doing two different jobs: counting pairs of
inputs of a cubic with equal outputs, and measuring the full
dyadic part of a multiplicative order. The certificate does not show
that a parameter exists at unbounded indices. It also does not identify
the distinct square roots or signs in the Pollock integer inverse.

## 2. Exact positive representations with the same four orbit classes

Put $F(s)=(s^3-s)/6=T(s-1)$. Reflection of offsets is the figurate
version of the shared-center sign reversal. If slopes $A_i>0$
and offsets $B_i$ obey
$$
\sum_i A_i^2 B_i=0,\qquad
\sum_i A_i(3B_i^2-1)=0,\qquad \sum_i F(B_i)=1,
$$
then, for the *same slopes and center*,
$$
\sum_i F(A_i x\pm B_i)=M_0 x^3\pm1,\qquad
M_0=\tfrac16\sum_i A_i^3.
$$
This kills the quadratic and linear errors exactly, as opposed
to lifting one more digit. If $M_0$ is a positive integer, take
$n=M_0t^3$ with $3\mid n$, and $x=t2^{n/3}$, so $M_0x^3=n2^n$.
For large $t$ all indices are positive. Thus both outputs of the
identity are actual integers of the prescribed Cullen–Woodall form.

A small four-term control, allowing repetition:
$$
F(x\pm2)+2F(x\mp1)+F(15x)=563x^3\pm1.
$$
One can use $n=563t^3$ and $3\mid t$. A five-term solution preserving
the **same four classes** of a nonfixed quintic orbit is:
$$
A=(3,13,701,703,20),\qquad B=(5,-5,0,0,2),\qquad
M_0=115318542.
$$
The quadratic cancellation is $45-845+800=0$, and the linear
one is $74(3+13)+11(20)-(701+703)=0$. The constant is
$F(5)+F(-5)+F(2)=1$. Also $M_0/3\equiv2\bmod4$.
Take $t\equiv45\bmod50$ positive. Then $t$ is odd and
$n/3\equiv2\bmod4$, so $x\equiv5\bmod25$.
For either sign, the first four *tetrahedral indices* $A_i x\pm B_i-1$
occupy exactly the classes $\{4,9,14,19\}\bmod25$. The last has
residue 1 or 2 mod 5 and is outside that orbit. All five are
distinct and positive. In fact two actual indices ($701x-1$ and
$703x-1$) are unchanged, while the first two exchange their
residue classes.

This gives an **infinite exact integer family**, not just unrestricted
congruence coverage, with the same marked pattern on both sides.
The chosen indices grow on the cube-root scale of the target, as
required for any real positive representation. It is a special
sparse family: the cubic center condition avoids the general
absolute inverse, and primality is not claimed for its outputs.

## 3. Cullen and Woodall can have different quintic-field obstructions

The real chord field of a prime $p$ has degree $(p-1)/2$. For a
Cullen prime its odd part is the odd part of $n$; it is constructible
exactly if $n$ is a power of two. For a Woodall prime with $n\ge2$,
the degree is $n2^{n-1}-1$, an odd integer greater than one,
and it is never constructible.
The previous $X_1(11)$ result rules out order-25 torsion over any
field of degree prime to 5. Along $5\mid n$, a Woodall prime
therefore has this obstruction while a Cullen prime passes the
degree test. Passing is not enough.

For $p\ne11$ these prime chord fields are unramified at 11.
Over the completion, only the unit route to order 25 can work:
the residue degree must be a multiple of 5. Frobenius in the
real cyclotomic field is the class of $11\bmod p$ modulo sign;
quotienting by sign does not change the 5-part of its order.
Writing $p-1=5^s b$ with $5\nmid b$, the test for having the **local**
order-25 points is $11^b\not\equiv1\bmod p$. This tests the
residue-field channel, not global existence.

For instance, the Cullen prime at $n=5795$ (also in the
[PrimeGrid discovery report](https://www.primegrid.com/download/cullen-6679881.pdf))
has $5\parallel p-1$ but $11^{(p-1)/5}\equiv1\bmod p$.
Its real chord field does **not** give $X_1(11)$ an order-25
point: it passes the field-degree test but fails the local one.
The replay certifies primality with the inherited Proth seed 3
and checks the second equality directly. This is a concrete
separation between the size of a cyclic field and its action at 11.

## Replay

Run python3 replay.py. It checks the polynomial coefficients,
the two signed phase patterns without expanding the large powers,
the small torus certificates, and the separated field tests at
the Cullen index 5795.
