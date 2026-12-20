# Recovering a height column from nonlinear carry products

**PROVED.** Put \(k=2^n,\ P=2^k+1,\ n\ge3\), and let
\(s,t\) be units modulo \(P\). Every entry of the
[height pairing anchored at 3](fermat-height-pairing.md) can be read
from the product of two centered carry blocks of any odd lengths,
followed by XOR with its translate. In particular **27 and 243**
suffice as the two multipliers at the anchor. The placement of the
blocks is essential to this identity.

There is a different shortening when all available displacements
are fourth powers. A quadratic read using one binary carry across
distinct orbits recovers the missing bit whenever \(J=1+2^{k/2}\)
is a square. If it is not a square the \(J\)-column already gives
a nonzero anchored minor for some row. These statements allow
repeated prime factors.

Write \(H=\langle2\rangle\) and \(X\) for the nonzero residues
modulo \(P\) taken up to multiplication by \(H\), including the
nonunit orbits. Set
\[
 h(x)=\operatorname{popcount}(x-1)\bmod2,\qquad
 D_b(x)=h(bx)+h(x),\qquad T_b f(x)=f(bx)
\]
on positive representatives. Any binary height satisfying
\(h(2x)=h(x)+1\) works. Each \(D_b\) descends to \(X\).
Write \(\pi\) for the sum over \(X\) in characteristic two.
The [Nim pile polynomials](fermat-height-pairing.md#the-measured-entries)
give \(w_s=C_s+C_1\), invariant under multiplication by every
square unit. Our target is \(B(s,t)=\pi(w_s D_{t^2})\).

## Two centered windows

For \(m\ge0\) set
\[
 X_i(x)=D_t(t^i x),\qquad
 U_m(x)=D_{t^{2m+1}}(t^{-m}x)=\bigoplus_{i=-m}^m X_i(x).
\]
Let \(R=U_m U_l\), using ordinary multiplication of bits. Then
\[
 \boxed{B(s,t)=\pi\big(w_s(R+T_tR)\big)}.                       \tag{1}
\]
In particular \(t=3,\ m=1,\ l=2\) uses
\(R(x)=D_{27}(x/3)D_{243}(x/9)\) with divisions modulo \(P\).
These are lengths three and five of the
[tripling carry](fermat-rule90-tripling.md), independent of any
choice of a Collatz starting integer.

**Proof.** The functional \(A(f)=\pi(w_s(f+T_tf))\) is invariant
under \(T_t\), because \(T_{t^2}w_s=w_s\). In the double expansion
of \(A(R)\), reflection takes \((i,j)\) to \((-i,-j)\). The two
terms agree after translating by \(i+j\) and interchanging the
two factors. Only \((0,0)\) is fixed, contributing
\(A(X_0)=\pi(w_s D_{t^2})\). This works for any two finite
reflection-symmetric supports with a common integer center in
both supports. A common half-integer center gives zero when it
is not an integer, since then no pair is fixed.

**Sharpness with a variable height.** Suppose \(P\) is prime
and \(s=t=3\). Put \(L=(P-1)/(4k)\). Consider two nonempty integer
intervals \(I,K\) whose union has diameter \(d<L/2\). For the
product \((\bigoplus_{i\in I}X_i)(\bigoplus_{j\in K}X_j)\), the
value of \(A\) is independent of the flipping height **if and
only if the intervals have the same center**.

Indeed 3 is a primitive root since \((3/P)=-1\) and the group
order is a power of two. Thus \(T_3\) acts transitively on the
\(2L\) doubling orbits, and \(3^{2L}\) is an odd power of 2.
Every odd-weight cyclic word of length \(2L\) can be the values
of \(D_3\) along this cycle. Choose an initial height and propagate
using the bits. The odd weight makes the final value agree with
the prescribed doubling flip, so extending over the doubling
orbits is consistent. Here \(w_3=Y^2+Y^4\,1_{U^2}\) with
\(U=(\mathbb Z/P)^\times\), hence \(A(f)=Y^4\sum_X f\).

For the interval polynomials \(I(z)=\sum_{i\in I}z^i\) and
\(K(z)=\sum_{j\in K}z^j\), the coefficient of \(z^j\) for
\(1\le j\le d\) in
\[
             I(z^{-1})K(z)+I(z)K(z^{-1})
\]
is the parity of the number of ordered pairs at absolute distance
\(j\). These parities all vanish exactly when the centers agree,
since \(I(z^{-1})=z^{-\min I-\max I}I(z)\), and likewise for
\(K\). If some coefficient is one, compare an odd word with just
one 1 to the odd word with ones at \(0,j,L\). The diagonal
contribution is unchanged, and only distance \(j\) contributes a
new cross term. This proves necessity. The obstruction concerns
identities valid for every flipping height. It leaves open
additional structure specific to popcount.

## All local Boolean degrees

**PROVED.** With the same prime control \(s=t=3\), put \(N=2L\).
Let \(f\) be any Boolean function of \(X_0,\ldots,X_d\), where
\(N\ge 3d+2\). The value of \(A(f)\) is independent of the
flipping height precisely when its Boolean polynomial has the form
\[
             f=c+uX_0+(1+T_t)g
\]
for bits \(c,u\) and a polynomial \(g\) in \(X_0,\ldots,X_{d-1}\).
For \(d=0\) omit the last term. The conclusion at **every** modulus
and unit \(s,t\) is then \(A(f)=u B(s,t)\) by invariance.
Thus raising the polynomial degree alone within one short window
cannot produce a new height-independent statistic in this read.

To prove necessity, sum \(f\) around an arbitrary binary \(N\)-cycle.
This sum is constant, say \(u\), on odd words by the preceding
realization. Subtract \(uX_0\) from \(f\). Its cyclic sum now
vanishes on odd words and on the zero word since \(N\) is even.
It vanishes on even words supported inside \(0,\ldots,d\) too.
Adjoin an isolated one at \(2d+1\), farther than \(d\) from this
interval in both directions. The change is exactly the change
from the zero word to a singleton, hence zero.

By uniqueness of the multilinear Boolean polynomial, every
nonconstant coefficient of the cyclic sum on this interval is
therefore zero. For a nonempty monomial shape shifted to start at
zero, its coefficient is the parity of all its translates in the
local polynomial. No other shape contributes, since \(N>2d\)
makes the enclosing short arc unique for a shape with at least two
sites. Pair equal shapes and telescope each pair of translates
along the intervening shifts. This gives \((1+T_t)g\) with the
stated support, leaving only the constant. The argument concerns
all flipping heights. The actual digit function has extra identities,
including the [spatial Pascal lift](fermat-pascal-height.md).

## The carry between pairs

Now set \(a=J\). Its square is \(2^{1+k/2}\), so
\[
                     D_a(ax)=D_a(x)+1.
\]
Thus \(a\) acts on \(X\) in pairs. Assume \(a\in U^2\).
For any specified power of \(Y\) in \(w_s\), let \(S\subseteq X\)
be the set of orbits with that coefficient one. The same proof
works on any \(S\) stable under square units.

Let \(\mathcal P\) consist of the \(a\)-pairs of \(S\). For
\(b=t^4\) define the disagreement bit
\[
              e_b(\{x,ax\})=D_b(x)+D_b(ax).
\]
There is an even number of disagreeing pairs. We have
\[
 \boxed{\displaystyle
 \sum_{x\in S}D_{t^2}(x)=
 \sum_{x\in S}D_a(x)D_b(x)+
 \sum_{\{p,q\}\subseteq\mathcal P,\ p\ne q}e_b(p)e_b(q) .}       \tag{2}
\]
The last sum uses each unordered pair once. It is the second
binary digit of the number of disagreements, by
\(\binom{m}{2}\equiv\lfloor m/2\rfloor\bmod2\). Thus the read
requires only a count modulo four beyond the local products.

**Proof.** Represent each pair \(p\) by the unique orbit \(x\)
with \(D_a(x)=0\). For any square unit \(c\) put
\[
       \delta_c(p)=D_a(cx)=D_c(x)+D_c(ax),\qquad
       z_c(p)=\delta_c(p)+2D_c(x)\pmod4
\]
using the integers zero and one. In \(X\) we have
\(cx=a^{\delta_c(p)}x'\), with \(x'\) the chosen orbit for \(cp\).
For another square unit \(d\) this gives
\[
 \delta_{dc}(p)=\delta_c(p)\oplus\delta_d(cp),\qquad
 D_d(cx)=D_d(x')+\delta_c(p)\delta_d(cp)\pmod2.
\]
The cross term cancels the carry from the XOR, giving
\(z_{dc}(p)=z_c(p)+z_d(cp)\pmod4\). Consequently
\(Z(c)=\sum_{p\in\mathcal P}z_c(p)\) is a homomorphism into
\(\mathbb Z/4\), reducing modulo two to \(\sum_{x\in S}D_c(x)\).
Now \(Z(b)=2Z(t^2)\) is even. Dividing by two modulo two gives
the second digit of \(\sum_p e_b(p)\) plus the sum of \(D_b\)
on the chosen orbits. Since \(\sum_{x\in S}D_b(x)=0\), we can
instead sum on the orbits with \(D_a=1\), proving (2).

If \(a\notin U^2\), the Jacobi identity
\((J/P)=(P/J)=(2/J)=1\) still holds, whereas \((3/P)=-1\).
Thus \(a\notin U^2\cup3U^2\), so the
[sign kernel of the anchored table](fermat-height-pairing.md#an-anchored-minor-supplies-a-null-vector)
gives a nonzero entry in its \(a\)-column.

## Why the second digit matters

**PROVED.** At a prime \(P\), take \(S=U^2/H,\ t=3\). Both
\(H\) and \(J\) lie in \(U^4\), since their orders \(2k\) and
\(4k\) divide \((P-1)/4\). The two fourth-power cosets inside
\(U^2\) are \(U^4\) and \(9U^4\). Choose any flipping height on
the first and copy it to the second by \(h(9x)=h(x)\) for
\(x\in U^4\). Do the same on the two cosets inside \(3U^2\).
Every word built from displacements by fourth powers and their
fourth-power translates agrees at \(x\) and \(9x\) for
\(x\in U^4\). Therefore the sum over \(S\) of any fixed
sitewise Boolean function of these bits vanishes, at any degree.
Yet \(\sum_S D_9=1\), by following the single 9-cycle on \(S\)
until \(9^L\) is an odd power of 2. In this height the second
term of (2) supplies the entire bit. A rule using only the
doubling flip and uniform local observations in \(U^4\) cannot
discard the coupling between orbits.

**FINITE-EXACT.** For the actual popcount height on this same
\(S\) at \(t=3\), the two terms of (2) are \((0,1)\) at
\(F_3\) and \((1,0)\) at \(F_4\). The
[checker](../04-computation/experiments/fermat_centered_carry_products.py)
exhausts the 32,768 odd words at \(F_3\) on all 100 ordered pairs
of intervals within \(0,\ldots,3\). Six pairs give constant zero,
ten constant one, and 84 vary. It checks the copied heights at
both primes. It also computes the pile weights directly at these
primes and on auxiliary rings of moduli \(113^2,113\cdot257\)
and \(113\cdot577\), using a square root of 2 which is itself a
square for \(a\) on the auxiliary rings. For each ring it checks
(1) at three odd-length and one even-length window pair and
(2) on every coefficient mask generated by the 19 listed row
labels against the same 19 displacement labels.

    python3 -B 04-computation/experiments/fermat_centered_carry_products.py

**OPEN.** These are identities for recovering the height entries.
They neither guarantee a second independent sign coordinate nor
force a nonzero anchored minor at every \(n\ge33\).

<details>
<summary>Exact output and SHA-256 checksums</summary>

```text
F3 interval pairs, constant 0, constant 1, variable 6 10 84
ring, orbits, labels, distinct masks incl. full 257 16 19 2
actual square class, t=3, local and carry 0 1
ring, orbits, labels, distinct masks incl. full 65537 2048 19 2
actual square class, t=3, local and carry 1 0
ring, orbits, labels, distinct masks incl. full 12769 8 19 3
ring, orbits, labels, distinct masks incl. full 29041 276 19 8
ring, orbits, labels, distinct masks incl. full 65201 72 19 8

f000192ca6b3b43547397a3a2d2d341be67f43248f34080139e5cd8b35fabe65 fermat_centered_carry_products.py
7b289e69c272eded5b4029ba03ab5410ce13147cce2f3ad0afa0d031b03cfb05 stdout
```

</details>
