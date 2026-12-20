# The first loss of an anchored column equals the first Nim mark

**PROVED with a cited nonvanishing theorem.** Put
\(k=2^n,\ P=F_n=2^k+1,\ n\ge5,\ U=(\mathbb Z/P)^\times\).
A column is the function
\(\mathcal C(t):s\mapsto\Delta(s,t)\) on all units, for the
[height minor anchored at 3](fermat-height-pairing.md).
Consider a **hidden** unit \(t\) observed only through the entire
labelled carry table
\[
       x\longmapsto h(t^{2^{l+1}}x)+h(x),\qquad
       1\le x<P,\qquad l\ge0 ,
\]
where \(h(x)\) is parity of the number of ones of \(x-1\).
All nonzero residues, including nonunits, are used. Identifiability
means equality of these observations forces equality of columns
for every pair of possible labels. This allows arbitrary Boolean
postprocessing of the table. The label itself is not an input.

Let \(M_l\) be the [marked Nim bit](fermat-nim-counter.md#exactly-when-the-first-one-appears).
Then
\[
 \boxed{\quad
  M_l=1\ \Longleftrightarrow\
  \text{two identical observed tables have different anchored columns}.
       \quad}                                                   \tag{1}
\]
An equivalent test is that the **zero** table admits a label with
nonzero column. Thus a loss of column information has a positive
interpretation. A witness to this loss gives the required minor
for some row. At a prime there is only the zero column and no loss.

More generally keep spatial coefficients through degree \(2^j\)
of the [Pascal ratio](fermat-pascal-height.md)
\[
 A_x=1+T\sum_{i=0}^{k-1} x_i(1+T)^i,\qquad
 R_b(x)=A_{bx}/A_x,\qquad b=t^{2^{l+1}},
\]
where \(x_i\) are the bits of \(x-1\) and \(0\le j\le n\).
The ordinary table is \(j=0\). For this richer observation the
right side of (1) is equivalent to \(M_{l-j}=1\), taking negative
subscripts as zero. Each doubling of retained precision delays the
first loss by just one squaring. In contrast, the height product
gives an explicit decoder whenever \(j\ge l\).

## Rigidity of the ordinary carry table

**Lemma.** The full stabilizer of \(h\) under multiplication by
units is \(\langle4\rangle\). More generally, a unit multiplying
\((-1)^{h(x)}\) by a constant sign at every nonzero \(x\) belongs
to \(H=\langle2\rangle\). This lemma works for every \(n\ge1\).

Extend \(f(x)=(-1)^{h(x)}\) by \(f(0)=0\). At any nontrivial
\(P\)-th root of unity \(z\) its additive Fourier sum is
\[
                \sum_x f(x)z^x=z\prod_{i=0}^{k-1}(1-z^{2^i}).
\]
Suppose \(f(ux)=\pm f(x)\) with one fixed sign. Thus the
absolute value of the product is invariant under \(z\mapsto z^u\).
For each divisor \(q>1\) of \(P\) and \(\zeta=e^{2\pi i/q}\)
we obtain invariance of
\[
            G_q(a)=\sum_{i=0}^{k-1}\log|1-\zeta^{a2^i}|
\]
under \(a\mapsto ua\) on the units modulo \(q\).

Take any nontrivial character of \(U/H\), and let \(\chi\) be
the primitive character inducing its lift to \(U\), of conductor
\(q\mid P\). Since \(\chi(2)=1\) and \(-1=2^k\bmod q\),
it is even. With \(a\) running over the units modulo \(q\),
\[
 \sum_a\chi(a)G_q(a)
     =k\sum_a\chi(a)\log|1-\zeta^a|
     =-k\,\tau(\chi)L(1,\bar\chi)\ne0 .                         \tag{2}
\]
For the second equality first replace \(\zeta^a\) by \(r\zeta^a\)
in the middle sum for \(0<r<1\) and expand the log. Evenness
combines the two exponential terms. The sum
\(\sum_a\chi(a)\zeta^{ma}\) equals
\(\bar\chi(m)\tau(\chi)\) by substitution for units \(m\).
For a nonunit \(m\) the exponential factors through a proper
divisor of \(q\), so primitivity makes the sum zero by translating
by a unit in the reduction kernel where \(\chi\ne1\). Thus the
Gauss sum is nonzero by Fourier inversion. Take the Abel limit
using convergence of the nonprincipal character series at one.
The cited input is [Dirichlet nonvanishing, Theorem 19.16](https://math.mit.edu/classes/18.785/2017fa/LectureNotes19.pdf#page=11).

Invariance and (2) force \(\chi(u)=1\). Characters separate
points of the finite abelian quotient \(U/H\), so \(u\in H\).
Conversely the doubling flip gives sign \((-1)^a\) for \(u=2^a\).
This proves the lemma. Using roots of **all** orders dividing
\(P\) lets us pass to the primitive conductor even when \(P\)
is composite.

## The full ambiguity space

Write
\[
       \nu_p=v_2(p-1),\quad \nu=\min_{p\mid P}\nu_p,\quad
       a=l+1,\quad g=n-j .
\]
Two labels \(t,t'\) give equal observations through degree \(2^j\)
exactly when \(v=t'/t\) satisfies
\[
              v^{2^a}\in H^{2^{j+1}}\quad
                  \text{(a group of order \(2^g\)).}            \tag{3}
\]
Indeed agreement first forces \(v^{2^a}\in H\) by the lemma.
For a rotation \(2^c\) the ratio is \((1+T)^c\), trivial in the
specified truncation precisely when \(2^{j+1}\mid c\).

Let \(e_p\) denote the coordinate vector at \(p\) and let \(\eta\)
record local nonsquare bits. The possible differences in raw sign
vectors in **each** observation fiber are exactly the following
subspace \(E\).
\[
 E=
 \begin{cases}
  0 & a+g<\nu,\\
  \langle\sum_{\nu_p=\nu}e_p\rangle & a<\nu\le a+g,\\
  \langle e_p:\nu_p\le a\rangle & a\ge\nu .
 \end{cases}                                                   \tag{4}
\]
The order of 2 is \(2k\) modulo each prime power dividing \(P\).
An element of the right side of (3) therefore has the same
order \(2^c\) in every component. An odd prime power has cyclic
2-part of order \(2^{\nu_p}\), and a local unit is nonsquare
precisely when its order contains this full 2-part. For \(c>0\),
a preimage must have order \(2^{a+c}\) everywhere. Such preimages
exist by CRT exactly for \(a+c\le\nu\). Their signs are zero
unless equality holds, in which case they mark every minimum
component. For \(c=0\) the signs are arbitrary on the axes with
\(\nu_p\le a\) and vanish on the others. This proves (4).

By the height identity, the differences of anchored columns are
the image of \(E\) in the quotient by
\(\langle\eta(3)\rangle\). In particular every fiber contains
exactly \(2^{\dim E-[\eta(3)\in E]}\) different columns.
At a composite \(\nu<k\) and the minimum components have even
total multiplicity, by expanding the prime-power product \(P\)
modulo \(2^{\nu+1}\). Their indicator is nonzero and has even
Jacobi parity. The vector of 3 has odd Jacobi parity. Thus
the first nontrivial ambiguity survives anchoring, and it occurs
at \(l=\nu-n-1+j\). This proves (1) and its extension by the
[Nim threshold](fermat-nim-counter.md#exactly-when-the-first-one-appears).
At this first loss one can actually take a root
\(t^{2^{\nu-n-1}}=2\), since the local orders permit it. Then
\(t^{2^{l+1}}=2^{2^{j+1}}\) and the observations agree with
those of 1, but the column is nonzero.

## The three-block scale

At \(n\ge33\) put \(L=2^k/(4k)\). The
[three-block read](fermat-carry-high-moments.md) at the anchor
uses \(b=3^{L/2}\). For a variable label at this scale,
\(a=k-n-3\). At a composite every \(\nu_p\le a\).
Otherwise \(p\ge2^{k-n-2}+1\), and another prime is at least
\(2^{n+2}+1\), contradicting their product bound.
A composite Fermat number has at least two distinct primes by
the [prime-power exclusion](fermat-27-family.md#a-dimension-test-for-the-available-columns).

Hence at this scale even **exactly the same multiplier**
\(b=t^{L/2}\) occurs with **every** local sign vector in its
fiber. This follows from the \(c=0\) case of (4), without using
the rigidity lemma. Every possible anchored column occurs in that
fiber, uniformly if the unit label is uniform. Even retaining all
products of all translated bits computed from this multiplier
cannot determine the column of a hidden label. A fixed named
label such as 3 gives additional information.

**OPEN.** An unconditional construction of a first-loss witness
at every \(n\ge33\) would suffice. The existence of the collision
at the indicated depth was proved assuming compositeness. No
argument here forces it at a hypothetical prime.
