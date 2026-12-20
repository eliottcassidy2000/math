# A one-eighth separation for two products of Rule 90 masks

Let \(n\ge3,\ k=2^n,\ q=2^k,\ P=q+1\). The [one-round word](fermat-first-round-rank.md)
\(a=1_{U^2\cup3U^2}\) defines the binary matrix \(A=(a(i+j))\).
Write a binary vector as a polynomial modulo \(Z^P-1\).
An **active root** is a \(P\)-th root of unity \(z\) in characteristic
two with \(a(z)\ne0\), using \(a(Z)=\sum_x a(x)Z^x\).
The vector \(f\) is null exactly when it vanishes on the active roots.

**PROVED with a cited character bound.** Suppose \(P\) is squarefree.
A single Rule 90 observation, allowing a translation and arbitrary
time, has the form \(Z^u(1+Z)^d\), \(d\ge0\), on the staggered grid.

* At **every** \(n\ge3\), two such observations with **positive**
  times agree on all active roots only when they are already equal
  as vectors. No nonzero null vector is the XOR of two such masks.
* At \(n\ge33\) this extends to two nonempty products with arbitrary
  exponents and many different step lengths. For odd positive steps
  \(j\) in a finite set \(J\) assume \(\sum_{j\in J}j\le q^{2/5}\).
  This allows **all odd steps up through \(q^{1/5}\)** together.
  If the steps are units, two distinct vectors of the form
  \[
                  Z^u\prod_{j\in J}(1+Z^j)^{d_j},\qquad
                   d_j\ge0,\ \sum d_j>0,                     \tag{1}
  \]
  disagree at **more than an eighth** of the active roots.
  Even steps reduce to odd ones by Frobenius, and reversing a step
  changes only the translation. Equivalently the cyclic rank of the
  XOR **after applying \(A\)** exceeds \(\operatorname{rank}(A)/8\).
  Reversing coordinates does not change this rank.

The positivity condition matters. With a zero-time monomial allowed,
the two masks can differ by the all-ones word. A step with a common
factor with \(P\) can also change the answer, as specified below.
This is a restriction on a construction of null vectors. It does
not imply that \(P\) must be prime or composite.

## Normalizing the steps

Write \(r=\omega(P)\). By the [first-round Fourier theorem](fermat-first-round-rank.md#the-fourier-image-is-a-single-translate)
every active root has exact order \(P\). They are closed under
inversion and cubing. Form the set
\[
     S=\{z+z^{-1}:z\text{ active}\}\subset\mathbb F_q,\qquad
     |S|=\varphi(P)/2^r>3q/(4\cdot2^r).
\]
Here \(z^q=z^{-1}\), and the two roots over each value are mutual
inverses. The size bound follows from \(p\ge4k+1\) for all \(p\mid P\),
\(r<k/(n+2)\), and \(\prod(1-1/p)\ge1-\sum1/p\).
Indeed \((4k)^r<P\), and equality \(r(n+2)=k\) would give
\((4k+1)^r>2^k+1\).

For \(x=z+z^{-1}\), let \(C_j(x)=z^j+z^{-j}\). These are polynomials
over the binary field with \(C_0=0,\ C_1=x,\ C_{j+1}=xC_j+C_{j-1}\).
The \(q+1\) power of \(1+z^j\) is \(C_j(x)\) and that of \(z^u\) is
one. This norm discards all translations. Cubing acts on \(S\)
by the permutation \(x\mapsto C_3(x)=x^3+x\), the reciprocal
coordinate of the [trace-pair map](fermat-trace-pair.md).
This is the tripling action behind the Collatz comparison. Dividing
the input multiplier by 2 or 4 merely permutes the same active roots.

Take two products and write \(b_j=d_j-d'_j\). All factors are
nonzero at active roots for \(1\le j<P\), even if the steps are
nonunits. Agreement at \(z\) implies
\[
                       \prod_j C_j(x)^{b_j}=1.                 \tag{2}
\]
Suppose at least one \(b_j\) is not divisible by \(q-1\).
Set \(g=\gcd(q-1,(b_j)_j)\), take a prime \(\ell\mid(q-1)/g\),
and use a complex multiplicative character \(\chi\) of order
\(\ell\) on \(\mathbb F_q^\times\). In particular \(\ell\ge3\).
Take \(e_j=b_j/g\bmod\ell\) in \([0,\ell)\). At least one \(e_j\)
is nonzero. Equation (2) implies
\[
     \chi(F_0(x))=1,\qquad
     F_i(X)=\prod_{j\in J} C_{3^i j}(X)^{e_j}.
                                                               \tag{3}
\]
Indeed the product before reduction of the exponents has order
dividing \(g\), so is killed by \(\chi\). Each \(F_i\) realizes the
same read after \(i\) triplings.

## Why multiple triplings give independent conditions

Take \(m\) successive tests (3). In a nontrivial product
\(\prod_{i<m} F_i^{t_i}\), \(0\le t_i<\ell\), choose the largest
\(i\) with \(t_i\ne0\) and the largest \(j\) with \(e_j\ne0\).
Then \(D=3^i j\) is the **unique largest index** among the factors.
Smaller indices can collide across times. They cannot cancel this one.

For \(D>1\) choose a primitive \(D\)-th root \(z\) in the algebraic
closure. At \(x=z+z^{-1}\) the polynomial \(C_D\) has a double zero,
because \(Z^D+Z^{-D}=Z^{-D}(Z^D+1)^2\), \(D\) is odd, and
\(Z+Z^{-1}\) has nonzero derivative there. No smaller positive
index has a zero at \(x\). At \(D=1\) use the simple zero of \(C_1\).
The multiplicity in the product is therefore nonzero modulo \(\ell\).
The [Weil character bound, Theorem A.1](https://link.springer.com/article/10.1007/s40879-021-00521-5)
applies to every nontrivial character term. On the common domain
\(\Omega\) excluding zeros of all \(F_i\), the magnitude of its sum
is at most
\[
                   2\cdot 3^m\sqrt q\sum_j j .                  \tag{4}
\]
Indeed the number of distinct roots, even across the entire list,
is at most \(\sum_{i<m}3^i\sum_j j<3^m\sum_j j\). Omitting further
points from the complete sum costs at most this same number. The
exponent sizes in (1) do not enter the bound.

## A quantitative separation, allowing errors

For \(n\ge33\) take \(m=\lceil7r/6\rceil+4\). On \(\Omega\), let
\(u_i(x)\) equal 1 if \(\chi(F_i(x))=1\) and \(1/16\) otherwise.
Its character expansion is
\[
       u_i=\tfrac1{16}+\tfrac{15}{16\ell}
                          \sum_{t<\ell}\chi(F_i)^t .
\]
The coefficients are nonnegative with sum one and constant
coefficient at most \(3/8\). Consequently
\[
      \sum_{x\in\Omega}\prod_{i<m}u_i(x)
           \le q(3/8)^m+2\cdot3^m q^{9/10}.                    \tag{5}
\]
Suppose at most an eighth of \(S\) fail the initial character test.
Tripling permutes \(S\subset\Omega\), so each later test has exactly
the same failure fraction. The arithmetic-geometric mean inequality
on \(S\) gives the lower bound \(|S|16^{-m/8}\) for the left side.
Divide (5) by \(q\,2^{-r-m/2}\). The lower bound becomes greater
than \(3/4\). Since \(3<2^{8/5}\) the upper bound is at most
\[
               2^{r-0.9m}+2^{1+r+2.1m-k/10}<1/2 .
\]
Indeed the first exponent is at most \(-3.6\), and the second is
at most \(11.5-k/700\) using \(r<k/35\). This contradiction proves
the one-eighth assertion whenever some exponent difference survives
modulo \(q-1\).

For \(J=\{1\}\) one can rule out perfect agreement already at
\(n\ge5\). Use \(m=r+1\) and the exact success indicators in place
of the \(u_i\). The bound divided by \(q/2^r\) is at most
\[
             2^r/3^{r+1}+6\cdot6^r/\sqrt q<3/4 .
\]
For the last inequality use \(r\ge1,\ r<k/7,\ k\ge32\) and
\(6<2^{13/5}\). At \(n=3,4\) the active set is the whole nonzero
frequency set by the known prime controls. Then \(|S|=q/2\)
already exceeds the \((q-1)/\ell\) nonzero field elements
passing a nontrivial single power test.

## The exact boundary

If \(b_j=(q-1)c_j\) for all \(j\), the ratio of the two products
on every active root is
\[
                      z^{\,u-u'-\sum j c_j}
\]
since \((1+z^j)^{q-1}=z^{-j}\). Thus either all active roots
disagree or the exponent of \(z\) is divisible by \(P\). In the
latter case the same equality holds at **every** nonidentity root
when the steps are units, and both nonempty products vanish at one.
This proves equality as binary vectors. With one empty product,
disagreement at the identity alone represents the all-ones vector.

If a step \(j\) is a proper nonunit, compare
\(Z(1+Z)^{q-1}\) and \(Z^j(1+Z^j)^{q-1}\). They agree on active
roots but differ on roots of nontrivial order dividing \(j\).
This is a genuine dependency and the step itself already exposes
a factor. At a nonsquarefree modulus active roots have order
\(\operatorname{rad}(P)\), so neither the primitive-root argument
for the shift nor the stated size estimate is automatic.


## Three observations at the same spatial center

**PROVED with the same character bound.** Suppose \(n\ge33\) and
\(P\) is squarefree. Take **any unit** \(j\bmod P\) and any fixed
center \(u\). No XOR of three rows
\[
                   Z^u(Z^j+Z^{-j})^{t_i},\qquad t_i\ge0,
                   \quad i=1,2,3,                              \tag{6}
\]
is killed by \(A\). The steps need no size bound here. These are
ordinary, centered Rule 90 updates with any times, including zero.
The proof uses how three terms can cancel over the binary field.

Replace \(S\) by the set of \(x=z^j+z^{-j}\) for active \(z\).
It retains the same size and cubing permutation since \(j\) is a
unit. A dependence would give
\[
                            x^a+x^b=1\quad(x\in S)
\]
after dividing by one monomial. Reduce exponents modulo \(q-1\).
Let \(H\) be the common kernel of the two powers in \(\mathbb F_q^\times\),
let \(M\) be its index, and let \(B\) be the subset of the quotient
of order \(M\) solving this equation. Necessarily \(M\ge3\), since
\(M\) is odd and the identity cannot solve the equation.

**Ratio count.** Each nonidentity quotient class occurs at most
once as the ratio of two solutions in \(B\). Indeed if \(x\) and
\(vx\) both solve the equation then
\[
             X+Y=1,\qquad v^a X+v^b Y=1,\qquad
                    X=x^a,\ Y=x^b .
\]
Equal coefficients in the second equation force both to be one
and \(v\in H\). Otherwise the two equations uniquely determine
\(X,Y\), hence the class of \(x\). Consequently for \(s=|B|\)
we have \(s(s-1)\le M-1\), and \(s\le M^{2/3}\). For \(M=3\)
this is immediate from \(s\le2\). For \(M\ge5\) use
\(s<\sqrt M+1/2\le M^{2/3}\). In particular
\[
     3q/(4\cdot2^r)<|S|\le(q-1)s/M,\qquad
                      \log_2 M<3r+2 .                          \tag{7}
\]

**Tripling count.** Put \(m=\lceil3(r+2)/\log_2 M\rceil\).
The indicator of \(B\) on the quotient has a character expansion
with constant coefficient \(s/M\) and sum of absolute coefficients
at most \(\sqrt{s}\le\sqrt M\) by Parseval and Cauchy-Schwarz.
Pull this expansion back along \(C_{3^i}\), \(0\le i<m\).
All \(x\in S\) pass all tests. For every nonconstant term in
the product, use a fixed character of order \(M\). The largest
index with nonzero exponent modulo \(M\) has an unshared zero
of multiplicity one or two as before. As \(M\) is odd, the
resulting product cannot be a constant times an \(M\)-th power.
The same Weil bound (4), now for \(J=\{1\}\), gives
\[
              |S|\le q(s/M)^m+2\cdot 3^m\sqrt q\, M^{m/2}.
\]
The first term is at most \(q\,2^{-r-2}\). For the second use
\(m\le2r+5,\ m\log_2 M<6r+8\) by (7). Dividing by \(q/2^r\)
bounds it by \(2^{7.2r+13-k/2}<1/4\), a contradiction.
The same comparison works for two observations of step \(j\) by
applying the two-mask argument to the relabeled active set.

## Three nearby centers

For step one consider three observations (6) with possibly different
centers \(u_i\), all times positive. Suppose each nonzero pairwise
difference has a representative of absolute value at most
\(q^{2/5}/4\) and is a unit. Then a null sum of the three is already
the zero vector.

To see this, write \(f_i(z)=z^{u_i}(z+z^{-1})^{t_i}\).
At an active root, raising to the \(q\)-th power multiplies
\(f_i\) by \(z^{-2u_i}\). Eliminate the third term between a
putative relation and its \(q\)-th power. This gives
\[
 f_1(z)(1+z^{2(u_3-u_1)})=f_2(z)(1+z^{2(u_3-u_2)}).
\]
If exactly two centers coincide, relabel to leave one nonzero
term, impossible. All equal was settled above. At distinct centers
the last display compares two nonempty products as in (1), since
\(Z+Z^{-1}=Z^{-1}(1+Z)^2\). After reversing signs and removing
powers of two their total distinct step sum is at most
\(1+q^{2/5}/2\). The identity therefore holds at all roots.
Do this also eliminating the second term. At each nonidentity root
the nonzero coefficients \(z^{-2u_i}+z^{-2u_j}\) make the three
values proportional to the three pairwise sums of the other two
phases \(z^{-2u_j}\). These add to zero. At the identity all
terms vanish by positive time. This proves the claim, allowing
the usual three-term recurrence identities.

**Boundary.** These arguments constrain sums of at most three
linear observations. They do not reduce arbitrary nonlinear carry
events to linear masks. The [spatial projection](fermat-carry-splitting.md#one-spatial-carry-update-generates-the-entire-even-kernel)
uses the full Nim row. Removing it by replacing the witness with
two products of elementary differences of the above sizes cannot
work on squarefree composites with unit steps. The
[half-square count](fermat-half-square-kernel.md) is outside this
obstruction.

**FINITE-EXACT.** The [checker](../04-computation/experiments/fermat_mask_relations.py)
tests the full period of \(Z+Z^{-1}\) on the nonidentity roots
at the two prime controls \(F_3,F_4\) by taking cyclic powers at
\(q-1\) and all its maximal proper divisors. It also checks the
[smallest support examples](fermat-mask-distance.md).

    python3 -B 04-computation/experiments/fermat_mask_relations.py
