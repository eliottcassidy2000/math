# Forbidden binary runs one squaring before the Fermat two-term target

Write
\[
 k=2^n,\quad m=k/2,\quad X=2^m,\quad P=X^2+1,\quad
 J=1+X,\quad H=\langle2\rangle\bmod P,\quad L=(P-1)/(4k).
\]
Write \(|r|_P\) for distance to zero modulo \(P\). Consider the
entire set of residues \(y\) such that \(y^2\in JH\).
This condition is the target for the actual predecessor
\(y=3^{L/2}\) from the [two-term prediction](fermat-double-sign.md).

**PROVED with an exact finite sieve.** For every \(n\ge33\),
\[
 y^2\in JH\quad\Longrightarrow\quad
              \min_{i\in\mathbb Z}|2^i y|_P>256\sqrt P.        \tag{1}
\]
In particular the binary expansion of \(y/P\) has no constant
run longer than \(m-9\). Here and below take positive
representatives. The first \(k\) digits are the padded bits of
\(y-1\), continued by their complement, so the bound includes
the seam. A run of length \(m-8\) would give a distance less
than \(P/2^{m-8}=256X+256/X<256X+1\), contrary to (1) and
integrality. In the [Rule 90 state](fermat-rule90-tripling.md#2-the-exact-update-with-carries),
this also bounds every cyclic spacing of the ones of \(E\).

**PROVED using a CITED theorem.** For each fixed nonzero integer
\(b\) and each constant \(C>0\), for all sufficiently large \(n\),
\[
 y^2\in JH\quad\Longrightarrow\quad
              \min_{i\in\mathbb Z}|b2^i y|_P>C\sqrt P .        \tag{2}
\]
Thus for any fixed finite set of multipliers, the maximum run
length falls below \(m\) by a quantity tending to infinity.
There is no effective cutoff in this second assertion.

The hypotheses are preserved by every rotation and every odd
power since \(J^2=2^{m+1}\). In particular at a prime these
bounds apply to all odd powers of the predecessor and hence,
by (2) with \(b=3^t\), to every fixed number of subsequent
tripling steps. They concern the **positions** allowed before
the collapse. A lower bound on [total signed weight](fermat-support-compression.md)
by itself allows the terms to cluster in a short interval.

**OPEN.** To rule out the \(4k\)-cycle of the actual \(3^L\),
it would suffice to find a forbidden run in any of the indicated
predecessors. The bounds do not show that such a run occurs.

## 1. Four signed forms and a uniform sieve

Since \(X^2=-1\bmod P\), the elements of \(JH\) have the form
\[
             sY(X+\delta),\quad Y=2^j,\quad 0\le j<m,
                        \qquad s,\delta\in\{-1,1\}.
\]
Indeed multiplying \(1+X\) by \(X\) gives \(X-1\), and
multiplication by \(X^2\) supplies the sign. Both parities of
\(j\) are included. For \(r=|2^iy|_P\) we therefore have
\[
                  r^2=q(X^2+1)+sY(X+\delta).                  \tag{3}
\]
Here \(q\ge0\) since \(Y\le X/2\).

**FINITE-EXACT.** No integer \(0\le q\le65536\) passes the
following local square tests, uniformly in \(n\ge33\).
The [checker](../04-computation/experiments/fermat_predecessor_run_gap.py)
uses 44 primes \(p\) for which \(2^{5040}=1\bmod p\).
For all of them it suffices to take \(n=33,\ldots,44\), since
\(2^{32}=2^{44}\bmod5040\) and multiplication by 2 continues
this identity. Use every \(j\bmod5040\) independently of \(n\)
and all four signs. These ranges cover every instance of (3).
For each \(p\), \(X^2+1\) is invertible. Form a periodic bit
mask with bit \(h\) set exactly when \(h(X^2+1)\) is a square
modulo \(p\), including zero. Shift the mask right by
\[
             s2^j(X+\delta)/(X^2+1)\bmod p
\]
using the least nonnegative shift, and intersect across primes.
The surviving bit positions are precisely the admissible \(q\)'s
for these local tests.

A subset of 24 primes allows the smaller period 720 in \(j\).
The numbers of surviving \((s,\delta,j\bmod720,q)\) from these
primes for the twelve phases, in order, are
\[
         45,36,38,28,40,39,162,49,26,41,23,39.
\]
Lifting each surviving index to the seven classes modulo 5040
and applying the next 19 primes leaves exactly
\[
          (n,s,\delta,j,q)=(39,1,-1,16,22337).
\]
The prime 21169 excludes this last possibility. The checker
also tests the last tuple directly by Euler's criterion at all
44 primes. As positive controls it verifies the occurrence of
small quotients for the actual odd predecessor powers at
\(F_3,F_4\). Reproduce with

    python3 -B 04-computation/experiments/fermat_predecessor_run_gap.py

Since \(Y(X+\delta)<P\), the conclusion \(q\ge65537\)
proves (1).

## 2. Reducing bounded quotients to an identity

Assume (2) fails along an infinite sequence of indices tending
to infinity. Setting \(r=|b2^iy|_P\), one obtains
\[
              r^2=q(X^2+1)+s b^2Y(X+\delta).                  \tag{4}
\]
The integers \(q\) are bounded, possibly negative. Pass to a
subsequence with fixed \(q,s,\delta\). The case \(q=0\)
is impossible since \(X\) is an even square, \(X\pm1\) is odd
and neither neighbor is a square. Write \(B=s b^2\).

We first prove that on a further infinite subsequence
\[
                        r=F(X,Y)                               \tag{5}
\]
for a fixed rational Laurent polynomial. We use the
[Schmidt–Schlickewei Subspace Theorem, Theorem C](https://adamczewski.perso.math.cnrs.fr/Monna1.pdf#page=7)
at the places \(\infty,2\). For a nonzero integer vector and
a full independent set of algebraic linear forms at each place,
the product of their absolute values at the indicated places
being less than a fixed negative power of the maximum coordinate
implies containment in a finite union of proper rational subspaces.

* If \(Y\le\sqrt X\) infinitely often, then \(q>0\) and
  \[
    r=\sqrt q X(1+v)^{1/2},\quad
    v=X^{-2}+ (B/q)Y(X+\delta)X^{-2}=O(X^{-1/2}).
  \]
  Keeping terms through degree seven in the binomial expansion
  gives a Laurent polynomial \(F_0\) with real algebraic
  coefficients and \(|r-F_0|=O(X^{-3})\).
* Otherwise \(Y>\sqrt X\). In the 2-adic metric
  \[
       v=X^2+(B/q)Y(X+\delta),\qquad
       |v|_2=O(X^{-1/2}),\qquad r^2=q(1+v).
  \]
  For large \(X\), the binomial series \((1+v)^{1/2}\) converges
  over \(\mathbb Q_2\). Indeed the absolute value of its degree
  \(h\) coefficient is at most \(4^h\) by the factorial formula.
  Thus \(q\) has a square root there, and on a subsequence
  \(r=\alpha(1+v)^{1/2}\) for one fixed choice \(\alpha^2=q\).
  The same truncation now gives \(|r-F_0|_2=O(X^{-4})\).

Take the monomials occurring in \(F_0\), also including 1.
Pass to a subsequence on which every pairwise ratio is fixed
or tends to zero or infinity. This is possible because all ratios
are powers of two. Merge fixed ratios, keeping 1, and use the
vector consisting of \(r\) and the remaining monomials.
At each place take coordinate forms, replacing the first form
at the approximation place by \(r-F_0\) expressed in these
coordinates. Both systems remain independent. The other
coordinates contribute product one over the two places.
The first coordinate contributes \(O(X^{-3})\) using
\(|r|_2\le1\) or \(|r|=O(X)\) at the other place. Multiplying
the vector by a fixed power of \(X\) clears denominators without
changing this product. Its maximum coordinate is bounded by
a fixed power of \(X\), so the theorem applies.
On a subsequence there is one fixed rational linear dependence.
It must involve \(r\), since in any relation among the remaining
monomials the largest term would dominate all the others.
This proves (5).

Squaring (5) and subtracting (4) gives a nonzero Laurent
polynomial vanishing along this subsequence. It is nonzero
because the highest power of \(Y\) in a nonzero Laurent square
is even, whereas (4) has degree one in \(Y\). At these zeros
the largest two monomials in absolute value, ignoring fixed
coefficients, have bounded ratio. Pass to an infinite subsequence
with the same two monomials and a fixed ratio. Their exponent
difference gives a nontrivial linear equation in \(m,j\).
Consequently
\[
     X=A t^c,\qquad Y=D t^d,\qquad
     c\ge1,\quad 0\le d\le c,\quad \gcd(c,d)=1,                \tag{6}
\]
where \(A,D\) are fixed positive powers of two and \(t\)
runs through infinitely many powers of two. To see this,
start from one solution and parameterize integer points on
the line by its primitive direction, oriented toward increasing
\(m\). In particular \(v_2(A)\) is even since every \(m\)
in the sequence is even.

## 3. All possible rays

After (6), infinitely many equalities force a Laurent polynomial
identity. Thus
\[
                Q(t)=q(A^2 t^{2c}+1)+BD t^d(A t^c+\delta)
\]
is a square. Its nonzero constant term in the interior case
\(0<d<c\) makes this an ordinary polynomial square. In the
endpoint cases \(d=0,c\), we have \(c=1\) and the polynomial
has degree at most two, hence must also be an ordinary square.
Its discriminant cannot vanish. In the variable \(X\), the two
forms are \(q(X^2+1)+u(X+\delta)\) or
\(q(X^2+1)+uX(X+\delta)\) with nonzero rational \(u\).
A zero discriminant would require \(u/q\) to solve
\(z^2-4\delta z-4=0\) or \(z^2-4z-4=0\), both impossible.

Now let \(0<d<c\). At a root of \(Q\), \(X+\delta\ne0\)
since otherwise \(Q=2q\). Eliminating \(Y\) between \(Q\)
and \(tQ'\) gives
\[
 (X+\delta)tQ'-((c+d)X+d\delta)Q
 = q\big((c-d)X^3+(2c-d)\delta X^2-(c+d)X-d\delta\big).
\]
Distinct roots of \(Q\) give distinct \(X\), because \(Q=0\)
determines \(Y\) from \(X\) and \(c,d\) are coprime. Also
\(t\mapsto A t^c\) is unramified at each root. Hence the sum
over roots of their multiplicities minus one is at most three.
A square of degree \(2c\) requires that sum to be at least \(c\).
Thus \(c\le3\).

For \(c=3,d=1\) the degrees present are \(6,4,1,0\).
In a square of a cubic the missing degree five forces the
quadratic coefficient of the cubic to vanish. The missing degree
two then forces its linear coefficient to vanish, contradicting
degree one. Reversal treats \(d=2\).
For \(c=2,d=1\), comparing \((a t^2+e t+f)^2\) gives
\(a/f=A/\delta\), \(f^2=q\), \(e^2=-2af\) and
\(2ef=B D\delta\). Therefore
\[
                         B^2D^2=-8\delta A q^2 .
\]
The left side has even 2-adic valuation and the right side odd,
by (6). This final obstruction proves (2).
