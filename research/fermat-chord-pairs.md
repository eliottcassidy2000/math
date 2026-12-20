# One adjacent pair, two digit squares and a reversible ternary choice

**PROVED.** Put \(n\ge3,\ k=2^n,\ m=k/2,\ M=2^m,\ P=M^2+1\).
The following three sets are in bijection.

1. [Adjacent pairs](fermat-adjacent-marks.md) in the original half-word
   at 1 and 27.
2. Positive primitive circle points \(X^2+Y^2=P\) with \(X\) odd,
   \(Y\) even, apart from \((1,M)\).
3. Two-digit base-\(M\) integers
   \[
       D=AM+c=A^2+c^2,\qquad
       1\le A<M,\quad 0\le c<M,\quad
       (2c-1,2A-M)=1,\quad A+c\equiv1\bmod3 .                 \tag{1}
   \]

The [earlier digit shell](fermat-narcissistic-circle-split-shell-twin-deficit.md)
counts all ordinary two-digit solutions by \(\tau(P)-2\).
Here primitivity and the last digit-sum test retain precisely
\(2^{\omega(P)-1}-1\). We can identify the actual pair before
taking any parity or rank.

## The map back to the two starts

Before imposing the last condition of (1), one has
\[
             A(M-A)=c(c-1),\quad X=2c-1,\quad Y=|2A-M|.
\]
Thus \(2\le c\le M/2\). Each nontrivial primitive point gives
the two leading digits \(A=(M\pm Y)/2\). Since \(P=2\bmod3\),
\(X,Y\) are both nonzero modulo 3. As \(M=1\bmod3\),
\(c\) is 0 or 1 modulo 3 and the two leading digits take 0 and 1
in some order. Hence one choice has \(A+c=1\bmod3\).
Write \(D'=(M-A)M+c\). Direct multiplication gives
\[
      D+D'=P+X,\quad D-D'=M(2A-M),\quad
      D(D-X)=P A^2.                                           \tag{2}
\]
In particular \(X\) is a unit by primitivity and
\(I=D/X\bmod P\) is an idempotent, with \(D'/X=1-I\).
Both are nonzero since \(0<D,D'<P\).
The actual pair starts at
\[
              y=\min\big([-I]_P,[I-1]_P\big),                 \tag{3}
\]
where brackets mean least nonnegative residue. This folds the
two orientations of the same consecutive solution to
\(y(y+1)=0\bmod P\). Its marks lie at site 1. No third start
or sign convention is needed.

For injectivity, (2) gives \(2I-1=M(2A-M)/X\bmod P\).
If two positive primitive points gave the same pair, their slopes
\(Y/X\) would agree up to sign modulo \(P\). A determinant or a
sum \(XY'+X'Y\) must then be divisible by \(P\). The determinant
has absolute value less than \(P\) in the open quadrant. The sum
is positive and at most \(P\) by Cauchy, with equality only at
swapped coordinates, impossible by parity. Thus the determinant
is zero and the points coincide. Surjectivity follows from the
[primitive circle count](../05-knowledge/results/fermat_circle_cap_20261203/README.md)
and the [adjacent pair count](fermat-adjacent-marks.md).
This proof allows repeated prime factors.

## The two counts before folding at the midpoint

Keep one of the two lengths \(D,P-D\) of a
[square chord](fermat-two-norm-masks.md). Among the chords choose
exactly those admitting the orientation
\[
       v^2=D(P-D),\qquad 0<v<P/2,\qquad v=MD\bmod P.             \tag{4}
\]
There is at most one such orientation because the other length
negates \(MD\). The rotation is elementary,
\[
        v=Mc-A,\qquad
        A=\frac{MD-v}{P},\quad c=\frac{D+Mv}{P}.                 \tag{5}
\]
Indeed for a digit solution \(v\) has the required range and
\(D^2+v^2=P(A^2+c^2)=PD\). Conversely (4) makes the quotients
in (5) integral, with \(0\le A<M,\ 0<c<M/2+1\). The norm gives
\(D=A^2+c^2\) and inversion gives \(D=AM+c\). The only extra
solution is \(A=0,c=D=1\), the universal chord.

The unitary condition \(g=(D,P),\ (g,P/g)=1\) holds precisely
at primitive points. If \(0<\nu_p(D)<\nu_p(P)\), then (2) forces
\(p\mid D-X\), so \(p\mid X,Y\). Conversely a common prime of
\(X,Y\) divides \(P\) and \(2D=P+X+M(2A-M)\). It cannot divide
\(A\), since \(2A=M\bmod p\). Now (2) gives
\(\nu_p(D)+\nu_p(D-X)=\nu_p(P)\) with both terms positive.
This proves the equivalence. Since \(D\equiv A+c\bmod3\),
the ternary selector of (1) is precisely the \(3t+1\) length
selector on this subfamily of square chords. It records no
integer Collatz itinerary.

## First disagreement in a shared word

Take the **odd** length in each of the two chords from \(D,D'\),
calling them \(U,V\). They have a common low \(m\)-bit word
\[
            w=U\bmod M=V\bmod M=
            \begin{cases}c & c\text{ odd},\\
                    M+1-c & c\text{ even}.\end{cases}
\]
This word alone determines the pair. Center \(w\) in
\((-M/2,M/2]\) at \(t\), recover \(X=|2t-1|\), and use the positive
square root for \(Y\). The word \(1\) is reserved for the trivial point.
For every proper pair the first disagreement with 1 is exactly
\[
     \boxed{\nu_2(U-1)=\nu_2(V-1)=\nu_2(w-1)=2j,\qquad
                  j=\nu_2(A),\quad 2\le j<m/2.}               \tag{6}
\]
Indeed \(A,M-A\) have equal valuation, so
\(\nu_2(c(c-1))=2j\). The even one of \(c,c-1\) is positive and
at most \(M/2\). This gives \(1\le j<m/2\) and the equality of
the three valuations. If \(j=1\), the odd length is \(5\bmod8\),
using either \(D=A^2+c^2\) or
\(P-D=(M-A)^2+(c-1)^2\). But the odd length of a square chord
is a divisor of \(P\) times an odd square, hence \(1\bmod8\).
This proves (6).

On a composite \(P\), exactly \(2^{\omega(P)-2}\) shared words
leave 1 at the very first occupied bit. Indeed \(\nu_2(Y)=j+1\)
and the [dyadic band theorem](../05-knowledge/results/fermat_dyadic_triangle_bands_petersen_spin_20261209/README.md)
counts precisely this first band. The
[all-depth orientation sum](euler-fermat-all-depth-orientation-arctangent-clock.md)
therefore also counts the words still matching 1 to any given
binary precision, after allowing for the trivial point.

There is a second constraint on the *ordinary* digits.
Since \(X=2c-1\) and \(M(2A-M)\equiv2MA+1\bmod P\),
their combined signed binary length is at most that of \(A,c\)
plus two. By [the two-square bound](fermat-zero-product-compression.md#effective-numbers-from-the-original-records)
the two digits together need at least **26 signed powers** for
\(n\ge33\), and the growing block estimate there also applies.

At \(F_5\), \(M=65536\), the two odd lengths are
\(4187760625,\ 107227121\). Both end in the low word 10225,
whose first disagreement with 1 is bit 4. The primitive point
is \((20449,62264)\). Formula (3) gives the adjacent marks
\(683442533,683442534\).

**OPEN.** Equation (6) constrains the first disagreement of
a pair, with no assertion of a first pair. These are bits of the
two geometric lengths, distinct from the 28 low count bits at
\(n=33\).

## FINITE-EXACT controls

Run `python3 -B 04-computation/experiments/fermat_chord_pairs.py`.
The checker uses the complete prime components on \(F_3,\ldots,F_9\).
For each unordered proper split it constructs the two Gaussian
factors of \(1+iM\) of the prescribed norms and conjugates one.
It checks the resulting columns, digits, shared word, ternary
choice and exact match with the raw adjacent pairs. It also
scans all odd lengths directly at \(F_3,F_4\).
The first differing positions are \(4,4,4,6\) at \(F_5\) to \(F_8\),
then \(4,4,8\) at \(F_9\).

SHA-256 of checker and standard output, respectively

    fc0fdebc5635fe646532523080905c99eab224d0ea3aa40275b432449fca65f1
    1e165462f6c51811af58a7bc49223bc6f23011dba6890861523f2f3930e13991
