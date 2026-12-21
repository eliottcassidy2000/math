# The 52 affine tournaments form squares of sides six and four

**PROVED.** Label the five vertices by \(\mathbf F_5\), orient every
pair without ties, and identify boards under \(j\mapsto uj+v\), \(u\ne0\).
Write \(R\) for reversing all arrows. Among the 52 affine types,

* \(4^2\) are fixed by \(R\), parametrized by two centered binary patterns,
* \(6^2\) move under \(R\), parametrized by two nonzero patterns and a
  nonzero relative displacement.

The resulting squares give a fundamental domain of
\(\mathbf Z[\mathrm i]/(6+4\mathrm i)\). One operation on the binary
patterns squares to \(R\). It acts by transposition on the small square
and by the Gaussian quarter-turn about the cell center on the large
one. The distinction is necessary for matching reversal.

The six and four here are **derived from the affine types**. Their
ordered pair equals the two positive horizontal lengths of the
[diameter paths](tournament-five-petersen-double-cover.md) at 125.
In that primitive Gaussian family, lengths \(p,q\) force
\(a=p+q+1,\ b=p-q\), hence \(a=11,b=2\).
The [Walsh degree sum](tournament-five-gaussian-diameter-pairing.md)
equals the total area, and its deficit from five times the dimension
equals half the small square's area. We prove the arithmetic relations
below. The square coordinates depend on choices of phase and axes.
For an explicit change of basis between the affine functions and
the degree-indexed copies of invariant polynomials, see the
[cycle-flow construction](tournament-five-gaussian-cycle-basis.md).

## Affine normalization by one phase per midpoint

Let \(x_{ab}=1\) if \(a\) beats \(b\), and \(-1\) otherwise. In
\(\mathbf F_5\), set
\[
 X_j=x_{j-1/2,j+1/2},\quad Y_j=x_{j-1,j+1},\qquad
 z_j=(X_j+\mathrm i Y_j)/(1+\mathrm i)=\mathrm i^{w_j}.
\]
These ten comparisons use each unordered pair once, split into steps
one and two as in the [Petersen marking](tournament-five-petersen-circulation.md).
Translations shift the five phases. Relabeling \(j\mapsto2j\) sends
\((X_j,Y_j)\) to \((-Y_j,X_j)\) at \(2j\), so \(z'_{2j}=\mathrm i z_j\).
The product of the phases is multiplied by \(\mathrm i^5=\mathrm i\).
Thus exactly one of the four multipliers normalizes the product to one.
Two normalized boards represent the same affine type exactly when
related by translation.

We now have cyclic words \(w\) of length five in \(\mathbf Z/4\)
with sum zero, taken up to cyclic shift. This gives
\((4^4+4)/5=52\), since only the zero word is fixed by a nonzero shift.
Reversal of the arrows adds two to every digit. Restoring the product
by multiplying the labels by \(2^2=-1\) cancels these additions, so
\(R\) is reflection of the normalized word.

Represent \(w_j=a_j+2b_j\) in binary and replace the high bit by
\[
            c_j=b_j\mathbin{\oplus} (|a|/2\bmod2),
\]
where \(|a|\) counts the ones. The zero-sum condition says \(|a|\)
is even and \(\sum b_j=|a|/2\bmod2\). Adding a constant bit to
five places changes the parity by that bit. Therefore \(a,c\) are
arbitrary even binary words, modulo simultaneous translation. The
change is reversible and respects reflection.

## The two squares and the square root of reversal

An even binary word is zero or has a unique reflection center. For
weight two use the midpoint of its two ones, and for weight four the
missing position. Uniqueness follows because two distinct reflections
generate a nonzero translation. Write the type as

| Type | Support relative to the center |
|---:|:---|
| 0 | empty, no center needed |
| 1 | \(\{-1,1\}\) |
| 2 | \(\{-2,2\}\) |
| 3 | \(\{-2,-1,1,2\}\) |

Let \(r,s\) be the types of \(a,c\). A common center exists exactly
when at least one word vanishes or the two centers agree. Equivalently
the pair is fixed by reflection up to translation. There is one such
orbit for each \(r,s\), giving \(4^2\). Otherwise \(r,s\ne0\) and the
center of \(c\) minus the center of \(a\) is
\(\delta\in\mathbf F_5^\times\). The data \(r,s,\delta\) specify the orbit
uniquely, and \(R\) negates \(\delta\), giving \(3^2\cdot4=6^2\)
moving types.

Define \(S\) by swapping the two words and multiplying all their
site indices by \(-2\). This respects translation orbits and satisfies
\(S^2=R\). Put \(\sigma=(1\,2)\) on the type set and write
\((h,k)=(r,\sigma(s))\). The site multiplier interchanges types one
and two, so \(S\) interchanges \(h,k\) and takes \(\delta\) to
\(2\delta\) whenever defined.

* Place the fixed types at \((6+h,k)\). In these coordinates \(S\)
  transposes the two local coordinates.
* Assign signs \((+,+),(-,+),(-,-),(+,-)\) in that order to
  \(\delta=1,2,4,3\). For signs \((\epsilon,\eta)\) put a moving type at
  \[
         (5/2+\epsilon(h-1/2),\quad 5/2+\eta(k-1/2)).
  \]
  Here \(S\) acts by \((x,y)\mapsto(5-y,x)\), so \(R\) is the half-turn.

Consequently \(S\) has four fixed points, six two-cycles and nine
four-cycles. The square of this permutation has exactly the required
sixteen fixed points and eighteen pairs.

### The Gaussian quotient

The represented integer cells are
\[
 D=\{0,\ldots,5\}^2\ \cup\
   (\{6,\ldots,9\}\times\{0,\ldots,3\}).
\]
They give a complete representative system modulo the lattice with
basis \((6,4),(-4,6)\). Indeed any difference in \(D-D\) has squared
norm at most \(9^2+5^2=106\). Lattice norms are \(52(m^2+n^2)\),
leaving only the two basis vectors, their sum and difference, and
their negatives. None occur inside either square. From the big
square to the small one the first difference coordinate lies in
\([1,9]\) and the second in \([-5,3]\), excluding all candidates.
The index is 52.

The affine quarter-turn \(Q(z)=\mathrm iz+5\) rotates each square
about its own center modulo this lattice. On the small square the
integer formula \((9-y,x-6)\) differs from \((5-y,x)\) by the
lattice vector \((4,-6)\). Thus \(S\) agrees with \(Q\) on the large
square and uses a reflection on the small square. A single affine
half-turn \(z\mapsto-z+d\) on the Gaussian quotient can have at most
four fixed points because the kernel of multiplication by two has
size four. Indeed reducing \(x,y\) modulo two and \(x+5y\) modulo
thirteen identifies the quotient additively with
\(\mathbf F_2^2\times\mathbf F_{13}\), by the kernel and index.
In particular no identification can make \(Q^2\) equal reversal
on all 52 types.

## Why the Walsh deficit counts half the small square

Let \(H(t)\) count invariant Walsh modes of each degree under all
vertex permutations. For a permutation \(g\) of the five vertices,
let \(C\) run through its cycles on unordered pairs. Write \(s_C\)
for the sign accumulated on carrying a directed pair around \(C\).
The trace on square-free monomials gives
\[
 P_g(t)=\prod_C(1+s_Ct^{|C|}),\qquad
 H(t)=\frac1{120}\sum_g P_g(t).
\]
Indeed a fixed support consists of whole cycles. Its sign is the
product of their signs. Averaging gives the projection onto invariants.

Every even vertex cycle contributes exactly one negative factor,
on its antipodal pairs. These exhaust the negative factors since
swapping two endpoints by a common permutation power requires
them to be opposite on the same even cycle. If all factors are
positive then \(P'_g(1)=5P_g(1)\), since the cycle lengths sum to
ten. Two or more negative factors force both values to vanish.
For exactly one negative factor of length \(d\), with \(m\) factors
altogether, \(P'_g(1)=-d2^{m-1}\). The complete contributions to
\(120(5H(1)-H'(1))\) are

| Vertex cycles | Number | \(d\) | \(m\) | Contribution |
|:---|---:|---:|---:|---:|
| \(2,1,1,1\) | 10 | 1 | 7 | 640 |
| \(2,3\) | 20 | 1 | 3 | 80 |
| \(4,1\) | 30 | 2 | 3 | 240 |

The all-positive cases give \(120H(1)=1024+20\cdot16+24\cdot4\).
Hence \(H(1)=12\) and \(H'(1)=60-8=52\).

Reversal acts on degree \(d\) by \((-1)^d\). Thus \(H(-1)\)
counts unmarked self-converse classes. Every anti-automorphism on
five vertices is a double transposition. It has at most one fixed
vertex, even order since it reverses the board, and square of odd
order since tournament automorphisms have odd order. This rules out
a four-cycle. A permutation of type \(2,3\) has a transposition as its
cube, impossible since that cube also reverses the board. There are
15 double transpositions, and each admits \(2^6\) boards, one sign
per pair orbit. The two fixed pairs reverse direction and the other
four pair orbits have length two. Thus \(H(-1)=15\cdot64/120=8\).

Each such class has exactly **two** self-converse affine lifts.
On the six affine markings a double transposition fixes two points:
each marking stabilizer has five involutions \(j\mapsto -j+b\),
giving \(6\cdot5/15=2\) by conjugacy. For a fixed self-converse
tournament, affine lifts are marking orbits under its automorphism
group \(A\). Reversal acts on these orbits by any chosen
anti-automorphism \(\tau\). The number of fixed orbits is the trace
of \(\tau\) times the group-averaging projection, hence the average
of marking fixed-point counts over \(\tau A\), which is two.

In particular the numerical relations here are
\[
 5H(1)-H'(1)=H(-1)=\tfrac12\,4^2,\qquad
 H'(1)=6^2+4^2.
\]
This explains the fixed-point correction at five via explicit
cycle counts. The argument supplies no preferred individual edge of
an unmarked Walsh support.

## Reproduction

**FINITE-EXACT.** The [checker](../04-computation/experiments/tournament_five_gaussian_phase_squares.py)
independently compares the coordinates with all twenty affine
relabelings of all 1,024 tournaments. It verifies the Gaussian cells,
the square root of reversal, and the signed cycle polynomial over all
120 vertex permutations.

    python3 -B 04-computation/experiments/tournament_five_gaussian_phase_squares.py
    python3 -OB 04-computation/experiments/tournament_five_gaussian_phase_squares.py
