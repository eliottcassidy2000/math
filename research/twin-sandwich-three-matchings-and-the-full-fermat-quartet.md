# Three matchings of the sandwich endpoints and the full Fermat quartet

**PROVED.** The four noncentral endpoints of the
[slab and tournament construction](twin-sandwich-slab-deletion.md)
carry three different pairings. Each has a distinguished prime at
which its diagram group becomes exactly the projective symmetry of
the quartet. The three primes are \(5,7,17\). A separate continuation
of the first case to Fermat numbers distinguishes the four named
points from the full set of fourth roots. This distinction recovers
the previous [adjacent-pair count](fermat-adjacent-marks.md).

## A centered reading of the actual sandwich products

The raw registries of the fourth layers are \(2,1,2\bmod3\).
To read a signed slot, use the actual product \(P(m)=(m-1)(m+1)\)
and its contrast with the cubic center 4. For \(m=4\cdot 2^j\),
\[
 q_j=\frac53\frac{P(m)-P(4)}{P(m)+P(4)+2}
     =\frac53\frac{4^j-1}{4^j+1}.
\]
The expression on the right extends to every \(j\in\mathbb Z\)
as a rational number integral at 3. This is the even-time reading
of the [projective odometer](../05-knowledge/results/twin_sandwich_27_projective_odometer_20261206/README.md),
rescaled by \(-5/3\). It gives exactly \(-1,0,1\) on \(2,4,8\).
Duality \(m\mapsto16/m\) now becomes negation. In fact
\[
  \nu_3(q_i-q_j)=\nu_3(i-j)\quad (i\ne j),\qquad
  q_j\equiv j+9\left\lfloor\frac{j+1}{3}\right\rfloor\bmod27 .
\]
For the first identity subtract and use
\(\nu_3(4^l-1)=1+\nu_3(l)\) for \(l\ne0\), by cubing from 4.
For the second, direct substitution gives
\[
 q_{j+1}-q_j-1=\frac{-9q_j(q_j+1)}{25+9q_j}.
\]
This first gives \(q_j=j\bmod9\) in both time directions.
Modulo 27 the extra step is 9 exactly for \(j=1\bmod3\).
The floor counts those steps with the correct sign at negative times.

On the formal five-slot extension the values are
\(-25/17,-1,0,1,25/17\). The first nonlinear deviation modulo 27
thus occurs precisely on the new outer pair. Modulo three the
reading groups slots by equal centered residue. This gives a
different partition from merely asking which side of 0 the slot
lies on. The extension includes \(m=1\) at \(j=-2\), outside
the positive even carrier. The actual five positive odd **endpoints**
in the following construction avoid this boundary.

## Which order-eight group appears?

Put \(z=(L-5)/2\) for the ordered endpoints \(L=1,3,7,9\).
Suppress the center 5 for this calculation. On
\(z=-2,-1,1,2\) the involutions are
\[
     J:z\mapsto-z,\qquad S:z\mapsto2/z,\qquad R:z\mapsto-2/z.
\]
They generate the regular Klein four group. The three matchings are
\(J\) for converse, \(S\) for the two outer sandwiches and \(R\)
for equal registry \(L+1\bmod3\). A matching alone has stabilizer
\(D_8\) of order eight in \(S_4\). Any two distinguished matchings
have common stabilizer precisely this regular Klein group. The
projective actions of \(S,R\) exchange 0 and infinity, so appending
a fixed fifth label abstractly and requiring a projectivity to fix
the physical center are different operations.

The [Catalan cross-ratio note](hardy_catalan_cross_ratio_twin_sandwich_rule90_20261214.md)
found \(\lambda=9/8\) and distinguished the reductions at
\(5,7,17\). Here is the particular matching selected at each one.
For every prime \(p>3\) all four entries are distinct. A permutation
comes from a projective transformation over \(\mathbb F_p\) exactly
when it preserves the ordered cross-ratio, since three distinct
images determine the transformation. Swapping one matched pair
has the following effect.

| Matching of \(L\)'s | Transposition on slots numbered 1 through 4 | New ratio | Equality test | Prime \(p>3\) |
|---|---|---|---|---:|
| \(J\), \(19\mid37\) | \((1\,4)\) | \(1-\lambda\) | \(2\cdot9-8=10\) | 5 |
| \(R\), \(17\mid39\) | \((1\,3)\) | \(\lambda/(\lambda-1)\) | \(9-2\cdot8=-7\) | 7 |
| \(S\), \(13\mid79\) | \((1\,2)\) | \(1/\lambda\) | \(9+8=17\) | 17 |

The shorthand \(19\) denotes the pair \(\{1,9\}\), and likewise
in the other rows. The order-three transformations fix the ratio
exactly at \(\lambda^2-\lambda+1=73/64=0\).
The permutation action on the three matchings is onto \(S_3\)
with the Klein group as kernel. Thus each row gives exactly the
corresponding matching's \(D_8\). At 73 the group is \(A_4\),
and at all other primes above 3 it is the Klein group. Over
\(\mathbb Q\) it is also the Klein group.
At 5 the four points exhaust \(\mathbb F_5^\times\), and
\(z\mapsto uz,u/z\) with nonzero \(u\) give all eight maps.
If the physical pin 0 must be fixed, only the four scalings remain
there. At 7 and 17 the pin stabilizer has order two. Indeed
the other double transpositions exchange the pin with infinity.
Every four-cycle in the matching stabilizer squares to its central
matching, which here is \(R\) or \(S\). A transposition would
fix the pin and two distinct flank points, also impossible.

## From the diagram loop to the old Pascal masks

Let \(n\ge1,\ a=2^{2^{n-1}},\ P=F_n=a^2+1,\ r=\omega(P)\)
and \(A=\mathbb Z/P\). Use projectivities given by invertible
two-by-two matrices modulo unit scalars, on the projective line
over \(A\). Distinguish
\[
   Q=\{-a,-1,1,a\},\qquad X=\{z\in A:z^4=1\}.
\]
At \(n=1\) the first set is literally the preceding quartet in
characteristic five. The [Berggren harmonic calculation](berggren-harmonic-tetrahedron-first-split-at-five-and-platonic-duality.md)
retains the square root of \(-1\) even at a composite width.

**Theorem.** The setwise projective stabilizers of \(Q,X\) are
respectively the diagonal \(D_8\) and the product \(G=D_8^r\).
Moreover
\[
      |Z(G)|=2^r,\quad
      |\operatorname{Aut}G|=8^r r!\,4^{r(r-1)} .
\]
For \(n\ge3\), the number \(C\) of adjacent pairs in the original
fixed-square word at 1 and 27 satisfies
\[
          C=|Z(G)|/2-1=[G:\operatorname{Stab}(Q)]^{1/3}-1.
\]
In particular a **strict increase of order** at the first ordinary
automorphism step of the full stabilizer is equivalent to a failed
first mask in the [growing precision range](fermat-mask-at-one.md).
The four named roots alone give the abstract loop even at composites.

**Proof.** At every prime power \(p^e\parallel P\) the four named
points have unit differences, because \(a^2=-1\), \(p\) is odd
and \(a\) cannot reduce to \(\pm1\). Also \(p\ge5\). These exhaust
the roots modulo \(p\) by degree and lift uniquely through powers
of \(p\) by the unit derivative \(4z^3\). The ratio
\((a+1)^2/(4a)=1/2\) is harmonic. The residue-field stabilizer has
order eight by the same three transposition tests. Its eight
symmetries lift by \(z\mapsto uz,u/z\) for \(u\in Q\).
There are no more since a projectivity fixing three points with
unit differences is trivial. One can send them to \(0,1,\infty\)
using the cross-ratio map and solve the three fixed-point equations.
Under the Chinese remainder map both the matrices and unit scalars
split, \(X\) is the full Cartesian product, and \(Q\) consists of
the four constant labels. Stabilizing the latter requires exactly
the same permutation on each coordinate.

The center of a single \(D_8\) acts by \(\pm z\). Thus the product
center consists of \(z\mapsto uz\) with \(u^2=1\bmod P\).
Identify opposite multipliers by the global converse. The trivial
class is \(\{\pm1\}\). Every other class has a unique odd
representative \(1<u<P\) and gives the two consecutive marks
\((u-1)/2,(u+1)/2\). This is the bijection in
[the adjacent-pair theorem](fermat-adjacent-marks.md#consecutive-marks-and-the-collatz-step),
so the asserted counts follow.

For the automorphism formula write \(V=G/Z(G)\cong\mathbb F_2^{2r}\).
The commutator pairing takes values in the characteristic center.
Composing it with a linear functional on the center gives a form
of rank twice the number of selected factors, since each factor
has a nondegenerate two-dimensional pairing. Automorphisms must
therefore permute the rank-two coordinate functionals. Undo that
permutation. Each factor plane in \(V\) is now invariant, being
the intersection of the radicals of all other coordinate forms.
Hence each diagonal map on \(D_8\) is an automorphism (invertible
on center and quotient), and every off-diagonal map has image in
the center. Such a homomorphism factors through the four-element
abelianization, giving four choices. These choices are independent
because the off-diagonal images are central and kill the centers.
Every resulting map is invertible on center and quotient, hence
on the group. There are eight automorphisms on each diagonal,
from the two images of the quarter turn and four reflection choices.
This gives the formula.

**Boundary.** At \(F_5\), \(r=2\), the named quartet still has
eight symmetries, the full set has 64, and there is one adjacent
pair. Nothing above forces the full set to be larger than the
quartet for every \(n\ge33\). That assertion remains **OPEN**.

## FINITE-EXACT controls

The [checker](../04-computation/experiments/twin_sandwich_projective_marks.py)
tests the signed reading at \(-96\le j\le96\), all 24 permutations
at every prime \(5\le p\le501\), and independently all projective
matrices at \(5,7,11,17\). It checks the named ratio, eight
permutations and the bijection with actual adjacent starts over
the complete supplied decompositions at \(F_1,\ldots,F_9\).

    python3 -B 04-computation/experiments/twin_sandwich_projective_marks.py
    python3 -OB 04-computation/experiments/twin_sandwich_projective_marks.py

Matching standard output

    signed steps -96..96 ['-25/17', '-1', '0', '1', '25/17']
    p, unpinned, pin fixed 5 8 4
    p, unpinned, pin fixed 7 8 2
    p, unpinned, pin fixed 11 4 2
    p, unpinned, pin fixed 17 8 2
    p=73 12
    F 1 center size, pairs 2 0
    F 2 center size, pairs 2 0
    F 3 center size, pairs 2 0
    F 4 center size, pairs 2 0
    F 5 center size, pairs 4 1
    F 6 center size, pairs 4 1
    F 7 center size, pairs 4 1
    F 8 center size, pairs 4 1
    F 9 center size, pairs 8 3

SHA-256 of source and output, respectively

    45ef2756075a14b934a452808d8d17cc55e1a9507a27cc589494f073500b65cf
    3df83f0f4ffc0c43119b1322deaef6626fa3b10e55fd854986b51a7ef927b344
