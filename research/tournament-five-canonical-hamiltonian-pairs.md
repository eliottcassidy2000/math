# Recovering the twelve missing Hamiltonian objects with pairs

**PROVED with a finite-exact symmetry test.** There is a direct
reversible code for the \(42+10\) correspondence. It uses the
orientation of the two pentagons and binary and ternary arithmetic.
It does not need a matching search. Its naturality depends on what
the input remembers.

* On the actual objects on one representative of each tournament,
  an injection to affine types invariant under arbitrary renamings
  is impossible. There are only **40** orbits of single objects.
* One root in each of the five symmetric representatives suffices
  to give a bijection with the roots transported under relabeling.
  Equivalently we can dispense with vertex names and use **ordered
  pairs** of objects in the same automorphism orbit. The first is
  then a reference for the second. This is a replacement of the
  source, not a canonical way to choose roots on symmetric boards.
* Both versions send the 42 opens to the rigid lifts and the ten
  cycles to the symmetric lifts. They commute with converse except
  at four inputs, the minimum possible. Swapping two pairs of
  outputs gives exact converse with four split violations, also
  sharp.

All order and sign conventions below are fixed independently of
the board labels. They specify one bijection among many. For
a construction preserving the actual five complementary arrows,
see [the minimum edit theorem](tournament-five-hamiltonian-affine-edits.md).
Here it is the binary and ternary coordinates we preserve. Neither
map preserves the underlying tournament class. Already the
transitive type has one path and six affine lifts.

## The right count without a choice of representatives

Take directed Hamiltonian paths whose end loses to their start,
and directed Hamiltonian cycles modulo choice of start, in
five-vertex tournaments. For a tournament \(T\) and such an
object \(P\), allow \(Q\) to be any image of \(P\) under
\(\operatorname{Aut}(T)\). Take \((T,P,Q)\) modulo all simultaneous
renamings. Reversal \(R\) reverses the arrows and both walks.

In the travel order of \(P\) the five successive comparisons are
\(11110\) for an open path and \(11111\) for a cycle, including
the return test. The complementary pentagon has word
\[
                    w_i=[P_i\to P_{i+2}],\qquad i\in\mathbb Z/5.
\]
The two step sets give a marking, one of the six vertices of
[the exceptional \(K_6\)](tournament-five-petersen-circulation.md).
For \(Q=P\) there are 32 arbitrary words for open paths and
eight cyclic necklaces for cycles. They specify the whole board
in the indicated order. For cycles take the least rotation of
the word when writing it down.

On any object orbit of size \(b\), the number of ordered pairs
up to simultaneous automorphisms is \(b\). Indeed the group is
trivial, cyclic of order three, or cyclic of order five, so the
stabilizer of one object fixes every object of that orbit. Once
the first object is fixed, all \(b\) possibilities for the second
remain. This proves directly that the
[unweighted totals 42 and 10](tournament-five-gaussian-ternary-ladder.md)
are counts of isomorphism classes of pairs.

Write \(h=0\) on the diagonal. On any other pair the automorphism
carrying \(P\) to \(Q\) is unique. For a cyclic triple let \(h=\pm1\)
according as it advances along the directed triple or backwards.
On the regular tournament use powers \(h=1,2,3,4\) of the directed
pentagon whose arcs each lie in one directed triangle. The other
pentagon's arcs each lie in two. Here are **all** additional pairs.

| Walk | Word | Nonzero \(h\) |
|---|---|---|
| Open | \(11000,10100,01100\) | \(+1,-1\) for each |
| Open | \(01011\) | \(1,2,3,4\) |
| Cycle | \(00101\) | \(+1,-1\) |

Indeed the three linear placements of a cyclic triple give the
first row, the regular five gives the second, and the strong
cyclic-triple expansion gives the last. Their orders and the
exhaustion of the five symmetric types follow from the
[marking count](tournament-five-gaussian-diameter-pairing.md).
The checker also enumerates all boards and pairs. This keeps
the twelve additional objects intrinsically, giving \(32+10\)
opens and \(8+2\) cycles. Reversal sends \(w_i\) to \(w_{2-i}\)
and \(h\) to \(-h\), with cyclic normalization where needed.

For the original unpaired problem, choose a root in the cyclic
triple or regular five of each symmetric representative. On a
free orbit take the unique \(P\) whose middle vertex in the
triple or regular open path is the root, and use the given walk
as \(Q\). On the other orbits take \(P=Q\). This is invertible
because the root determines a unique reference on every free
orbit. There are \(3^4\cdot5=405\) choices. Minimality in terms
of the free action of the product of the automorphism groups is
proved in the minimum edit theorem. With no root one can only
recover a walk relative to its partner. For example the five
regular open walks have one and the same unpaired isomorphism
type.

## How to read the output

Use the field model in the
[alternating module theorem](tournament-five-alternating-module.md).
Let \(\omega\) have order five in \(\mathbf F_{16}\), and
\(\tau=\omega+\omega^{-1}\), of order three in \(\mathbf F_4\).
An affine type is \([x,y]\) modulo multiplying both coordinates by
the same power of \(\omega\). If \(xy\ne0\), write it uniquely as
\[
        (a,b;d)=[\tau^a,\tau^b\omega^d],
        \quad a,b\in\mathbf F_3,\quad d\in\mathbf F_5 .
\]
On axes use a dash for zero field entry and \(d=0\).
Write \(A(j,0)=(j,-;0),\ A(j,1)=(-,j;0)\).
The zero pair is denoted \(Z\). To obtain tournament arrows from
these coordinates, invert the two even binary words as in the
linked theorem.

Converse \(D\) negates \(d\) and keeps both exponents. For
nonzero \(d\), precisely **one** exponent pair gives a symmetric
tournament. It equals
\[
      e_d=(2,1)\text{ for }d=\pm1,\qquad
      e_d=(0,2)\text{ for }d=\pm2.
\]
Indeed the quadratic test requires \(b-a=2\) and
\(\tau^{a+b}(\omega^d+\omega^{-d})=\tau\). Define
\(M(d,v)=(e_d+v;d)\). The 32 moving rigid targets are exactly
the four choices of \(d\ne0\) times the eight nonzero vectors
\(v\in\mathbf F_3^2\). The four moving symmetric targets have
\(v=0\). At \(d=0\) the symmetric targets are \(Z\), the
three with \(b-a=2\) and the two \(A(2,i)\). The remaining
ten are rigid.

## The open rule

On a diagonal open pair use the center bit \(c=w_1\) and
the two ordered wings \((w_0,w_2),(w_4,w_3)\). Reversal exchanges
the two entries in each wing. Let \(u,v\) be the two exclusive
ORs within the wings.

**At least one unequal wing.** Let \(i\) index the first unequal
wing and let \(k\) be its first bit. Read the other wing at
position \(k\), numbering from zero, and denote that bit by \(s\).
Output
\[
              M\big((-1)^k(1+c),\ (-1)^s(u,v)\big).
\]
This fills 24 targets. A nonzero binary direction gives three
of the four projective lines of \(\mathbf F_3^2\), omitting only
the line through \((1,-1)\). Inversion reads \(k,c\) from the
sign and magnitude of \(d\). Read \(u,v,s\) from the vector.
The first unequal wing starts with \(k\), and the other has
entry \(s\) at position \(k\). This determines the word.

**Two equal wings.** Take the triple \((w_0,w_4,c)\). If all
bits are \(r\), output \(A(0,r)\). Otherwise let \(r\) be the
majority and \(j=0,1,2\) the position of the minority. Output
\((j,j+r;0)\). This fills eight of the ten fixed rigid types,
with the displayed parameters recoverable from the output.

**Nondiagonal open pairs.** Fill the missing line and two axes
by the following rules.

| Word | Output |
|---|---|
| \(01011\) | \(M(h,(-1,1))\) |
| \(11000\) or \(01100\) | Set \(p=+1,-1\) respectively. Use \(M(h,(1,-1))\) if \(p=h\), otherwise \(M(2h,(1,-1))\). |
| \(10100\) | \(A(1,[h=-1])\) |

These are invertible since the two signs of the missing line
distinguish the first two rows and \(|d|\) in centered residues
records the comparison \(p=h\) in the second. This completes
\(24+8+4+4+2=42\).

## The cycle rule

For \(h=0\), let \(r\) be the majority bit in the necklace.
There are four possibilities up to rotation for each majority.

| Minority sites | Output |
|---|---|
| None | \(Z\) for \(r=0\), \((1,0;0)\) for \(r=1\) |
| One | \(A(2,r)\) |
| Two at distance two | \((2r,2r+2;0)\) |
| Two at distance one | \(M(2(-1)^r,0)\) |

Here the second argument zero in \(M\) means the zero vector.
For \(h\ne0\) use \(M(h,0)\). This fills the six fixed and four
moving symmetric targets once each. In particular the two
pentagons of the regular tournament go to the two lifts of that
same class. The distinction between step one and step two in the
minority pair uses the complementary pentagons. The table inverts
by reading the indicated axis, exponents or sign of \(d\).

## Exact costs of respecting the involutions

Denote this bijection by \(F\). Reversal fixes eight opens (the two
equal wings) and eight cycles (each necklace equals its reflection).
Converse fixes ten rigid and six symmetric types. In any map
respecting the split, the excess of two fixed points on each side
forces at least four failures of commutation. Here they are exactly
the two off-diagonal \(10100\) opens and the two diagonal cycles
with adjacent minority sites. For all other objects the formulas
give \(F R=D F\). For instance in the unequal-wing case both \(k\)
and the index of the bit read in the reflected other wing change,
so \(s\) stays fixed.

To commute with converse everywhere, postcompose \(F\) with
the two transpositions
\[
                 A(1,r)\longleftrightarrow M(2(-1)^r,0)
                 \quad(r=0,1).
\]
Now just four inputs cross the split. At least two fixed cycles
must go to rigid types in any commuting bijection, and two opens
must replace them. Thus both bounds are sharp.

### The closest square root preserving the two populations

The original phase operation \(S[x,y]=[y^8,x^8]\) has square
\(D\). It need not preserve the split. On the moving part it
acts by \(d\mapsto2d\) and \(L(a,b)=(-b,-a)\). The two special
exponents \(L(e_d)\) and \(e_{2d}\) are always different. After
applying \(S\), transpose just these two exponent pairs in the
destination. The result \(J\) still satisfies \(J^2=D\), since
\(L^2=1\) and conjugating one correction by \(L\) gives exactly
the next correction. It preserves the split and changes two
images per nonzero \(d\).

At \(d=0\) retain \(S\) except on the axes, where we use
\(J A(j,r)=A(j,1-r)\). This changes four more images. Thus
the **minimum** number of changed images is twelve, since all
twelve original images crossed the split. The action on pairs
obtained by transporting \(J\) through \(F\) squares to ordinary
reversal away from the four failures above. Here the square root
acts on the affine types. The raw multiplier on vertex names
acts trivially after taking affine orbits.

## The ternary extension

Retain an ordered suffix in \(\{-1,0,1\}^j\) recording the starts
in the \(j\) marked triangles of the
[Chan–Pak construction](tournament-five-chan-pak-odd-cycles.md).
Negate it on reversal and on converse. This is the product action
on starts. The cyclic identification is made only on the initial
five-name block. We make no inference that the entire concatenated
path closes. Each side has \(52\cdot3^j\) elements.

Leave the suffix unchanged in the bijection. For first nonzero
digit positive use \(F\), for negative use \(D F R\), and at
the all-zero suffix use either of the two base bijections.
Opposite nonzero suffixes now commute with converse and respect
the split. Only the zero suffix has fixed points, so the same
lower bounds of four still apply and are attained. If compatibility
with deleting the last digit is also imposed at *every* level,
every failure at the base forces failures on its entire descendant
set by projection. Using the same base map on each suffix attains
the sharp \(4\cdot3^j\) bound. This statement concerns the
exception count for the selected constraint.

## Replay

The [checker](../04-computation/experiments/tournament_five_canonical_hamiltonian_pairs.py)
uses the [field arithmetic](../04-computation/experiments/tournament_five_alternating_module.py).
It enumerates all boards, acts by all 120 renamings on the pairs,
decodes the outputs, tests stabilizer orders directly, checks the
independent inverse and the twelve changes to \(S\), and checks
both suffix rules through depth four. The proofs above cover all depths.

    python3 -B 04-computation/experiments/tournament_five_canonical_hamiltonian_pairs.py
    python3 -OB 04-computation/experiments/tournament_five_canonical_hamiltonian_pairs.py
