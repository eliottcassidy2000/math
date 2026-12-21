# Diameter paths and two-point fibers over the six affine markings

**PROVED.** There is a structural reason for a twelve on the path
side. In a family of Gaussian Petersen graphs the diameter equals
the number of automorphism orbits of directed diameter geodesics.
At \(G(125,57)\) these orbits come in two groups of seven and five.
The twelve five-vertex tournament classes, the twelve individual
pentagons above the six affine markings and the twelve path orbits
have different natural symmetry actions. We determine precisely
which identifications this prevents.

## Why the number of path types equals the diameter

Take coprime integers \(a>b>0\) of opposite parity with
\(a\ge7,\ a-b\ge3\). Put
\[
 n=a^2+b^2,\quad k=-a/b\bmod n,\quad
 p=(a+b-1)/2,\quad q=(a-b-1)/2 .
\]
In \(G(n,k)\) the outer and inner shores have steps \(1,k\)
respectively, with a spoke at each index. By a directed geodesic we
mean a shortest path with the order of its vertices retained. The
graph itself is undirected. Then
\[
 \boxed{\ \#\{\text{directed diameter paths}\}/
                   |\operatorname{Aut}G(n,k)|=(p+1)+(q+1)=a+1
                   =\operatorname{diam}G(n,k)\ } .                 \tag{1}
\]
The action on these paths is free, so the ratio really counts orbits.

### A single quarter-turn orbit of farthest sites

Recall the [Gaussian square](shannon-125-self-dual-petersen-lee-diameter-12.md).
The map \((x,y)\mapsto x+ky\bmod n\) has kernel with basis
\(v_1=(a,b), v_2=(-b,a)\), since both map to zero and the determinant
is \(n\). The Lee distance of a residue is the least \(|x|+|y|\) in
its fiber. The centered fundamental square has Lee norm bounded by
\(a\), attained only at its half-integral corners. Hence every
integer residue has Lee distance at most \(a-1\).

Set \(t=p-kq\), so \(2t=k-1\bmod n\) by the kernel identities.
We first prove that \((p,-q)\) is the unique shortest representative
of \(t\). If \(z\) represents \(t\) and \(\|z\|_1\le a-1\), write
\[
       2z=(-1,1)+u v_1+v v_2 .
\]
Both \(u,v\) are odd because the basis modulo two is a permutation
matrix. Orthogonality gives
\[
     \sqrt{n(u^2+v^2)}\le 2(a-1)+\sqrt2<2\sqrt n .
\]
Thus \(u,v=\pm1\). Each of the four square corners has Lee norm \(a\).
The displacement \((-1,1)/2\) lowers it by one only at the corner
with first coordinate positive and second negative. Thus \(z=(p,-q)\).
Rotation by a quarter-turn induces multiplication by \(k\), giving
four distinct farthest residues \(t,kt,-t,-kt\).

For exhaustion choose a representative in the centered square of
any farthest residue. Rotate into \(x\ge0,\ y\le0\). Then
\(x-y=a-1\) and \(|x|,|y|\le(a+b)/2<a\).
If \(x<b\), adding \(v_2\) yields Lee norm \(b+1<a-1\).
Otherwise subtracting \(v_1\) and adding \(v_2\) separately give
\[
     a+b-x-y\ge a-1,\qquad a-b+x+y\ge a-1 .
\]
Thus \(|x+y-b|\le1\). Parity forces \(x+y=b\), giving exactly
\((p,-q)\). This explains why no other slope contributes in (1).

### Excluding direct horizontal ties

For either \(t\) or \(kt\), a shortest signed cyclic representative
\(h\) has \(|h|\ge a\) because the unique shortest lattice vector in
its fiber has two nonzero coordinates. Also \(n\mid h^2+(h+1)^2\)
since \(2t+1=k\) and \(2kt+1=-k\) modulo \(n\). If \(|h|\le a+1\),
\[
 n<a^2+(a-1)^2\le h^2+(h+1)^2
      \le(a+1)^2+(a+2)^2<3n .
\]
The last inequality uses \(a\ge7,\ b\ge1\). An odd multiple of
\(n\) cannot lie strictly between \(n\) and \(3n\). Thus the
direct cyclic distance exceeds \(a+1\) for all four residues.

Starting on the outer shore, going to the inner shore costs Lee
distance plus one. Returning to the outer shore costs the lesser
of direct cyclic distance and Lee distance plus two. Indeed all
horizontal steps commute in the index group and can be collected
into runs. Hence exactly the four farthest residues on the same
shore attain distance \(a+1\). For \(t\) a shortest route must
use two spokes and split the \(p\) outer advances around the
\(q\) inner retreats. There are \(p+1\) split points. For \(kt\)
the horizontal counts exchange, giving \(q+1\) splits. The negative
endpoints give the reflected paths.

### Full automorphisms

Every nonzero lattice vector has Euclidean norm at least
\(\sqrt n>6\). A two-spoke simple cycle of length at most eight
would give such a vector of Lee norm at most six. A simple cycle
without spokes has length \(n\), and four or more spokes need at
least as many horizontal edges. Thus the eight-cycles are exactly
the commuting squares. Indeed with four spokes and four horizontal
edges the total signed step counts form a lattice vector of norm
at most four, so these counts are zero. The two steps on each
shore cancel. There are \(n\) squares, indexed by the translates
of \(0,1,1+k,k\). Every spoke lies in four and every horizontal
edge in two.

Consequently every automorphism preserves the spokes, inducing
the same permutation of indices on both shores. From the outer
cycle this is \(i\mapsto\pm i+c\) when preserving the shores or
\(i\mapsto\pm ki+c\) when swapping them. All work because
\(k^2=-1\bmod n\). The action is transitive on vertices. The
stabilizer of outer zero has just identity and negation of the
index. Negation pairs opposite endpoints and fixes no directed
diameter path. Every orbit therefore has exactly one representative
from outer zero ending at \(t\) or \(kt\), proving (1).

At \(a=11,b=2\), \(p=6,q=4\), in agreement with the
[diameter query census](tournament-five-petersen-diameter.md).
Reversing travel and then normalizing the start and endpoint sends
a split \(j\) to \(p-j\) or \(q-j\), respectively. This involution
on twelve orbits has two fixed points and five pairs. There are
seven path types if direction of travel is forgotten.

**FINITE-EXACT boundary.** Dropping \(a-b\ge3\) can break (1).
At \(a=7,b=6,n=85,k=13\) the Lee radius is six with 24 farthest
sites. There are 20 farthest endpoints and 82 shortest paths to
them from outer zero on the cubic graph. The same automorphism
argument gives 41 directed path orbits at diameter eight.

## All equivariant pairs of sheets over the six markings

The [six affine markings](tournament-five-petersen-circulation.md)
are the bijections of the five tournament names with \(\mathbb F_5\)
modulo \(i\mapsto ui+v,\ u\ne0\). Equivalently they are the six
choices of complementary pentagons in \(K_5\). The marking specifies
the two step sets of sizes one and two up to signs and interchange.
Each pentagon has dihedral stabilizer of order ten. Allowing its
complement as well gives the affine stabilizer \(F\) of order twenty.
The markings form the vertices of \(K_6\), where an edge corresponds
to the unique quadrangle shared by the two markings.

Consider any twelve-element set with an \(S_5\)-action and an
equivariant projection onto these six markings, two elements above
each. Here a two-point fiber is just a choice between two objects,
with no extra graph-cover assumption.

**PROVED.** Up to equivariant isomorphism over the markings, the
possibilities are exactly

* two separate copies of the six markings, or
* the twelve individual unoriented Hamilton cycles of \(K_5\),
  paired by complementation.

Indeed the stabilizer \(F\) of one marking acts on its two-element
fiber by a homomorphism \(F\to C_2\). This determines the entire
action by transport to every marking. A translation of order five
acts trivially. The remaining multiplier group is cyclic of order
four, with exactly one nontrivial homomorphism to \(C_2\). Its
kernel in \(F\) is the dihedral group of order ten. The choice of
one of the two complementary cycles realizes this nontrivial case.
It distinguishes the two shores before their exchange by the
Gaussian quarter-turn.

At \(125\), the quarter-turn reduces to \(g:i\mapsto2i\) modulo
five, a four-cycle with one fixed point. Each affine stabilizer
contains ten four-cycles and five double transpositions. By counting
incidences using the 30 and 15 such permutations of five names,
respectively, both \(g\) and \(g^2\) fix exactly two markings.
In the nontrivial cover \(g\) exchanges sheets at both fixed
markings because a pentagon has no symmetry of order four.
Writing cycle lengths with multiplicities gives

| Objects | \(g\) | \(g^2\) |
|---|---|---|
| Six affine markings | \(1^2\,4\) | \(1^2\,2^2\) |
| Two separate copies | \(1^4\,4^2\) | \(1^4\,2^4\) |
| Twelve individual pentagons | \(2^2\,4^2\) | \(1^4\,2^4\) |

The full \(S_5\) requirement matters. With only \(A_5\), one may use
one of the two conjugacy classes of five-cycles in \(A_5\).
Its twelve members are oriented cycles. The inverse pair in each
cyclic subgroup gives one marking, since inversion is a double
transposition on the names whereas squaring a generator is
implemented by an odd permutation. This transitive \(A_5\)-set
cannot arise by restricting either \(S_5\)-action above. The
nontrivial \(S_5\) cover splits upon restriction because the
pentagon stabilizer consists entirely of even permutations.

There is a further distinction from the
[twelve regular Petersen switching gauges](shannon-petersen-regular-gauge-twelve-simplex-frames-rook-read-budget.md).
In the two-subset model those are the unchanged gauge, five star
switches and six complementary pairs of pentagons, up to global
sign. Here an induced Petersen pentagon amounts to five edges of
\(K_5\) forming a pentagon, since disjointness and intersection
graphs on these five edges are complementary five-cycles. More
explicitly each edge meets exactly two others and no three share
a vertex, giving a five-cycle on the five names. Thus these gauge
orbits under \(S_5\) have sizes \(1+5+6\). The fixed gauge precludes
an equivariant projection to the transitive six markings. The
single permutation \(g\) on the gauges still has type \(1^4\,4^2\),
so seeing that type alone would miss the obstruction.

## What these actions let us compare

Relabeling acts trivially on tournament **isomorphism classes**.
Similarly the Gaussian rotation is already factored out on
automorphism orbits of paths. Neither set with these induced actions
can project equivariantly onto the six markings. Even asking only
for the half-turn on a twelve-element cover to realize the obvious
reversals fails.

| Involution on twelve objects | Fixed | Exchanged pairs |
|---|---:|---:|
| Half-turn on either \(S_5\)-equivariant two-point cover | 4 | 4 |
| Reversal of travel on directed path orbits at 125 | 2 | 5 |
| Reversal of every arc on tournament classes | 8 | 2 |

The final row is a **FINITE-EXACT** enumeration. Thus no bijection
intertwines any two of these specific involutions. This does not
exclude comparisons using extra markings, a different operation,
or the [actual tournament readings along paths](tournament-five-petersen-diameter.md).

## Reproduction

The [checker](../04-computation/experiments/tournament_five_petersen_double_cover.py)
tests all \(1,024\) labeled tournaments under all relabelings,
all twelve pentagons, all 512 sign gauges modulo global sign, and
both homomorphisms on the affine stabilizer. For each of the 168
allowed pairs \(7\le a\le31\) it runs breadth-first searches
from zero on both the Lee and cubic graphs, counting shortest
paths and checking all four endpoint multiplicities. It also
enumerates the Lee boundary vectors and tests the excluded
\((7,6)\) case.

    python3 -B 04-computation/experiments/tournament_five_petersen_double_cover.py
    python3 -OB 04-computation/experiments/tournament_five_petersen_double_cover.py
