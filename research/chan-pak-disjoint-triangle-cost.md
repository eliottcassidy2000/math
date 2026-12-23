# Disjoint triangle costs in the Chan–Pak spectrum

**PROVED.** Let \(H=H(T)\) count directed Hamiltonian paths,
\(I_T(t)=\sum_{k\ge0}\alpha_k t^k\) count packings of directed
odd cycles by number of cycles, and \(D=I_T(3)-(3H-1)/2\).
Cycles have length at least three, up to rotation, and are disjoint
on vertices. The empty packing contributes one. Write
\[
 P(X,L)=\#\{h\le X:\text{some }T\text{ has }H(T)=h,\ 0<D(T)\le L\}.
\]
Then for \(X,L\ge2\) and an absolute constant \(C\),
\[
             P(X,L)\ll (1+L)^{16/7}(1+\log X)^C.
\]
In particular the upper bound for realizations of **either**
zero or small positive defect in the
[intersecting triangle theorem](chan-pak-intersecting-triangle-cores.md)
extends from the exponent \(1/7\) to **\(7/16\)**. For any
fixed \(0<\epsilon<7/16\), at least a lower proportion
\(1-\log_e 2\) of the odd integers up to \(X\) have no realization
with \(D\le X^{7/16-\epsilon}\). For \(0<D\le X^{1/8}\)
the positive part alone covers at most
\(O(X^{2/7}(1+\log X)^C)\) targets.

**PROVED with a finite-exact base.** The first positive layer,
\(D=3\), has an explicit spectrum below. It misses the **whole**
ladder \(7\cdot3^j\), including the attainable ordinary counts
\(j\ge2\). At the base of this layer two separate triangles give
nine paths on six vertices, one above eight. The [count 23](chan-pak-five-adic-square-ladder.md) has
witnesses on both layers \(D=0,3\), so the ordinary count alone
cannot recover the layer.

These are constraints on a construction of the
[Chan–Pak conjecture, §6.5](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17).
The question of realizing every odd value except 7 and 21 is
**OPEN** here. The anchor is the integer path count. The independent
checks are the cost of recovering a single cycle from a deletion
and the number of freely writable bits on a transitive exterior.

## First positive layer

We use the [odd-cycle formula](tournament-lyndon-even-graph-primitives.md)
\(H=I_T(2)\). Then
\[
 D=\sum_{k\ge2}(3^k-3\cdot2^{k-1})\alpha_k .
\]
It vanishes exactly when no two directed triangles are disjoint,
since every directed cycle contains a triangle on its vertices.
The first positive coefficient is three. In fact \(D=3\) if and
only if there is a unique unordered pair of disjoint directed
triangles \(A,B\). Necessity follows by the formula. For sufficiency,
any two disjoint odd cycles must contain this pair of triangles.
Deleting \(A\) leaves \(B\) as the only triangle. Every vertex of
a directed cycle in a tournament belongs to some triangle on that
cycle's vertices. Indeed in the induced strong tournament the
vertex has an out-neighbor beating an in-neighbor, or the
out-neighbors could never return. Hence \(B\) is the only
cycle in this deletion, and likewise in the other deletion.
There cannot be any other packing of at least two cycles.

Outside \(A,B\), the vertices form a transitive order. Each compares
uniformly with each triangle, since mixed comparisons create a new
triangle disjoint from the other one. The winning exterior segment
against either triangle is initial by the same argument. Discard
the exterior vertices beating both or losing to both as transitive
padding. Exchange the names \(A,B\) if needed. What remains is
one transitive block \(Y\) of size \(r\), with
\(A\to Y\to B\). Let \(m\) count arcs from \(A\) to \(B\).

For fixed labeled directed triangles there are just \(2^9\)
possible cross matrices. Test uniqueness of the disjoint pair for
\(r=0,1,2\). This suffices for every size, since any additional
triangle contains at most one vertex of \(Y\). Here are the results,
with no division by automorphisms.

| Exterior | Surviving matrices | Ordinary counts |
|---|---:|---|
| \(r=0\) | 272 | \(9,17,23,27,29,31,33,37,43,45\) |
| \(r=1\) only, \(m=0\) | 1 | \(99\) |
| \(r\ge1,\ m=6\) | 6 | \(27\cdot2^r+3\) |
| \(r\ge1,\ m=7\) | 18 | \(18\cdot2^r+7\) |
| \(r\ge1,\ m=8\) | 9 | \(9\cdot2^r+9\) |
| \(r\ge1,\ m=9\) | 1 | \(9\) |

For the infinite rows, a cycle cannot visit the block in two
separate runs. Each of two intervening outside stretches would
close using its own vertex of \(Y\), giving another disjoint pair
of cycles. Thus from the one-vertex block one substitutes any
nonempty increasing subset, with \(2^{r-1}\) odd and
\(2^{r-1}-1\) positive even choices. The number of odd cycles,
hence also \(H=5+2\alpha_1\), is affine in \(2^r\) for \(r\ge1\).
The two direct evaluations determine the displayed laws.

The finite rows miss the ladder. The \(m=6\) counts have
three-adic valuation one and exceed 21. The \(m=7\) counts
are one modulo three and exceed seven. The \(m=8\) counts
are prime to seven since powers of two modulo seven never
equal minus one. Together with the preceding zero-defect
classification this shows \(D\ge6\) at every attained rung
where the one-apex inverse fails. For example this holds at
\(j=3\), although the ordinary target 189 is realized by joining
a triangle to a 63-path tournament.

## The nine cross bits and the five Walsh torsion factors

There is an additive model for precisely these \(2^9\) binary
matrices using all the Smith entries from the
[normalized connected Walsh theorem](tournament-lyndon-even-graph-primitives.md).
Mark a start in each triangle and number its vertices forward
\(0,1,2\). Introduce one integer generator \(z_{ij}\) per cross
bit, with relations
\[
             2z_{ij}=z_{i+1,j+1},
\]
where a site past the boundary is zero. Each diagonal contributes
one cyclic group of order two raised to its length. In fact the
first generator produces all the others by doubling, and reading
the diagonal bits from the first site as least significant
identifies that group with the residues modulo \(2^{\text{length}}\).
The five lengths are \(1,2,3,2,1\), giving exactly
\[
               C_2^2\times C_4^2\times C_8 .
\]
Thus every cross matrix is a unique binary representative of this
group, which is isomorphic to the normalized Walsh cokernel.
The successive quotients by doubling have binary dimensions
\(9-4=5,\ 4-1=3,\ 1-0=1\), the differences of successive
squares. The order-eight factor comes from the long diagonal.
The isomorphism to the Walsh presentation requires a choice of
Smith basis. This argument identifies the group including its
filtration, without identifying a preferred Walsh generator with
a given cross edge. Ordinary bitwise XOR would give exponent two.

A centered quarter-turn sends \((i,j)\) to \((j,2-i)\).
It transports the displayed relations to carries in direction
\((1,-1)\), giving an isomorphism to the rotated presentation.
It does not preserve the original doubling operator. For example
the upper left corner has order eight in the original presentation
while its image in the same presentation has order two.

Keeping the two within-triangle cycles fixed, apply the quarter-turn
to the **bits**. The test for \(D=3\) and its ordinary counts in
the surviving cases are invariant for every \(r\ge1\). Indeed
check the two cross-mask sets for \(r=1,2\) directly, then use
the classification and the preserved number \(m\). At \(r=0\)
only 104 of the 272 successful matrices remain successful.
For example masks 10 and 34 are related by a quarter-turn and
give opposite outcomes, with bit \(3i+j\) indicating \(A_i\to B_j\).
So the positive-length block is essential to this symmetry.
The operation on masks does not assert a relabeling of the board.

A tempting count-only explanation fails here. The 180-degree
rotation of the nine squares has five orbits, hence fixes 32
matrices. Its binary matrix orbits also number
\((512+32)/2=272\). However only 20 of the 32 fixed matrices
satisfy the zero-exterior test, so those 272 survivors cannot
serve as orbit representatives of that rotation.

## A cycle can pay for one remaining path

For the general positive-defect bound, remove all singleton
strong components since these have no effect on \(I_T\). Use
\(n\) for the remaining order. Choose a maximum family of \(q\)
disjoint triangles, \(q\ge2\). Set
\[
              M=1+D,\qquad l=\log_2 M .
\]
For **every** directed triangle \(A\),
\[
                 I_{T-A}(3)\le M.
\]
Indeed adjoining \(A\) to nonempty \(k\)-packings gives distinct
\((k+1)\)-packings and \(3^{k+1}-3\cdot2^k\ge3^k\) for \(k\ge1\).

The part of \(H\) from packings of size at least two is at most
\(4D/3\). For a *single* odd cycle, find a triangle \(A\)
whose removal leaves just one directed path in the cyclic order,
possibly after one shortcut. If some three consecutive vertices
are a triangle, remove them directly. This includes the empty
path when the entire cycle is the triangle. Otherwise every
vertex can be bypassed by an arc from its predecessor to its
successor. Some edge \(u\to v\) of the cycle has nondecreasing
outdegree in \(T\). It lies in a triangle \(u\to v\to w\to u\)
since otherwise \(u\) beats all out-neighbors of \(v\) as
well as \(v\). If \(w\) is on the cycle, bypass it. Removing
the adjacent pair \(u,v\) now leaves a directed path. Record
the triangle in order, the case, and the position of \(w\) if
needed. Together with the path this recovers the cycle.

The surviving path need **not** span \(R=T-A\). The exact sum
over all vertex sets of paths of \(R\), including the empty
path, is
\[
 \sum_{S\subseteq V(R)} H(R[S])=
 2^{|R|}\sum_{F} 2^{|F|}2^{-|V(F)|},
\]
where \(F\) ranges over odd-cycle packings of \(R\). This follows
by choosing the other vertices of \(S\) freely. At least \(q-3\)
of the designated triangles survive. For \(q\ge3\) fix \(q-3\)
such triangles. Group the packings by deleting any of these
triangles that occur as separate cycles. If the remaining
packing \(F_0\) avoids \(b\) of the fixed triangles, summing the
possible additions gives the following ratio of its group
contributions in the last packing sum and in \(I_R(3)\):
\[
       (2/3)^{|F_0|} 2^{-|V(F_0)|}(5/16)^b
            \le 2^{-(q-3)}.
\]
Each touched triangle uses at least one vertex and each untouched
one contributes \((1+2/8)/(1+3)=5/16\). Thus the surviving path
costs at most \(2^{n-q} M\) possibilities per triangle. Counting
the auxiliary choices gives, for \(q\ge3\),
\[
                  H\ll n^4\,2^{n-q} M.                         \tag{1}
\]
The factor \(2^{n-q}\) pays for all vertex sets. Replacing it by
one would incorrectly assume that only Hamiltonian cycles
contribute to \(\alpha_1\).

## Two bounds on active vertices

A vertex is active in a deletion if it still belongs to a
directed triangle. The active vertices are exactly those in
strong components of size at least three. For each deletion
of one of the \(q\) designated triangles let \(s\) be its number
of active vertices. We have
\[
              s\le l+9(q-1),\qquad
              s\le \tfrac{13}{10}l+\tfrac12(q-1).           \tag{2}
\]

For the first bound, work in one remaining strong component
of size \(t\) carrying \(b\) designated triangles. Outside their
\(3b\) vertices is a transitive order \(E\) by maximality. When
\(|E|\ge2\), take a shortest directed path from its last to its
first vertex in the component. It cannot visit three consecutive
vertices of \(E\), since the third could be reached directly
from the first. Therefore at most \(2(3b+1)\) vertices of \(E\)
lie on the path. Among the others choose an arbitrary increasing
subset to close that path into a cycle. If at least one vertex
is free, half the choices make an odd cycle. This shows the
component's ternary count is at least \(2^{t-9b-2}\).
One can save the two boundary slots. The first and last vertices
of the path lie in singleton runs of \(E\), since the path
starts at the last vertex and ends at the first. Thus there
are at most \(6b\) visited vertices of \(E\), giving the
required \(2^{t-9b}\) bound. This last bound also holds trivially
if \(|E|\le1\). Multiply across components.

For the second bound use the [Moon–Busch minimum in THM-4744](../01-canon/theorems/THM-4744-interval-chains-attain-busch-and-are-the-extremal-strong-tournaments-through-order-twelve.md).
Every nontrivial strong component of size \(t\) has path count
\(h\ge 5^{(t-1)/3}\), with \(h\ge3\). Its ternary count is at
least \((3h-1)/2\ge4h/3\). Consequently
\[
 t\le1+\tfrac{13}{10}\log_2 h
   \le\tfrac12+\tfrac{13}{10}\log_2 I(3),
\]
since \(5^{13}>2^{30}\) and \((4/3)^{13}>2^5\).
There are at most \(q-1\) such components in a deletion.
The same minimum gives \(n\le2\log_2 H\) before deletion,
as in the [earlier bound](chan-pak-intersecting-triangle-cores.md).

Every vertex is active in at least \(q-2\) of the deletions.
A designated vertex can use its own triangle in all but one.
An exterior vertex has a triangle whose other two points meet
at most two of the designated triangles. Thus
\((q-2)n\le q\max s\). For \(9\le q<765\), the first bound
of (2) yields \(n-q\le (9/7)l+O(1)\), using the absolute
cutoff on \(q\). For \(q\ge765\), take the weighted average
of (2) with weights \(1/17,16/17\). It gives
\[
 s\le \tfrac{109}{85}l+q-1,\qquad
 n-q\le\tfrac{109}{85}\tfrac q{q-2}l+\tfrac q{q-2}
       \le\tfrac97l+O(1).
\]
Together with (1) this proves \(H\ll n^4M^{16/7}\) at every
\(q\ge9\).

## The cases of at most eight triangles

Keep \(2\le q\le8\) fixed. Name the \(3q\) designated vertices,
and read each one's word of wins on the transitive exterior in
forward order. An exterior position is **free for this row**
if there are at least \(6q\) ones strictly before it and
\(6q\) zeros strictly after it. This is an interval. The
nonfree bits are determined by the first \(6q\) ones and last
\(6q\) zeros, or all such positions when fewer exist. Indeed
the two ends are known up to these stopping positions and
the remaining middle is exactly the free interval. This uses
at most polynomially many choices in \(n\) since \(q\le8\).

Call a row rich if the interval is nonempty. For each rich
row choose a one before and a zero after its free interval,
using distinct endpoints over all rows. This is possible by
greedy selection as there are at most \(6q\) endpoint choices
to make. The row vertex and its endpoints form a triangle.
There can be at most one rich row in each designated triangle.
Otherwise its replacement by two disjoint triangles would
increase \(q\).

Let \(r_j\) be the number of free rows at exterior position \(j\),
so \(0\le r_j\le q\), and let \(E_*=\sum_jr_j\) be the total
number of free bits. This gives at most \(2^{E_*}\) possibilities
once the polynomially many endpoint records and the bounded
core are specified. Also
\[
              \prod_j(1+r_j)\ll (1+n)^q M.                    \tag{3}
\]
To prove this, put aside the at most \(2q\) selected endpoints,
losing only a constant factor. At each remaining position,
independently leave it unused or assign it to one of its free
rows. In each row with odd assigned size erase one assigned
position, losing at most \((1+n)^q\) in multiplicity in total.
Now the two endpoints and the ordered assigned positions give
one directed odd cycle with the row vertex. These cycles are
disjoint and recover all surviving assignments. If there is
only one rich row, add another designated triangle to its
packing. Thus for any positive number of rich rows the result
has at least two cycles, whose packings are counted with
coefficient at least three in \(D\). The case of no rich rows
satisfies (3) directly.

For \(2\le q\le6\), concavity gives
\(\log_2(1+r_j)\ge r_j\log_2(7)/6\). Hence
\[
                E_*\le\tfrac6{\log_2 7}l+O(\log n)
                       \le\tfrac{16}7 l+O(\log n).
\]
These rows can therefore supply only
\(O((1+L)^{16/7}(1+\log X)^C)\) distinct counts.

For \(q=7,8\), every free position on one row is active in
at least \(q-1\) deletions. Indeed if the row vertex survives,
use the selected one or zero on the opposite side of that
position according to its current comparison. With two free
rows the position is active in every deletion, since the
row vertices come from distinct triangles. Thus the gain over
\(q-2\) is at least \(2r_j/q\). Summing and using (2) yields
\[
                 (q-2)n+2E_*/q\le ql+O(1).
\]
If \(E_*\le(16/7)l\) count the words directly. Otherwise (1)
gives
\[
 \log_2 H\le\left(1+\frac{q}{q-2}
                  -\frac{32}{7q(q-2)}\right)l+O(\log n)
             \le\frac{16}{7}l+O(\log n).
\]
This completes the uniform estimate by summing over at most
\(O(\log X)\) orders. The proof counts attainable integers by
whichever of two bounds is stronger, the number of descriptions
or the magnitude of the output. Discarding the overlap counts
\(r_j\) would lose the transition from eight to nine disjoint
triangles in this proof. This transition is an accounting choice.
It is not a claimed exceptional status for the underlying
tournaments at \(q=8\) or \(9\).

## Reproduction

The [checker](../04-computation/experiments/chan_pak_disjoint_triangle_cost.py)
enumerates the 512 labeled cross matrices and tests both the
triangle criterion and direct path counts. It also verifies
the saving in the all-subsets path sum on small boards, and
checks the numerical inequalities used at the transitions.
The bounds in arbitrary order use the proofs above.

    python3 -B 04-computation/experiments/chan_pak_disjoint_triangle_cost.py
    python3 -OB 04-computation/experiments/chan_pak_disjoint_triangle_cost.py
