# A two-coordinate Moore chart: what compresses and what has to stay marked

The numerical start is the [signed 39–40–41 aliquot hinge](../collatz_39_40_41_aliquot_hinge_20261208/README.md):
\(\sigma(41)=\sigma(20)=42\), and \(s(40)=2s(20)+6=50\).
This packet connects that ledger with the actual Hoffman–Singleton chart,
then separates three notions: two-coordinate addressing, independent
choices, and transport whose order can be forgotten.

## 1. The 42 and 50 have literal shell readings

Use [Hafner's account of Robertson's construction](https://www.kurims.kyoto-u.ac.jp/EMIS/journals/JACO/Volume18_1/np3862514r41w675.fulltext.pdf).
There are two sheets, each with coordinates in \(\mathbb F_5^2\).
Join \((0,i,x)\) to \((1,j,y)\) iff \(y=x+ij\). On sheet 0 join
within a fiber of fixed first coordinate by steps \(\pm1\) in the
second; on sheet 1 use steps \(\pm2\). So a root has two same-sheet
neighbors and five cross-sheet neighbors. After excluding the root:

* each of its two same-sheet neighbors supplies **one same-sheet edge
  plus five cross-sheet edges**;
* each of its five cross-sheet neighbors supplies **two same-sheet
  edges plus four cross-sheet edges**, where same/different here
  refers to that neighbor's own sheet.

Each branch has six second-step endpoints, and there is no overlap.
Thus the shells have sizes
\(1,\;2+5,\;2(1+5)+5(2+4)=42\), totaling 50. The aliquot six also
literally splits into \(1+5\), but its pieces are divisors, not
vertices or chosen graph moves. The equality \(42=\sigma(20)=\sigma(41)\)
matches a shell budget, not a divisor-graph correspondence.
Also \(41^2-40^2=81=3\cdot27\) gives the old primitive triple
\((9,40,41)\), and its half-hypotenuse height is \((41+1)/2=21\).
That recovers the location in the [primitive-triple height chart](../moore_chanpak_primitive_pell_20261207/README.md),
not a Moore graph of degree 21 or a tournament of count 21.

## 2. The rectangle rule, and why five is forced in this architecture

The change in link value around a rectangle is a product:
\[
(ij)+(i'j')-(ij')-(i'j)=(i-i')(j-j').
\]
Hence two distinct first coordinates on both sheets cannot close a
cross-only 4-cycle. Two same-sheet internal moves and two cross
moves cannot close a 4-cycle either: with one internal move on each
sheet, the two steps would have to agree, but their allowed nonzero
sets are disjoint. With both internal edges on one sheet, a
cross-sheet vertex would have to meet two different points in the
same fiber, which is impossible. A triangle with cross edges would
also require two points on the same fiber to meet the same opposite
vertex. No internal triangle or 4-cycle occurs since each internal
cycle has the characteristic length (at least five).

The argument gives a precise larger-grid control. Over a finite
field of size q and characteristic at least five, keep the same
two internal steps. From a root:
* in its own fiber, its internal neighbors and internal two-step
  endpoints cover four other points;
* every vertex in every other fiber of the same sheet has a unique
  two-cross route, by solving for the opposite first coordinate;
* in each opposite fiber the direct route and the four routes using
  one internal edge fill exactly five distinct positions.

Therefore the exact number **outside** radius two is
\((q-5)+q(q-5)=(q-5)(q+1)\). This proves why the fixed-\(\pm1,\pm2\)
chart closes at five: no lane is missing there, and as soon as q grows,
there are missing positions in every opposite fiber.

A more dangerous extrapolation is to increase the number of internal
steps on each sheet to r. The Moore size equation then says
\[
2q^2=(q+r)^2+1
\quad\Longleftrightarrow\quad
(q-r)^2-2r^2=1.
\]
Its first three positive Pell choices give \((q,\text{degree})=(5,7),
(29,41),(169,239)\). The 41 and 239 are exact arithmetic candidates
of this *size equation*, but fake graphs in this architecture. With
symmetric internal steps in an odd additive field, r is even. With
four or more steps choose \(a,b\) with \(b\ne\pm a\); the four vertices
\(0,a,a+b,b\) give a 4-cycle entirely within one fiber. It is the
commutativity that kills the extrapolation, independent of the general
Moore spectral restrictions. This does not exclude constructions with
non-additive internal tracks.

## 3. A rooted flattening obstruction, even for nonabelian regular groups

This uses the route cover in the [earlier degree-57 holonomy work](../moore57_primitive_holonomy_20261207/README.md).
In a Moore graph of degree k with a root, each branch has k−1 leaf
slots. Matching maps between distinct branches are inverse in
opposite directions. For fixed source and target branches, the direct
map and the maps via a third branch hit each target slot once from
each starting slot. Proof: leaves in the same branch already share
a parent, and leaves in different branches either are adjacent or
must have a unique common neighbor in a third leaf branch.

Normalize maps from branch 0 to be identity. Suppose all branch
maps are in one common regular group G on the k−1 slots. Identify
slots with G; use right-translation gains g_ij from i to j. The
direct gain and all two-leg gains list every element of G once.
Apply abelianization \(G\to A\), write gains additively as a_ij,
and set \(D=\sum_{g\in G}\bar g\) and \(S_i=\sum_l a_{il}\), with
\(a_{ii}=0\). Summing the routes from i to j gives
\[
D=a_{ij}+\sum_{l\ne i,j}(a_{il}+a_{lj})=S_i-S_j-a_{ij}.
\]
Using branch 0 forces all \(S_i\) for \(i\ne 0\) to agree. Thus
\(a_{ij}=-D\) for every ordered pair of distinct nonzero branches.

Now examine routes from branch 0 to one branch i. Modulo A their list is
one zero (the direct map) and k−2 copies of \(-D\). But every element
of A must occur exactly \(|\ker(G\to A)|\) times. If \(-D=0\), A is
trivial. If \(-D\ne0\), zero occurs exactly once, so the group has
order two. Consequently **for k≥4 any common regular group would
have to be perfect**. In particular it cannot be abelian. Moreover,
the actual gauge-fixed group cannot be commutative: it is transitive
by the route-cover rule, and an abelian transitive faithful permutation
group acts regularly.

For conditional k=57, a common regular group would have order 56.
Its number of Sylow 7-subgroups is 1 or 8. In the first case the quotient
by the normal Sylow 7-subgroup has order 8 and has a nontrivial abelian
quotient. In the second case the eight 7-subgroups use 48 nonidentity
elements, leaving only eight elements including identity. Every Sylow
2-subgroup is contained among those eight, hence it is unique and
normal, with a cyclic quotient of order 7. Either case rules out the
regular chart. At k=7 a regular group would have order six and would
not be perfect either. These are economical necessary conditions,
not a substitute for the earlier sharper spectral and group-action
constraints; in particular they are not a degree-57 nonexistence proof.

The 50-point graph can have a **two-sheet affine chart** and still not
have commuting transports in a **rooted branch chart**. Addresses and
transports are different data. The replay gives two concrete
noncommuting permutations on root leaf slots, with exact label order.

## 4. What the tournament constructions are actually using

The [moving repunit pivot](../repunit_pivot_crossing_64_20261208/README.md)
projects two-run paths to a real rectangle of independent exterior
placements. At 63 its dimensions are 7 and 9; the pivot rewrite
transports every address in this rectangle identically after the two
explicit coordinate normalizations. The rewrite acts on the exceptional
(one-run) part by changing its count by two. The shared pivot is the
reason no additional visit can create a new coordinate. This is
a physically verified factorization, not a planar drawing of a tournament.

The [marked 27→41 board](https://github.com/eliottcassidy2000/math/blob/13372faf1dd78f8c7d82e5d415b2c7269a4bf2f3/05-knowledge/results/chess_39_aliquot_40_marked_41_binary_grid_20261208.md)
has a different type of 2D chart. Use two contact bits as axes; its
four disjoint path counts form
\[
C=\begin{pmatrix}27&6\\6&2\end{pmatrix},\qquad\det C=18.
\]
A product of two independently weighted axes has rank one, so this
chart is not of that type. Holding the first three entries fixed,
independence would require the last entry to be \(36/27=4/3\).
That is not merely a small discrepancy: in any such nonnegative
integer count table with positive upper-left entry a, and singles b,c,
independence is possible at the level of counts only if \(a\mid bc\).
If a is prime and neither single is a multiple of it, a joint
correction is unavoidable. This does **not** obstruct additive
independence of signed count moves, nor does it apply to all possible
port choices on a tournament. It applies to this kind of product
reading of specified disjoint path fibers.

There are three different ways the simple picture earns its keep:
(1) prove a product of ordinary schedules; (2) retain the named mixed
response instead of assuming it factors; (3) check that successive
moves transport the same named addresses, not just equally sized
sets. The target-facing strategy is to move or replace the small
separator so a different exceptional response becomes available,
while proving a conjugacy on the bulk rectangle. This explains why
the 63 pivot can give a genuinely new sign, and why a size equation
or a scalar count alone has repeatedly failed to make that sign
universal.

Run node replay.cjs. It checks the finite-field grid for prime q from
5 through 19, the exact rooted route covers at q=5, the first Pell
candidates, and the labelled tournament contact table. The
flattening and deficiency claims are proved above for arbitrary
parameters in their indicated scopes.
