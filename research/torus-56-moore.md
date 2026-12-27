# Six-site tournaments, physical carries and the 56 Moore slots

**PROVED using FINITE-EXACT inventories.** For the odd-cycle packing
polynomial $Z$, there is no physical polynomial carry ending at 41.
The only carry ending at 43 is
$$
       1+13z+13z^2+z^3\longmapsto 1+19z+z^2
             \qquad(87\longmapsto43).
$$
No two or more consecutive carries end at either height, even if only
the first and last polynomials have to be physical. Tournament orders
are unrestricted. This obstructs a proposed operation, leaving ordinary
Hamiltonian coverage open.

**CONDITIONAL on a degree-57 Moore graph.** Label each branch
independently by the 56 six-vertex tournament classes. Permit
polynomial carry and triangle multiplication in either direction.
A single freely chosen matching can respect 42 out of 56 such
comparisons. Across the whole graph the mean is **below 11.712**.
Thus some branch pair has at most 11 successes, for every choice
of the charts.

## Physical polynomial versus physical value

Use the [odd-cycle formula](chan-pak-disjoint-triangle-cost.md).
$Z_T=1+\sum c_i z^i$ counts unordered packings of $i$
vertex-disjoint directed odd cycles of lengths at least three,
up to cyclic rotation, and $H(T)=Z_T(2)$. A polynomial is physical
if it equals $Z_T$ for some tournament. Let
$$
 R(Z)=1+(\lfloor c_1/2\rfloor+c_2)z+c_3 z^2+\cdots.
$$
At 2 this reads the unique odd parent of $H$ in the
[five-root forest](torus-odd-forest.md#forest-coordinates-and-the-role-of-63),
with 1 fixed. Multiplication by $1+z$ reads $3H$ and is implemented
by ordinal sum with a triangle. The polynomial requirement is stronger
than testing the integer after evaluation.

At order six there are 27 polynomials and 19 heights. Every carry
is linear or constant. The eleven classes whose carries lack physical
output at order six have heights $13,15,41,43$ with multiplicities
$2,6,1,2$. These give only 7 and 21, so by
[THM-1370, spectrum exclusions](../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md)
even arbitrary output order cannot help. All four exceptions here
are roots. This settles **outgoing** carry from the six-site classes.

For the inverse direction the following table exhausts **all**
orders. Tuples include the constant term.

| target | polynomials at the target | physical sources one step above |
|---:|---|---|
| 41 | $(1,16,2),(1,14,3)$ | none at 81 or 83 |
| 43 | $(1,19,1)$ | none at 85, only $(1,13,13,1)$ at 87 |

The same check at the eight odd heights 161 through 175 gives
no two-step hit. For instance 85 does occur, with $(1,8,13,2)$
among its realizations, but the carry gives $(1,17,2)$, which has
value 43 and is absent at every order. This shows exactly where
the scalar test loses information.

**Why the census terminates.** Use the strong deletion and insertion
facts in [THM-1370](../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md)
as in [THM-4744, strong inventories](../01-canon/theorems/THM-4744-interval-chains-attain-busch-and-are-the-extremal-strong-tournaments-through-order-twelve.md).
Start with the cyclic triangle and add one vertex with every
nonempty proper win set. Each child is strong, and every strong
tournament of greater order has a strong parent. A Hamilton path
can be extended by inserting the vertex, so counts never decrease.
The algorithm canonicalizes by sorted scores, testing all orders
inside ties. The retained counts at orders 3 through 10 under
$H\le175$ are $1,1,6,35,352,675,357,68$, followed by zero.

The insertion calculation uses all paths ending at $i$ or starting
at $j$ on each subset, computed by deleting that endpoint. For a new
vertex beating precisely $Y$, allow it at the front for $j\in Y$,
at the back for $i\notin Y$, and in a split into complementary
nonempty paths for both conditions. For all masks together precompute
the split counts by $i,j$ and update one changed bit. On each kept
board enumerate odd cycles starting at their least vertex. Pack by
either skipping the least remaining vertex or choosing one cycle
through it. Check the value at two against the insertion count.
Products across all factorizations account for all strong components
since cycles stay inside components. Singleton padding leaves $Z$
unchanged.

**All deeper levels.** A polynomial of degree $k$ gives $k$ disjoint
triangles, one inside each chosen odd cycle. Thus $H\ge3^k$.
In fact for $k$ disjoint triangles either $H=3^k$ or
$H\ge5\cdot3^{k-1}$. A vertex outside their union mixing its
comparisons to one triangle gives at least two overlapping triangles
on four vertices, hence at least five paths there. If a pair of
triangles has nonuniform cross arcs, its six-vertex count is at
least 17, checked on all $2^9$ cross masks, and $17>5\cdot3$.
These local counts multiply as lower bounds by independently choosing
packings on disjoint sets. Otherwise every triangle is a module.
If the quotient by these modules is transitive the count is $3^k$.
If it contains a cycle, its three or more spanning paths each lift
to at least $3^k$ paths by substitution.

All three target polynomials have degree two. A source $d$ steps above
must have degree $d+2$, and height in
$((H-1)2^d,(H+1)2^d)$ for target $H$. At $d=3$ the window lies
strictly between $243$ and $405$. From $d=4$ on we have
$3^{d+2}>44\cdot2^d$. This completes the all-order obstruction.

## Why 56, 168 and 456 occur together

In the Burnside count, an even-order permutation fixes no tournament
since a power exchanges two vertices. The four odd-order types on
six vertices have the following multiplicities and numbers fixed.
The latter are two to the number of orbits on unordered pairs.

| cycles | permutations | fixed tournaments per permutation |
|---|---:|---:|
| $1^6$ | 1 | 32768 |
| $3,1^3$ | 40 | 128 |
| $3,3$ | 40 | 32 |
| $5,1$ | 144 | 8 |

Thus the fixed incidence count is $40320=8!$, giving $t=8!/6!=56$
classes. For $q=8$ write $t=q(q-1)$, $r=q^2/2=32$,
$s=2q(q+1)=144$. The last two rows distinguish the two roles of
$r,s$. The equalities $s=2t+r$ and $2r=t+q$ give
$$
 t+s=3t+r=200,\qquad
 3(t+s)=q(t+1)+s=600.
$$
Hence $168\equiv-32\pmod{200}$ and $456\equiv-144\pmod{600}$.
The two square differences are $8\cdot7=t$ and $8\cdot21=3t$,
by $(2h+1)^2-(2h-1)^2=8h$. On the Moore side $456$ is the
numerator of the rank per contrast below. These are numerical
identities at this order. They do not specify a canonical matching
of the classes to a graph's leaves.

## An obstruction uniform over all labelings

Use the [rooted branch equations](moore57-rooted-holonomy-three-types-and-mod5-test.md#the-trace-test-including-modular-quotients).
There are 57 branches of 56 leaves each, with one perfect matching
between every pair of branches. Let $B$ be the adjacency on leaves.
On functions of sum zero in every branch, $B^2+B=56I$, so
$(B+8I)/15$ is an orthogonal projection. Its trace is
$57\cdot8\cdot55/15$ by the zero diagonal blocks.

Choose any bijection in each branch with the six-site classes.
Let $F$ stack the resulting permutation matrices vertically. The
symmetric compression $X=F^tBF/57$ has row sums 56, and its
restriction to the centered space has eigenvalues in $[-8,7]$
because $F/\sqrt{57}$ is an isometry respecting contrasts.
Let $A$ mark ordered label pairs related by $R$ or multiplication
by $1+z$, in either direction, including any genuine self-pairs.
There is no orientation choice at a tie. The mean number of
successful edges per branch pair is $\operatorname{tr}(AX)/56$.
With $P=I-J/56$, the absolute eigenvalue sum $\|PAP\|_*$ gives
$$
 \frac{\operatorname{tr}(AX)}{56}
 \le \frac1{56}\left(
 \frac{113}{112}\sum_{ij}A_{ij}-\frac{\operatorname{tr}A}{2}
       +\frac{15}{2}\|PAP\|_*\right).
$$
Indeed on contrasts $X+I/2$ has norm at most $15/2$, so test
against each eigenvector of $PAP$ separately. The constant direction
contributes the remaining term.

| test on the pair | maximum in one free matching | ones in $A$ | trace | trace norm at most | mean below |
|---|---:|---:|---:|---:|---:|
| exact polynomials | 42 | 257 | 1 | $29645983/560000$ | 11.712 |
| only the corresponding heights | 47 | 415 | 1 | $32975121/560000$ | 15.355 |

**Exact calculation.** Exhaust labelled orientations, discarding
each relabeling of every representative found. Use augmenting paths
for the single matching maximum. The nonzero spectrum of $56PAP$
is that of $56AP$, since $P^2=P$ and products in opposite order
have the same characteristic polynomial. The image of $AP$ is
constant on classes of identical rows of $A$. On these cells the
integer matrix has entries $(56A_{ij}-\sum_k A_{ik})n_j$, with
$n_j$ the size of the target cell. Newton identities give its
characteristic polynomial. All roots are real, so Descartes' rule
after translation counts roots strictly above any rational threshold
exactly, including multiplicities. Indeed apply the sign rule also
to the reflected polynomial, with zero roots removed. The two
variation counts sum to at most the remaining degree. Binary search
bounds each absolute root from above to $10^{-4}$, then divide by 56.
This establishes the conditional mean bounds without floating point
eigensolvers or assumptions on the transport group.

Run `python3 -B 04-computation/experiments/torus_56_moore.py`.
The [checker](../04-computation/experiments/torus_56_moore.py)
and [output](../04-computation/experiments/torus_56_moore.txt)
require only Python's standard library.
