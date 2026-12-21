# Two bases for the 52 equivariant cycle flows on five-vertex tournaments

**PROVED with exact finite certificates.** The
[diameter-path pairing](tournament-five-gaussian-diameter-pairing.md)
has 52 affine types and a neutral-weight determinant zero of order 52.
The two counts admit an explicit change of basis. The common object
is a rule assigning a divergence-free edge flow to each tournament,
commuting with every relabeling of the five vertices.

* Each affine type contributes one rule. The coefficients within a
  marking are the two sums of actual Gaussian diameter readings,
  related to pentagon sums by a matrix of determinant \(6^2+4^2=52\).
* Each surviving invariant Walsh polynomial of degree \(r\)
  contributes \(r\) rules. These are the coefficients of its projected
  gradient along a line determined by the outdegrees.

Both sets are bases. A finite certificate verifies independence of
the second set and the full range of rational slopes for the first.
A separate [binary phase construction](tournament-five-gaussian-phase-squares.md)
partitions the affine types themselves into the two squares.
The outdegree weighting is an extra choice used to exhibit an
isomorphism. The comparison does not canonically pair the individual
affine types with positions in a Walsh support.

## The common space

Let \(\Omega\) consist of the \(2^{10}\) labeled tournaments, viewed
as skew matrices \(T\) on \(\{0,1,2,3,4\}\) with \(T_{ij}=1\) when
\(i\) beats \(j\). Let \(G=S_5\), \(H=\mathbb R^\Omega\), and let
\(U=\{x\in\mathbb R^5:\sum_i x_i=0\}\). The ten-dimensional real
space of skew edge arrays splits orthogonally as
\[
       \bigwedge^2\mathbb R^5
       =(\mathbf1\wedge U)\oplus Z,\qquad Z=\bigwedge^2 U .
\]
The first summand consists of gradients \(x_i-x_j\) and has dimension
four. The second consists of the cycles, arrays with each row sum
zero, and has dimension six. We use the Euclidean inner product on
the ten independent entries \(i<j\). Write \(B\) for divergence,
\((Bx)_i=\sum_j x_{ij}\). The
[quadrangle identity](tournament-five-petersen-circulation.md#exact-reconstruction-and-its-loss)
gives
\[
          P=5I-B^\top B=L^\top L/2 ,
\]
where \(L\) takes signed sums around the fifteen quadrangles of
\(K_5\), one per edge of the exceptional \(K_6\) on the affine
markings. Thus \(P\) is five times orthogonal projection to \(Z\).
The same two dimensions give another interpretation of
\(6^2+4^2\) as the dimension of the algebra of endomorphisms
commuting with \(P\), since such maps are arbitrary on each
eigenspace. This dimension argument alone supplies no identification
of that algebra with the space of rules below.

Let \(\mathcal M\) be the six affine markings. The two spaces
\[
 \mathcal R=(H\otimes Z)^G,\qquad
 \mathcal A=(H\otimes\mathbb R^{\mathcal M})^G
\]
consist of the equivariant flow rules and invariant functions
of a tournament with a marking, respectively. Fixing one marking
identifies \(\mathcal A\) with \(H^{\operatorname{AGL}(1,5)}\).

Here is a dimension argument independent of the later determinants.
The trace of \(g\) on \(H\) is its number of fixed tournaments,
zero if \(g\) has even order since its involution power reverses
some pair. For the remaining conjugacy classes the table is

| Type | Size | Fixed tournaments | Fixed markings | Trace on \(Z\) |
|---|---:|---:|---:|---:|
| \(1^5\) | 1 | 1024 | 6 | 6 |
| \(3\,1^2\) | 20 | 16 | 0 | 0 |
| \(5\) | 24 | 4 | 1 | 1 |

For odd order the two possible orientations on one edge of each
orbit propagate consistently. The edge-orbit counts are ten,
four and two. Marking stabilizers have order twenty, with a unique
order-five subgroup that determines the marking. The last column
follows from \(\chi_Z(g)=(\chi_U(g)^2-\chi_U(g^2))/2\), with
\(\chi_U(g)\) the fixed-vertex count minus one. Averaging the
tensor product traces gives
\[
       \dim\mathcal R=\dim\mathcal A
                =(1024\cdot6+24\cdot4)/120=52 .
\]
The two six-dimensional factors are different \(G\)-modules. For
example a double transposition has trace \(-2\) on \(Z\) and
fixes two markings. The input tournament allows a change of basis
that varies equivariantly with the input.

## First basis from the Gaussian quarter-turn

In a marking \(m\), choose coordinates modulo five. Write \(X,Y\)
for the skew incidence vectors of the directed pentagons of steps
one and two. Put \(A=\langle T,X\rangle,\ B_0=\langle T,Y\rangle\).
For real \(p,q\) define the cycle
\[
       w_m(T)=(pA-qB_0)X+(qA+pB_0)Y.                              \tag{1}
\]
Translations preserve both vectors. A change by a generator of the
multipliers takes \((X,Y)\) to \((Y,-X)\) or its inverse, and
makes the same change to \((A,B_0)\). The coefficient matrix
commutes with this quarter-turn, so (1) is independent of the
chosen coordinates. It transforms equivariantly under renaming.

For \((p,q)=(6,4)\), the two coefficients in (1) are exactly
\(\sum_i P_i,\sum_i Q_i\) from the
[open path inverse](tournament-five-petersen-diameter.md#why-open-paths-retain-information-lost-by-octagons).
These are the sums over five starts for displacement \((6,-4)\)
with all outer steps first, and for its quarter-turn exchanging
shores. A full five-step turn and the residual steps give the
matrix \(\left(\begin{smallmatrix}6&-4\\4&6\end{smallmatrix}\right)\).
Its determinant is 52.

**FINITE-EXACT.** At this pair the six columns \(w_m(T)\) form a
basis of \(Z\) at every \(T\). Consequently
\[
        \mathcal A\longrightarrow\mathcal R,\qquad
        F\longmapsto \left(T\mapsto\sum_m F(T,m) w_m(T)\right)     \tag{2}
\]
is invertible. Expand the output at each \(T\) in its own six-column
basis to recover \(F\). Uniqueness and equivariance imply invariance
of those coefficients. Apply (2) to the indicators of the 52 orbits
of marked tournaments to obtain the first basis.

The choice of Gaussian pair has a precise scope. For nonzero
rational pairs the **only** projective exceptions to invertibility
are as follows. The last column concerns the invariant map (2).

| \([p:q]\) | Classes with singular six-column matrix | Rank |
|---|---:|---:|
| \([1:0]\) | 3 | 49 |
| \([0:1]\) | 12 | 40 |
| \([3:-4]\) | 3 | 49 |
| \([7:4]\) | 1 | 51 |

In particular the untwisted projection \(AX+B_0Y\) fails. At
\(p=0\) every column is perpendicular to \(T\). So a nonzero
determinant on the two pentagon coefficients is insufficient
to ensure the six cycles span. Conversely many rational choices
give the change of basis without determinant 52. The Gaussian
pair is distinguished here by its realization on the actual paths.

For the certificate, six free coordinates on \(Z\) are the
entries \(ij\) with \(1\le i<j\le4\), since zero divergence then
determines each edge to zero. On each of twelve tournament
representatives compute the homogeneous degree-six determinant
in these coordinates by multilinearity, using all \(2^6\)
column choices from \((1,0),(0,1)\). Test the two axes.
For nonzero finite \(q/p\), divide the polynomial in \(q/p\)
by its content and its initial power of the variable, then test
all numerator and denominator divisors by the rational root
theorem. This gives precisely the four rows above. For the
rank in each block sum the columns over each orbit of the
tournament stabilizer on the markings and take their exact
rational rank. These are exactly the coefficients allowed by
invariance in (2).

## Second basis from weighted Walsh gradients

A degree-\(r\) Walsh monomial on \(T\) is the product of \(r\)
distinct comparisons in the reference orientation \(i<j\).
Permutations act by signed permutations of these monomials.
On each support orbit take a representative and sum its distinct
images with signs. If two permutations give opposite signs on
the same support, discard the orbit. Otherwise the resulting
polynomial \(f\) is invariant with every surviving coefficient
equal to \(1\) or \(-1\). These sums are a basis of \(H^G\)
by orthogonality and the signed action. Use their unique multilinear
representatives on the whole space of skew edge weights.

Write \(d_i\) for the outdegree of vertex \(i\) in \(T\).
Define a line in skew edge space by
\[
     T(z)_{ij}=(1+z\,d_i d_j)T_{ij}.
\]
For each degree-\(r\) invariant orbit sum \(f\), take the \(r\)
flow rules
\[
      \Phi_{f,j}(T)=[z^j]\ P\,(\nabla f)\big(T(z)\big),
                     \qquad 0\le j<r .                           \tag{3}
\]
Differentiate with respect to the ten independent variables
**before** substituting the line. No derivative of a degree or
of the line itself is taken. The constant polynomial contributes
no columns. The gradient transforms equivariantly because the
renaming representation is orthogonal, and the score weighting
and projection commute with relabeling. Hence (3) lies in
\(\mathcal R\). The degree in \(z\) is at most \(r-1\).
This gives a linear map independent of the choice of basis
within each degree,
\[
     \bigoplus_{r=1}^{10}(H_r^G)^{\oplus r}
                          \longrightarrow\mathcal R ,
\]
where \(H_r\) denotes the homogeneous Walsh space. The chosen
orbit basis gives the same degrees as in the neutral-weight
determinant calculation,
\[
                  0,2,3,4,4,4,4,5,6,6,6,8 .
\]
Their sum is the number of columns in (3).

**FINITE-EXACT.** The map has full rank 52. The following
certificate uses integer coefficients without interpolation.
Choose the least bit word in each \(S_5\)-orbit, lexicographically
on \(01,02,\ldots,34\), with one meaning the smaller name wins.
At each representative restrict to the indicated coordinates,
numbered \(1,\ldots,6\) in the order \(12,13,14,23,24,34\).

| Representative | Coordinates |
|---|---|
| 0000000010 | 1,4 |
| 0000001001 | 1,2 |
| 0001000011 | 1,3 |
| 0001010000 | 1,3 |
| 0011001000 | 1,2 |
| Other seven representatives | All six |

These are the pivot coordinates of the orbit sums in (2) at
\((6,4)\), obtained by scanning the six coordinates in order.
For each monomial and each edge it contains, remove that edge
and multiply the remaining signed linear factors
\(T_{ij}(1+z\,d_i d_j)\). Add contributions with the signs from
the orbit polynomial, then apply \(P\) coefficient by coefficient.
In these 52 coordinates the 52 columns have absolute determinant
\[
\begin{split}
 &2^{191}3^6 5^{29}\cdot13\cdot271\cdot49711\cdot6516959\\
 &\hspace{18mm}\cdot6397258128517\cdot91710762182098733 .
\end{split}
\]
Only the nonvanishing of this integer is needed. It proves that
(3) is a basis. Together, (2) and (3) give the promised map
in either direction by ordinary linear solves.

### Why changing the weights matters

Replacing all \(d_i d_j\) by one gives rank eleven. Homogeneity
then makes every coefficient from a given positive-degree
polynomial a multiple of its gradient at \(T\). Replacing them
by the centered products \((d_i-2)(d_j-2)\) gives rank forty.
Both ranks are checked by exact elimination.

There is an independent obstruction to centered weights.
The invariant counts by degree for the two renaming groups,
from the same signed support enumeration, are

| Degree | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| All names | 1 | 0 | 1 | 1 | 4 | 1 | 3 | 0 | 1 | 0 | 0 |
| Affine names | 1 | 0 | 3 | 4 | 14 | 10 | 12 | 4 | 4 | 0 | 0 |

Since (1) is odd under \(T\mapsto-T\), (2) identifies the 34
even affine functions with the odd flow rules. Centered weights
are unchanged by reversal. They would therefore send all 44
columns from even degrees in (3) into just those 34 dimensions.
This proves a rank bound of 42 even without elimination. Also
the affine graded dimensions differ from the degree times the
all-name dimensions. An isomorphism respecting these particular
gradings would be impossible. The uncentered outdegrees supply
the necessary mixing.

## Reproduction

Run the [checker](../04-computation/experiments/tournament_five_gaussian_cycle_basis.py)
from the repository root.

    python3 -B 04-computation/experiments/tournament_five_gaussian_cycle_basis.py
    python3 -OB 04-computation/experiments/tournament_five_gaussian_cycle_basis.py

The checker uses all \(2^{10}\) supports, all \(2^{10}\)
tournaments and all 120 relabelings for the quotient. On the
twelve representatives it verifies the determinant expansions,
all rational exceptions, and the ranks. It compares the
coefficient calculation to direct gradient evaluations at
\(z=0,1,-2\) and computes the full integer determinant by
fraction-free elimination.
