# From the Catalan torus kernel to an eleven-cycle and back

**PROVED.** The embedded kernel of $(x,y)\mapsto(x^2y^7,x^3y^5)$
determines a cycle even after an arbitrary invertible real affine
change of coordinates in $\mathbb C^2$. Its vertices correspond
equivariantly under rotations and reflections to **all** nonnegative
integer edge weightings of total 11 with the squared shift distances
specified by the three floor readings below. Each vertex is recovered
as the unique place where the incident weights agree.

In cyclic order, starting with the edge leaving the marked vertex,
the weights are
$$
                    0,\ 1,\ 0,\ 1,\ 2,\ 3,\ 2,\ 1,\ 0,\ 1,\ 0.
$$
Read from the other end this list is unchanged. On orienting the cycle,
its successive differences give the Paley tournament and its weighted
level-11 series recovers the two torus coordinates. The [integer
classification](torus-eleven-integer-lifts.md) proves that 11 is the only
cycle length with **one** such orbit at one unit per edge on average.
Average one is an extra normalization. The floor readings specify the
distances, which cannot detect adding a constant to all weights.

The starting points are the [prime exchange](zeckendorf-walsh-39.md),
the [torus normal form](../05-knowledge/results/catalan_carmichael_torus11_runner_20261129/README.md),
the [floor boundary correction](../05-knowledge/results/arithmetic_braids2_20260917_floor_reciprocity.md)
and the [marked level-11 dessin](../05-knowledge/results/level11_dessin_golden_torsion_20261005.md).
The [controlled forgetting principle](../00-navigation/META-PATTERNS.md#controlled-forgetting-and-unlabeled-quotients-require-a-sidecar)
matters twice. Passing to the abstract group loses adjacency. Passing to
the three totals loses the separation of a chord. Retain the placement
in the first case and the antipodal pair of summands in the second.

## 1. Recover adjacency without naming a generator

The exponent rows $(2,7),(3,5)$ have sums 9 and 8 and determinant $-11$.
With $u=x/y^2$ the outputs are $u^2y^{11},u^3y^{11}$, so the kernel is
$$
 K=\{P_b=(\zeta^{2b},\zeta^b): b\in\mathbb Z/11\},\qquad
 \zeta=e^{2\pi i/11}.
$$
Multiplication adds indices. The five possibilities for an unoriented
generator are interchangeable by abstract automorphisms. For the flat
phase metric, the squared lengths times $11^2$ at separations 1 through
5 are $5,20,34,25,26$. The shortest differences give $P_{b\pm1}$.

**An affine test.** Take the convex hull in $\mathbb R^4$. Two points
are neighbors on the cycle if and only if they occur together in
**nine facets**. The other pairs lie in three or four facets.
Indeed an affine functional on $(e^{2it},e^{it})$ is a real trigonometric
polynomial of degree at most two. Multiplication by $e^{2it}$ converts
it to a polynomial of degree at most four, so any five sampled points
are affinely independent. For four given points the unique cutting
functional up to scale restricts to
$\prod_{\nu=1}^4\sin((t-t_\nu)/2)$. Its sign alternates. All remaining
points are on one side precisely when the four vertices consist of two
disjoint consecutive pairs. Thus the 44 facets are the unions of two
disjoint cycle edges.

An adjacent pair is one of those edges in eight ways and is split
between the two edges in one more way. A nonadjacent pair has two
choices of incident edge at each end. At distance two, one of the four
choices has a common endpoint. This gives $9,3,4,4,4$ by distance.
The full combinatorial symmetry group is dihedral since this test
recovers the cycle and rotations and reflections act on the hull.
Complex conjugation reverses the cycle. The positive second phase
chooses a direction once the original coordinates are restored.

This argument for facets works for regular samples of size $n\ge7$,
with $n-2$ replacing nine. At five the hull is a simplex, and even
the flat phase metric ties. In particular this rule concerns a specific
embedding, with a genuine small exception.

## 2. Keep the pairs in the three floor sums

Take $n=2r+1\ge3$, $T=\binom{n-1}{2}$, $T_k=k(k+1)/2$, and
$1\le j\le r$. Pair $j$ with $n-j$. Define
$$
\begin{aligned}
 A_j&=\lfloor j^3/n\rfloor+\lfloor(n-j)^3/n\rfloor,\\
 B_j&=\sum_{i=1}^{n-1}\big(\lfloor ij/n\rfloor+\lfloor i(n-j)/n\rfloor\big),\\
 H_j&=\#\{(x,y)\in\mathbb Z^2:x\in\{j,n-j\},\ 1\le y\le2T,\ x^3\le ny\}.
\end{aligned}
$$
Summing $H_j$ over $j$ counts $\sum_{y=1}^{2T}\lfloor\sqrt[3]{ny}\rfloor$
by columns. Draw the abstract cycle as a convex polygon and count the
chords crossing $(0,j)$ in the interior. Choosing one vertex in each
open arc gives $D_j=(j-1)(n-j-1)$. With $g=\gcd(j,n)$ and
$\delta=[n\mid j^3]$ the exact formulas are
$$
 A_j=2T-3D_j+\delta,\qquad
 B_j=T+g-1,\qquad H_j=2T+3D_j+\delta .
$$
Indeed $(j^3+(n-j)^3)/n=n^2-3j(n-j)$ is integral. Flooring loses
$1-\delta$. Each row of $B_j$ gives $i-1+[n\mid ij]$.
For $H_j$, a row contributes $2T-\lfloor x^3/n\rfloor+[n\mid x^3]$
since $(n-1)^3/n=2T+1-1/n$. This keeps the common boundary in both
counts. One also gets $A_j-\delta=2T_r+6T_{r-j}$ by expansion.

Two tests follow, including at composite odd sizes.
$$
 \begin{aligned}
 H_j-A_j&=6D_j &&\text{vanishes exactly for adjacency},\\
 4B_j-A_j-H_j&=4(g-1)-2\delta &&\text{vanishes exactly for a generating step}.
 \end{aligned}
$$
The second test works because $\delta=1$ forces $g>1$. Its vanishing at
**every** $j$ is equivalent to primality. Cubic boundary absence alone
misses 15, while 9 has a boundary at 3. A generating step orders the
vertices $0,j,\ldots,(n-1)j$. In this order $i-1$ counts free chords
ending at position $i$ after fixing the directed Hamiltonian path.
Thus $B_j=T$ has exactly the [marked triangle interpretation](../05-knowledge/results/triangular_tiling_amgm_umbral_scc_20261204/README.md).
No assumption about the number of paths per isomorphism class enters.

At a prime $p$ all corrections vanish. Each four-subset determines one
crossing pair of chords, and each crossing is counted twice in the sum
over chords. Consequently $p\sum_j D_j=2\binom p4$ and
$$
 (\sum A_j,\sum B_j,\sum H_j)=
 \left(\frac{(p-1)(p-2)(p+1)}4,
 \frac{(p-2)(p-1)^2}4,
 \frac{(3p-5)(p-2)(p-1)}4\right).
$$

| $j$ | $A_j$ | $B_j$ | $H_j$ | $D_j$ | $R(j)$ |
|---:|---:|---:|---:|---:|---:|
| 1 | 90 | 45 | 90 | 0 | 10 |
| 2 | 66 | 45 | 114 | 8 | 18 |
| 3 | 48 | 45 | 132 | 14 | 24 |
| 4 | 36 | 45 | 144 | 18 | 28 |
| 5 | 30 | 45 | 150 | 20 | 30 |
| total | 270 | 225 | 630 | 60 | 110 |

## 3. Integer realizability at three scales

**One chord.** AM–GM on the open arc populations bounds
$4D\le(n-2)^2$. A nonnegative integer $D$ occurs exactly when
$(n-2)^2-4D$ is an odd square. Its positive root is $n-2j$.
Including the endpoints changes the product to
$$
 R(j)=n-1+(H_j-A_j)/6=j(n-j)\quad(j\ne0),\quad R(0)=0.
$$
Extend by $R(-j)=R(j)$. This is also $n$ times effective resistance
on a cycle of unit resistors, by the two parallel paths.

**Three vertices.** For consecutive positive arcs $u,v,w$ summing
to $n$ put $(a,b,c)=(R(u),R(v),R(w))$. Then
$$
 (X,Y,Z)=\tfrac12(a+b-c,b+c-a,c+a-b)=(uv,vw,wu).
$$
So triangle inequalities hold strictly. Conversely require $X,Y,Z$
to be positive integers and
$\sqrt{XZ/Y},\sqrt{XY/Z},\sqrt{YZ/X}$ to be positive integers summing
to $n$. These are necessary and sufficient since they recover the arcs
and $a=X+Z,b=X+Y,c=Y+Z$. At 11 the triple $(10,10,10)$ passes the
individual chord and ordinary triangle tests but fails this one.

**All shifts.** Write $c_i$ on edge $\{P_i,P_{i+1}\}$. Require
$\sum_i(c_i-c_{i-j})^2=R(j)$ for every $j$. This uses a standard
Euclidean squared distance between cyclic translates. The choice is
motivated by the Laplacian $\Delta R=2{\bf1}-2n e_0$, which forces
the first differences of $c$ to have constant off-zero autocorrelation.
The [proof for all lengths](torus-eleven-integer-lifts.md) gives
exactly the eleven translates $c^{(b)}_i=c_{i-b}$ of the displayed
vector at 11 with nonnegative integer weights averaging one.
At distance $d=0,1,2,3,4,5$ from the marked vertex to the nearer
endpoint of an edge, the weight is respectively $0,1,0,1,2,3$.
This explicitly defines the inverse to finding the unique equal pair.
Moreover $\|c^{(a)}-c^{(b)}\|^2=R(a-b)$, so nearest neighbors
among the eleven vectors give back the original cycle.

Even the full Laplacian can be read from the matrix of floor distances
$M_{ab}=R(a-b)$ without any choice of origin or orientation. Indeed
$\Delta M=2J-2nI$, with $J$ all ones. The right side is invertible on
the sum-zero space, and $M$ has a positive constant row sum. Thus
$M$ is invertible and $\Delta=(2J-2nI)M^{-1}$.

There is also a tournament characterization. Orient the base cycle
and define the sign at displacement $j$ from $b$ by
$c^{(b)}_{b+j}-c^{(b)}_{b+j-1}$. Zero occurs only at the vertex itself.
The positive displacements are $Q=\{1,3,4,5,9\}$. Since $-Q$ is the
complement among nonzero displacements this orients each pair exactly
once. Among the $2^5$ translation-invariant tournaments on this oriented
cycle, **only this one** has signs admitting a nonnegative integer
primitive of mass 11 in this convention. The [signed triangular
sum argument](torus-eleven-integer-lifts.md#4-why-252-sign-choices-can-reduce-to-one)
proves it independently of the squared distances. Reversing the orientation
reverses all arrows while keeping the same undirected weights.

## 4. What the newform sees

**CITED.** The normalized weight-two newform on $\Gamma_0(11)$ is
$$
 f(q)=\eta(\tau)^2\eta(11\tau)^2
 =q\prod_{m\ge1}(1-q^m)^2(1-q^{11m})^2=\sum_{N\ge1}a_Nq^N,
 \qquad q=e^{2\pi i\tau}.
$$
See [Li, p. 20](https://www.math.columbia.edu/~chaoli/EC4d.pdf#page=20),
[Elkies, conductor 11](https://people.math.harvard.edu/~elkies/nature.html)
and the [earlier coefficient work](../05-knowledge/results/level11_short_20260922.md).
The following calculations use that input.

**Cycle determinant.** On $\mathbb P^1(\mathbb F_{11})$ let $P$ be
the permutation matrix of $j\mapsto j+1$ fixing infinity. Its Laplacian
$L=2I-P-P^{-1}$ is that of the cycle plus an isolated point. Then
$$
 \det((1-t)^2 I+tL)
 =\det(I-tP)\det(I-tP^{-1})=(1-t)^2(1-t^{11})^2.
$$
Multiplying at $t=q^m$ and restoring the leading $q$ gives the newform.
The isolated point supplies the factor $(1-t)^2$. The determinant
forgets the direction and even which of the five step cycles was used.

**The same eleven branches.** Put $t=e^{2\pi i\tau/11}$. On the
diagonal target $(q,q)$ of the torus map the preimages are precisely
$$
             ((\zeta^j t)^2,\zeta^j t),\qquad j\bmod11.
$$
A positive loop in $q$ advances by one. With
$S:\tau\mapsto-1/\tau$ and $T:\tau\mapsto\tau+1$, the
[eta transformation law](https://dlmf.nist.gov/23.18#E5)
gives, writing $F(\tau)=f(e^{2\pi i\tau})$,
$$
 (F|_2 ST^j)(\tau)=-\tfrac1{11}F((\tau+j)/11)
                  =-\tfrac1{11} f(\zeta^j t).
$$
Indeed $\eta(-1/\tau)^2=-i\tau\eta(\tau)^2$ and the other
factor uses $\tau/11$. The slash contributes $\tau^{-2}$ before
translation. Thus $B_j(t)=f(\zeta^j t)$ are rescaled cusp expansions
with exactly the torus monodromy. Fix $j=0$ by the positive real
branch for real $0<q<1$.

**Recover the coordinates.** With the orientation fixed, label each
edge by its initial vertex. Form
$$
 G_b(t)=\sum_i c_{i-b}B_i(t),\qquad U_k=\sum_i c_i\zeta^{ki}.
$$
Then $[t^k]G_b=a_k\zeta^{kb}U_k$. For $11\nmid k$, $U_k\ne0$
because $c$ is nonconstant and the only rational relation among
these eleven powers is the constant relation. In fact
$(1-\zeta^k)U_k=\sum_i\chi(i)\zeta^{ki}$, so
$|U_k|^2=11/(2-\zeta^k-\zeta^{-k})$.
As $a_1=1,a_2=-2,a_{11}=1$,
$$
 \boxed{\left(\frac{[t^2]G_b}{[t^2]G_0},
              \frac{[t]G_b}{[t]G_0}\right)=P_b},
 \qquad [t^{11}]G_b=11 .
$$
Any series with both initial coefficients nonzero would read the two
phases. What ties this particular form to the integer weights is the
following independent recovery of their **signs**.

**Parity orientation.** By [Euler's pentagonal identity](https://dlmf.nist.gov/27.14#E4)
and squaring in characteristic two, $a_N$ can be odd only if
$$
 12N=(6k-1)^2+11(6l-1)^2\quad\text{for some integers }k,l.
$$
Reducing modulo 11 leaves only zero and $Q$. Multiple representations
could cancel, so existence in each class needs a separate check.
The first odd terms, from the finite product through degree 31, are

| residue | 0 | 1 | 3 | 4 | 5 | 9 |
|---|---:|---:|---:|---:|---:|---:|
| first index | 11 | 1 | 3 | 15 | 5 | 31 |
| coefficient | 1 | 1 | $-1$ | $-1$ | 1 | 7 |

For distinct vertices $b,i$, orient $b\to i$ if some odd coefficient
has index $i-b\bmod11$. Exactly one direction qualifies and the sign is
$c_{i-b}-c_{i-b-1}$. Thus the newform and the integral edge problem
independently select the same tournament. Parity alone loses the second
mode since $a_2$ is even. It also leaves five possible step sizes if
the original placement is forgotten.

There is a third reading via [THM-4592, the period-five Fibonacci
torus](../01-canon/theorems/THM-4592-the-eleven-squares-fibonacci-torus-is-the-period-five-collatz-cycle-set.md).
Read a cyclically admissible five-bit word (no adjacent ones, including
across the seam) as $\sum_{i=0}^4 w_i4^{4-i}\bmod11$. Singletons give
$\langle4\rangle=Q$, doubletons give $(1+4^2)Q=6Q=-Q$, and the zero
word gives 0. These are the three values of the difference sign.
Word rotation multiplies the index by 4. The cycle successor **adds**
1. They act differently on the same eleven labels.

### All powers of the good prime 3 from directed walks

Let $W_k(b,i)$ count length-$k$ directed walks from $b$ to $i$ in
the tournament above, allowing revisits. Then for every $k\ge1$,
$$
 \boxed{W_k(b,i)-W_k(i,b)=a_{3^{k-1}}(c_{i-b}-c_{i-b-1}).}
$$
Every walk imbalance is a multiple of the same signed difference.
The multipliers start with $1,-1,-2,5,1,-16$.

**Proof.** Take the adjacency matrix $A_{ib}=[i-b\in Q]$ with target
row first. Then $A-A^T$ has entries $\chi(i-b)$ and
$$
                        A^2+A+3I=3J
$$
where $J$ is all ones. Indeed the ordered sums of two elements of $Q$
hit each element of $Q$ twice, each element of $-Q$ three times,
and never hit zero. Multiplication by $Q$ reduces this to checking 1
and $-1$. The nonconstant Fourier modes therefore have eigenvalues
$\alpha=\sum_{j\in Q}\zeta^j$ and $\bar\alpha$, roots of $X^2+X+3$,
each five times. This is exactly the [good-prime polynomial at 3](../05-knowledge/results/level11_prime_area_2_3_11_20261204/README.md#the-level-11-reading)
since $a_3=-1$.

Subtract the transposed matrix recurrence, using $A^k J=5^k J$.
For $M_k=A^k-(A^T)^k$ this gives $M_0=0$, $M_1=A-A^T$ and
$M_{k+2}=-M_{k+1}-3M_k$. The
[Hecke prime-power recurrence](https://uva.theopenscholar.com/files/ken-ono/files/010.pdf#page=8)
for the normalized form of weight two, trivial character and $3\nmid11$
gives the same recursion with $a_1=1,a_3=-1$. This proves the identity.

The contrast never vanishes off the diagonal, since
$a_{3^r}\equiv(-1)^r\bmod3$. For each fixed source, the least total
mass of a nonnegative integer edge primitive of the walk imbalance
is $11a_{3^{k-1}}$ for a positive multiplier and $22|a_{3^{k-1}}|$
for a negative one. This follows by scaling the two primitives of
minimum zero. The [exterior-algebra calculation](torus-eleven-wedge.md)
gives the exact correction for Hamiltonian paths, the associated
arc-flip polynomial and a returning gain of two.

## 5. Primes, regular polygons and fields of definition

For an odd prime $p$ take $\xi=e^{2\pi i/p}$. Applying the nontrivial
Fourier mode to $\Delta R=2{\bf1}-2p e_0$ yields
$$
   \sum_{j=0}^{p-1}j(p-j)\xi^j
       =\frac{-2p}{2-\xi-\xi^{-1}}.
$$
This one number generates $\mathbb Q(\xi+\xi^{-1})$, of degree
$(p-1)/2$. On the cyclotomic points, an automorphism with multiplier
$a$ preserves the undirected step-one relation exactly for $a=\pm1$.
The real subfield is therefore also the minimal field of definition
of that particular edge relation within the cyclotomic extension.
For 11 the five conjugate cycles partition the 55 unordered pairs.
The same Fourier number at 11 is $-2|U_1|^2$.

By [Gauss–Wantzel](https://web.williams.edu/Mathematics/lg5/394/LS12.pdf),
a regular prime polygon is constructible with straightedge and compass
exactly when $p-1$ is a power of two. For prime $p$, this means a
Fermat prime, since any odd factor greater than one in the exponent
of 2 gives a factorization of $2^a+1$. At 11 the real degree is five,
so finding the cycle **given** its points does not construct a regular
hendecagon from a unit segment. Of the three average-one lengths
$5,7,11$, only 5 is constructible.

Over $\mathbb F_q$ of characteristic different from 11, Frobenius
multiplies indices by $q$. The edge relation descends exactly at
$q\equiv\pm1\bmod11$, and every vertex is rational exactly at
$q\equiv1$. For a Fermat number $2^{2^s}+1$ the residues start at
3 and then repeat $5,6,4,10$, by squaring the power of two. In
particular over the prime field of size 65537 the undirected relation
descends and only the identity vertex is rational. This uses no
hypothesis on further Fermat primes.

## Reproduction and scope

Run `python3 -B 04-computation/experiments/torus_eleven_cycle.py`
from the repository root. See the [source](../04-computation/experiments/torus_eleven_cycle.py)
and [captured output](../04-computation/experiments/torus_eleven_cycle.txt).
**FINITE-EXACT** checks include every four-subset of the kernel, all
odd sizes 3 through 151 for the paired sums, all triples of allowed
nonzero distances for odd sizes through 31, both integrated characters
for primes through 151, all weak compositions at eleven, the
12-point determinant, the product through degree 330, walk contrasts
through length 40 with separate eta checks through $3^7$, and all
1024 even masks. The all-size conclusions use the proofs. No claim of
literature priority or of coverage of any unrelated conjecture is made.
