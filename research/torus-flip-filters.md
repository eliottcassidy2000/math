# A metagraph rank test using flips and induced splits

**PROVED.** A finite matrix formed from the flip metagraph, a
two-flip incidence and the ordered split relation detects exactly
whether a given height occurs. There is a simultaneous test for a
specified pair of rooted registers. Its construction needs neither
tilings over a class nor any list of node heights. The rank test
is over the rationals. No efficiency or unmarked-simple-graph
reconstruction claim is intended.

**OPEN.** Singularity at every required target is
[Chan–Pak, Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17)
in different coordinates. The [fixed-register brackets](torus-port-bridge.md)
give explicit families for a stronger sufficient test.

The starting observations are
[THM-5271, flip potential](../01-canon/theorems/THM-5271-the-count-is-a-potential-on-the-flip-metagraph-the-seam-ladder-implies-chan-pak-the-microcosm-3-1-6-1-21-the-square-sum-cycle-at-32-and-the-order-10-near-join-reach.md),
[THM-076, Walsh factorization](../01-canon/theorems/THM-076-walsh-ocf-factorization.md)
and the [local wedge test](walsh-even-path-support-local-wedge-determinant-register.md).
The new device uses the **transitive class** as the only initial
indicator in each order. A logarithm isolates connected supports.
Two commuting operators then isolate precisely the required shapes,
without supplying them as part of the graph data.

## Input and construction

Use one vertex per tournament isomorphism class in each order
including zero. Keep the converse separate unless isomorphic.
Use these incidences with multiplicity, including loops.

* $A$ sums over one arc reversal of a representative.
* $W$ sums over unordered pairs of distinct reversals that share
  a vertex, recording their final class. Equivalently mark that
  bit on the two-step walks in the labelled cover and divide by two.
* A split records the classes induced by $S$ and its complement
  for every subset $S$, in order. Write $f*g$ for summing the
  product of the corresponding class functions over these records.

These rules descend because relabelling bijects every set of choices.
The pair incidence belongs to the original comparisons. Merely
counting length-two walks in the simple quotient drops that mark.
For $d$ vertices put $l=\binom d2$, $w=d\binom{d-1}2$ and form

$$
 D=(lI-A)/2,\qquad J=(wI-2(d-2)A+W)/4 .
$$

Use the split algebra truncated at the largest order of interest.
Its unit is the empty indicator $\mathbf e$. It is associative by
ordered three-way splitting. Set

$$
 G_d=\frac{2^{\binom d2}}{d!}\mathbf1_{\rm transitive},\qquad
 C=\log_*G=\sum_{j\ge1}(-1)^{j-1}(G-\mathbf e)^{*j}/j.
$$

Here $G_0=1$ and all series truncate degree by degree. Set $s_1=1$,
$s_d=-d^{-1}\sum_{i=1}^{d-2}s_i s_{d-1-i}$ for $d>1$.
For $0\le i\le L$ write
$P_{L,i}(t)=\prod_{0\le j\le L,\ j\ne i}(t-j)/(i-j)$.
Define a class function $B$ as follows.

$$
 B_{2r}=0,\quad B_1=1/2,\qquad
 B_d=\frac{2^{1-d}}{s_d}
 P_{l,d-1}(D)P_{w,d-2}(J)C_d
 \quad(d\ge3\text{ odd}).
$$

The matrix $L$ acts by $Lf=B*f$. Its row at $U$ is supported
strictly below the order of $U$, **only at opposite parity**.
This last fact halves the order types of the allowed steps.

## Why the filters work

Lift functions temporarily to the orientation cube. On the monomial
of edge signs indexed by a set $E$, $(I-F_e)/2$ has eigenvalue
$[e\in E]$ where $F_e$ reverses comparison $e$. Sum once to get
$D$, and sum products over incident pairs to get $J$. Hence the
joint eigenvalues are $|E|$ and $\sum_v\binom{\deg_E v}2$.
Both operators preserve the class subspace. In particular their
commutation survives passage to the quotient.

The Walsh coefficient of $G_d$ at $E$ is the expectation of the
sign product in a uniform total order. The relative orders within
disjoint components are independent. Hence this coefficient is
multiplicative over connected components, including isolated vertices.
The coefficient in $C_d$ vanishes unless $E$ connects **all** $d$
vertices, in which case it stays unchanged. Indeed a split contributing
to the coefficient must keep each component whole, so for $k$ components
the multiplier is $\sum_j(-1)^{j-1}(j-1)!\,{k\brace j}=[k=1]$,
by $\log(\exp t)=t$.

On connected supports $D=d-1$ requires a tree. Every such tree has

$$
 J=d-2+\sum_v\binom{\deg_E v-1}2,
$$

so $J=d-2$ now requires a path. Without connectedness the two
numbers alone fail. A square and an isolated point have the same
two readings as a path on five vertices. Without the second test a
four-leaf star survives the tree condition and has nonzero coefficient
(the position of its centre gives alternating signs with mean $1/5$).

Orient the sign variables on a path in traversal order. The expected
product is $s_d$. Put the maximum of the random ordering at each
possible position. The two end positions cancel for $d>1$ and
each interior position supplies one minus sign and two independent
shorter products. This gives the recurrence above, so even terms
vanish and the odd terms have strict alternating signs, by induction.
On reversing a whole odd-order path its two traversals have the same
sign. Changing the reference convention for a comparison changes
both the coefficient and the monomial sign. Thus the normalized
$B_d$ is exactly $2^{-d}$ times the sum over linear orders of the
products of their successive comparison signs. The singleton is
handled separately. This description is for the proof only.

## An unweighted target equation and its parity reduction

For a candidate class $U$ and integer $N>0$ attach one source
and one output to the descending graph. Use the matrix

$$
 \mathcal D(U,N)=
 \begin{pmatrix}
 I-L^{\mathsf T}&-\mathbf e_U\\
 2\mathbf e_{\varnothing}^{\mathsf T}&-N
 \end{pmatrix},
$$

where $\mathbf e_U$ is the coordinate vector. **Test rank only.**
The direct sum over eligible $U$ is singular exactly when the answer
is yes. All entries come from the incidences above and the target.
The upper left block is unipotent. For a proof, its inverse expands
as a finite geometric series. The return from a nonempty $U$ to
the empty class picks out the sum over ordered partitions into
nonempty sets, each contributing the product of its $B$ entries.

To identify the return, in a linear order expand the product of
$(1+\sigma_{ij})/2$ over successive pairs. Each chosen subset of
signs cuts the order into consecutive runs, including singletons.
For fixed ordered vertex sets of the runs the term after summing
their internal orders is twice the product of their $B$ entries,
because the full denominator is $2^{d-1}$. The product before
expansion was the indicator of a directed spanning path. Hence
the final scalar equation is equivalent to $H(U)=N$. This proves
the equivalence without using node totals as input or evaluating
them in the accompanying experiment.

There is a smaller equivalent test. In even and odd order coordinates
write $L=\left(\begin{smallmatrix}0&X\\Y&0\end{smallmatrix}\right)$.
Eliminating odd coordinates in the source equations leaves

$$
 (I-(XY)^{\mathsf T})z_{\rm even}
 =t\left((\mathbf e_U)_{\rm even}
           +Y^{\mathsf T}(\mathbf e_U)_{\rm odd}\right),
 \qquad 2z_{\varnothing}=Nt.
$$

The same even operator serves both parities. The nilpotent part
drops order by at least two in the graph direction. Weighting the
absolute values by a sufficiently steep geometric weight in order
makes this finite recursion a strict contraction in a weighted sup
norm. This guarantees a unique response to a source. It does not
force the last equation. Compare the
[pinned forest contraction](torus-forest-pentagon.md), where root
ownership decides whether a contraction exists at all.

### Limits on the orders to test

By [Busch, Corollary 1](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v13i1n3/pdf/#page=4)
a strong component of order $d$ contributes at least $5^{(d-1)/3}$.
Heights multiply over strong components by concatenation. Discard
singleton components, and use $d\le3(d-1)/2$ for every remaining
component. Thus for general $N>1$ one can stop at
$\lfloor(9/2)\log_5 N\rfloor$ vertices. For a prime or $7p$ with
$p$ prime, any witness has just one nonsingleton strong component,
by [THM-1370, verified spectrum omissions](../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md).
Use strong $U$ only and stop at $\lfloor 1+3\log_5 N\rfloor$.
Adding a source reverses order parity at the same height.
Thus **both 7 and 21 are absent in both parities**. Their arithmetic
roles differ. Seven is the missing prime and 21 is its product
with the smallest nontrivial height. Strong-only parity comparisons
require separate witnesses, as in the
[earlier parity study](../05-knowledge/results/chanpak_even_odd_order_metagraph_20261209.md).

The entire conjecture is now a question on these decorated metagraphs.
Require singularity for each $N=p,7p$ for primes $p\ge5$, $p\ne7$.
Use the [finite bases 49, 63 and 343](torus-return-digits.md)
and the triangle. Indeed powers of seven of exponent at least two
factor using 49 and 343. A lone seven can be paired with another
prime at least five or with two threes. The only exceptions are
7 and 21. Conversely the conjecture includes every displayed test.

## Two observations at the same root

For a partner $(b,V)$ of the [bracketing construction](torus-port-bridge.md)
use strong $U$ of order at most $\lfloor1+3\log_5 b\rfloor$.
Use the additional incidence from a marked class $(U,i)$ to
$U'$ obtained by [MK](torus-register-gaps.md#when-a-plane-is-a-pair-of-actual-registers).
The first new vertex beats only $i$, the second beats only that
new vertex. Forget the mark at the output. Raise the order cutoff
for the operator by two. Make **one** system per marked candidate

$$
 (I-L^{\mathsf T})z=t\mathbf e_U,\qquad
 (I-L^{\mathsf T})z'=t\mathbf e_{U'},\qquad
 2z_{\varnothing}=bt,\qquad 2z'_{\varnothing}=(b+2V)t.
$$

A nonzero kernel is equivalent to physical realization. Indeed
$t$ cannot vanish on a nonzero solution, and MK reads the ordinary
height plus twice the free register at precisely this mark.
For completeness, if the mark lies in the strong component $S$
of an ordered decomposition $P\to S\to Q$, the ordinary and free
registers are

$$
 H(P)H(S)H(Q),\quad H(P)u_S(i)
       \sum_{A\subseteq Q}H(A)H(Q\setminus A)
$$

by the [ordered split formula](torus-register-gaps.md).
Odd $V$ forces $Q$ empty by pairing complements. Primitivity forces
$H(P)=1$, so removing $P$ keeps both registers. This explains
why strong candidates suffice for this test too.

Take the direct sum over all partners, all eligible classes and all
mark orbits. A column-rank defect for one prime suffices for **both**
lanes at that prime. Separate defects for the two readings at different
marks would not do. A full-rank result would exclude this family alone.

The [replay](../04-computation/experiments/torus_flip_filters.py)
checks the filters on edge sets, the connected logarithm multiplier
and the sign recurrence. It never runs the rank test on a tournament.
