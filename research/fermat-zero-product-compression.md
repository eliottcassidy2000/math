# Sparse zero products on Fermat numbers and the actual pair at 1

**PROVED.** Write \(n\ge3,\ k=2^n,\ P=2^k+1\).
Take two sums modulo \(P\)
\[
        X=\sum_{i=1}^p c_i 2^{a_i},\quad
        Y=\sum_{j=1}^q d_j 2^{b_j},\quad
        X,Y\ne0,\quad XY=0 ,
\]
with nonzero integer coefficients and arbitrary integer exponents.
Write \(s=p+q,\ T=(\sum|c_i|)(\sum|d_j|),\
H_0=1+\lfloor\log_2 T\rfloor\).
Uniformly over these products,
\[
                  n\le \log_2 H_0+O(\sqrt s\log(2s)).           \tag{1}
\]
In particular for fixed \(0<\epsilon<1\) and coefficients with
\(\log_2|c_i|,\log_2|d_j|\le k^{1-\epsilon}\),
\[
                      s\gg_\epsilon(n/\log(2n))^2.             \tag{2}
\]
Indeed we may suppose \(s\le n^2\) for this deduction. Then
\(\log_2 H_0\le (1-\epsilon)n+O(\log(2n))\).

At a prime the hypothesis never occurs. The point is to bound the
complexity of an actual witness on the composite side, where a
field argument for products of partial sums is unavailable.
The earlier [one-word compression](fermat-support-compression.md)
and [two-word extension](fermat-joint-sparse.md) used a field at
that step. Here we lift a *subset of the carry records* to a
field before doing a sampling round. The lift preserves nonzero
residues, even zero divisors. An unbalanced pair of supports
requires unequal sampling rates.

## What this says at 1 and 27

* Each [adjacent pair](fermat-adjacent-marks.md) in the original word
  lies at 1 and satisfies \(y(y+1)=0\) with both factors nonzero.
  If either member has a representation by \(w\) blocks, then
  \(s\le2w+1\) by adding or subtracting one. Thus **each member**
  requires \(\gg_\epsilon(n/\log(2n))^2\) blocks of length at most
  \(\lfloor k^{1-\epsilon}\rfloor\). A block is any signed integer
  of the corresponding bit length times a power of two. Overlaps
  and negative shifts are allowed.
* More generally if \(U^2=V^2\bmod P\) and \(U\ne\pm V\bmod P\),
  use \((U-V)(U+V)=0\) to get (2) on the combined number of blocks
  in \(U,V\), with a factor two in the conversion. This includes
  every additional point on the [Fermat circle](fermat-nim-blocks.md#a-circle-and-a-collatz-obstruction-from-the-same-inequality)
  by taking \(U=2^{k/2}y,V=x\).
* With individual signed powers as blocks there are effective floors
  for all \(n\ge33\). A zero product as above needs **32** terms
  in total. A nontrivial equality of squares needs **28** in total.
  Taking \(U=2y+1=2(y+1)-1,\ V=1\), each member of the adjacent
  pair needs **26** terms. For finite blocks see also the explicit
  [simultaneous norm estimates](fermat-nim-blocks.md).

## Carry records and a lift retaining reduction

Apply the [carry procedure and potential](fermat-sparse-torsion.md#recording-the-carries)
to the \(T\) signed monomials in \(XY\), with each coefficient
expanded by multiplicity and each original position reduced into
\([0,k)\) using \(2^k=-1\). Keep the indices of the representative
on each doubling, choosing the lesser carry height before incrementing.
Every carry of height \(h\) uses at least \(2^h\) leaves.
All terms disappear since a nonempty signed sum at distinct
positions in \([0,k)\) cannot be zero modulo \(P\). Record each
comparison, whether a doubling or cancellation, in the system
\[
              R a=K k+\delta,\qquad
       \|R_j\|_1\le4,\quad |K_j|\le3,\quad |\delta_j|\le H_0.    \tag{3}
\]
Here \(a\) collects both sets of positions, and each row of \(R\)
is the difference of two left-right pairs of coordinate vectors.
We can assume \(k>H_0\) throughout the proof of (1). The bound
on \(K_j\) follows from the position range and heights.
The sign adjustment in the comparison is \((-1)^{K_j}\).

We will substitute integer affine expressions in (3). Here is the
lifting rule for any resulting subsystem
\[
                   R'x=K' k+\delta'.
\]
If the rank is \(r\), suppose all its \(r\)-minors are less than
\(k\) in absolute value and every \((r+1)\)-minor of \([R'\ K']\)
vanishes. Then for a positive \(D<k\) there exists an integral
vector \(u\) with \(R'u=D K'\), by a basis minor and Cramer's rule.
Take \(D=1\) at rank zero. Put \(g=(D,k),\ c=D/g\) odd,
\(Z=2^{1/c}\), and \(\zeta\) a primitive \(2g\)-th root of unity.
For \(e=c^{-1}\bmod 2k\) use
\[
              2^{x_i}\ \longmapsto\
              \zeta^{e u_i} Z^{(D x_i-k u_i)/g},\qquad
              2^k\longmapsto -1 .                              \tag{4}
\]
Treat \(k\) as a named exponent in affine expressions, and keep
ordinary constant powers of two unchanged. The lifted expressions
reduce back to the original residues by \(\zeta\mapsto2^{k/g}\)
and \(Z\mapsto2^e\), as in the
[simultaneous phase lift](fermat-nim-blocks.md#preserve-the-simultaneous-phases).
Negative exponents are harmless since 2 is invertible. A row of
\(R'\) applied multiplicatively to the replacements gives exactly
\((-1)^{K'_j}2^{\delta'_j}\), since \(eD=egc\) and \(ec\) is
odd. Hence every comparison in the subsystem, including its sign
and height, holds in characteristic zero once its fixed offsets
are restored.

One convenient sufficient condition is that all rows including
\(K',\delta'/H_0\) have absolute sum at most \(B\), and
\(k>H_0 B^{r+1}\). In an augmented minor with independent selected
columns replace \(K'\) by \(-\delta'/k\), using the actual solution.
The determinant is then smaller than one by the row bound, so
the original integer minor vanishes. Dependent columns cause no issue.

## Compressing the comparison system

For the proof of (1) pass to a pair of subwords of minimal total
number of terms with nonzero values and zero product, using the
original coefficients. Neither side has a nonempty zero subsum,
since it could be deleted. Neither \(s\) nor \(H_0\) increases.
We use the block substitutions of
[the earlier sampling proof](fermat-support-compression.md#3-fewer-variables-with-controlled-coefficients).
At a stage there are \(m\) active variables. Each original position
is a single active variable plus an offset, or just an offset.
Offsets use only permanent variables, \(k\), and a constant, with
integer coefficients. Their norm is the absolute coefficient sum,
weighting the constant by \(1/H_0\). Start with one active variable
per term and zero offsets. Each active block contains positions of
\(X\), of \(Y\), or of both (mixed).

Throughout the following argument we can lift **simultaneously all
rows whose active part vanishes**, using (4) on permanent variables
only. If the sufficient size condition ever fails we already have
(1), as quantified below.

### Which pairs of blocks have a comparison?

Give each monomial its multiset of active indices, ignoring offsets,
with size at most two. Call this its type. If no comparison has
exactly one representative of type \(\{i,j\}\), then this entire type
cancels internally. All comparisons used for that cancellation have
zero active part. After stripping the common active monomial they
therefore give the same cancellation under the lift. This is why it
matters to lift one common subsystem.

Let \(x_i,y_i\) be the two sums of lifted offset terms of block \(i\),
including their signed coefficients. Each nonempty side is nonzero,
since it specializes back to a nonzero partial sum divided by a
power of two. For distinct \(i,j\), lack of an escaping comparison
therefore requires
\[
                         x_i y_j+x_j y_i=0.
\]
A pure \(X\) block and any block containing \(Y\) always have a
comparison. Among mixed blocks, lack of a comparison requires
opposite nonzero slopes \(x_i/y_i=-x_j/y_j\). Keep a larger
class from each opposite pair, breaking ties arbitrarily.
At least half the mixed blocks remain, with every pair having
a comparison. Division here is only in the lifted field.

### Edges and one sampling estimate

Write \(z_i\) for the active variables. A comparison for a pair
has active part
\(z_i+z_j-\sum_{v\in\nu}z_v\) with \(|\nu|\le2\) and target
multiset \(\nu\ne\{i,j\}\). An edge is any relation with active
part \(z_i-z_j\) or \(z_i\), up to sign, from a comparison or
a difference of two comparisons. A single variable gives an edge
to a fixed root. A vertex incident to an edge or promoted to a
permanent variable is called covered. Edges persist after promotions
for endpoints still active, possibly as root edges.

Here is the common estimate, including unequal sides. Assume
\(m\ge4096\). There is a partner pool of size \(a>32\sqrt m\).
For a given uncovered source \(i\) suppose at least \(a/9\) distinct
partners \(j\) supply comparisons with mutually distinct targets
avoiding \(i,j\). Every size-two target has a designated endpoint
in the partner pool, and its other endpoint can be anywhere.

Use three independent samples, each with independent inclusions.
Sample partners at rate \(p_0=32\sqrt m/a\), sample all vertices
as first labels at \(q_0=32/\sqrt m\), and the pool as second
labels at \(p_0\). Promote the union, at expected cost at most
\(96\sqrt m\). We claim each such source is covered with probability
above \(3/4\).

For this source assign each two-entry target one of its entries
as a label, using the other endpoint as a first label or the
designated endpoint as a second label. Capacities in these roles
are \(\lceil a/\sqrt m\rceil,\lceil\sqrt m\rceil\), respectively.
Hall's condition holds with that many copies, since a subfamily
using \(x,y\) distinct possible labels in the two roles has size
at most
\[
                 \min(a,xy)\le xa/\sqrt m+y\sqrt m .
\]
The product bound uses distinct targets. For a label of load \(l\)
sampled at rate \(\rho\), success means sampling this label and
at least one of its \(l\) partners. Its probability is at least
\[
  \rho(1-(1-p_0)^l)\ \ge\ \frac{\rho p_0 l}{1+p_0 l}
                       \ \ge\ \frac{1024l}{34a}.
\]
Indeed the two denominator bounds are \(34\) and \(34m/a\)
respectively. An empty or singleton target needs just its partner,
with \(p_0\ge1024/(34a)\). These events are independent over
labels and single tests since the partner sets are disjoint and
the three samples are independent. Thus failure has probability
at most \(\exp(-1024/(34\cdot9))<1/4\). Success leaves \(i\)
promoted or a relation with \(z_i\) minus at most one other
active variable, proving the claim.

### How to pay for rounds with very few partners

* If at least \(m/2\) blocks are mixed, use the mutually comparing
  selection of size at least \(m/4\). If half this selection is
  already covered, proceed to contraction. Otherwise, for each
  uncovered selected vertex use the other uncovered selected
  vertices as partners. These number at least \(m/9\).
  Targets avoid both source indices, since cancelling a shared
  index gives an edge. For fixed \(i\) two identical targets
  give an edge at their partners by subtraction. Use the common
  estimate with pool all \(m\) vertices.
* Otherwise at least \(m/4\) blocks are pure \(X\), after interchanging
  sides if necessary. Use all \(Y\)-bearing blocks as the pool.
  If \(a\le32\sqrt m\), promote the entire pool, including the
  case \(a=0\). Each remaining pure \(X\) block now has an edge.
  Indeed no escaping comparison for its singleton type would lift
  to \(x_i\widetilde Y=0\) with both factors nonzero. Here we use
  (4) again **after** promotion. Every term of \(Y\) now has only
  an offset.
* For the remaining case, call a pool vertex internally covered
  if it has a root edge or an edge within the pool. If at least
  half are internally covered, contract using only these edges,
  with no promotions. Otherwise use the internally uncovered
  partners for each uncovered pure \(X\) source. A target containing
  \(i\) leaves a pool or root edge at \(j\), since \(i\) is pure
  \(X\). A target containing \(j\) leaves an edge at \(i\). Equal
  targets give an internal edge by subtraction. Each size-two
  target has a \(Y\)-bearing endpoint. This proves all hypotheses
  of the estimate for the remaining \(a/2\) or more partners.

In a sampled round, expected coverage among the source set of
size at least \(m/4\), including any already covered, is at least
three quarters of that size. Discard outcomes with over
\(768\sqrt m\) promotions. Their probability is at most \(1/8\),
so some remaining outcome covers at least half the source set.

### Termination and the determinant bound

Contract edges using a minimal edge cover of the graph on vertices
with active neighbours, then use root edges on remaining isolated
vertices. A minimal edge cover is a disjoint union of stars, since
each edge has a degree-one endpoint. Express the leaves in terms
of the center, merging their blocks. At least half the covered
vertices leave the active list, counting promotions. Hence a usual
round decreases \(m\) by at least \(m/16\). An internal-only round
decreases the corresponding pool by at least a quarter. Neither
the number of \(X\)-bearing nor the number of \(Y\)-bearing blocks
can increase under these operations. Thus the product of \(m\)
and the two pool sizes, each truncated below at one, drops by
a constant factor while \(m\ge4096\). In an internal-only round
the chosen pool exceeds \(32\sqrt m\). There are \(O(\log(2s))\)
rounds. Promote everything once \(m<4096\).

Only the usual rounds and the final step cost promotions. The
geometric decay at those rounds gives \(O(\sqrt s)\) permanent
variables in total. For an offset norm bound \(H\ge1\),
promotion first adds at most 1. A relation uses at most two
records, each with four offsets and fixed norm at most 4 by
(3). Each position needs at most one substitution in a round.
Thus the new bound is at most
\(H+1+2(4(H+1)+4)\le32H\). All intermediate substituted rows
have norm \(s^{O(1)}\), including the fixed columns with the
given scaling. This proves the promised size control at every
lift. Failure of its sufficient condition gives
\(k\le H_0(s^{O(1)})^{O(\sqrt s)+1}\), exactly (1).

If all lifts succeed, the last one carries **every** comparison
to the field. The two full sums have nonzero reductions, yet
their product cancels to zero in a field. This contradiction
finishes (1).

## Effective numbers from the original records

Here take all coefficients in \(\{1,-1\}\). Use the
[carry budget](fermat-sparse-torsion.md#two-inequalities)
\(B(l,T)=\max\{\sum h_i:\sum(2^{h_i}-1)\le T-2\}\)
on \(l\) nonnegative integer heights. On any \(l\) comparison rows
we have \(\sum|\delta_j|\le B(l,T)\), from the potential proof there.
In each application below the number of terms is at least three.
For products both sides have at least two, since a single term
is invertible. A two-term equality of squares is trivial since
2 has order \(2k\) and \(2^k=-1\).

**Products.** The separate left and right column sums vanish, so
\(r\le s-2\). A minor on \(i\) left and \(j\) right columns is at
most \(\binom{i+j}{i}\) in absolute value, by Laplace expansion
into the two incidence matrices. Each square incidence minor is
0 or \(\pm1\), by expansion at a row with at most one entry or
by zero row sums. For a nonzero minor \(i\le p-1,\ j\le q-1\).
Therefore
\[
                   k\le\binom{s-2}{p-1} B(s-1,pq).             \tag{5}
\]
Indeed if this fails, the rank minors are smaller than \(k\).
Replace the last column in each potential augmented minor by
\(-\delta/k\) as before. Expansion along this column bounds the
absolute value by the right side of (5) divided by \(k\).
Thus (4) applies to all records, an impossibility.

**Two squares.** For \(U^2-V^2=0,\ U\ne\pm V\), let \(p,q\)
now denote their respective lengths. Use the same records with
\(T=p^2+q^2\). Here \(r\le s-1\) and
\[
                        k\le 2^{s-2} B(s,p^2+q^2).             \tag{6}
\]
Indeed every rank minor is bounded by \(2^r\) since each row
divided by two is a convex combination of incidence rows.
At \(r=s-1\) the minors are even since all columns of one side
are present and their sum is even. This also makes every augmented
minor even. If (6) fails, the same last-column bound is below
one for \(r\le s-2\) and below two at full rank, so all augmented
minors vanish. Rank minors are smaller than \(k\) since \(B\ge2\).
Lifting yields \((\widetilde U-\widetilde V)
(\widetilde U+\widetilde V)=0\). Neither factor can vanish, by
reduction. Thus the same determinant bounds used for the
[prime necessity](fermat-sparse-torsion.md#two-inequalities)
also obstruct a nontrivial splitting of a square at composites.

For \(s\le31\) the right side of (5) is at most
\(77\,558\,760\cdot93=7\,212\,964\,680<2^{33}\).
For \(s\le27\) the right side of (6) is at most
\(2^{25}\cdot124<2^{33}\). These give the three floors above.

## Boundary of the implication

The [one-mask criterion](fermat-mask-at-one.md) still requires
a start. None of the inequalities supplies a zero product. At
an actual prime the pair count is zero and the restrictions hold
vacuously. **OPEN** whether every \(n\ge33\) has such a pair.

## FINITE-EXACT controls

Run `python3 -B 04-computation/experiments/fermat_zero_product_compression.py`.
The checker maximizes the right sides over all the indicated length
splits. At every adjacent pair at \(F_5,\dots,F_9\) (seven pairs
altogether) it takes ordinary nonadjacent signed expansions, without
assuming minimality. It records actual carries of the product and
the difference of squares, checks both budgets and tests the
comparison rule for every pair of distinct occupied four-bit
blocks in the product. With this block size and these examples
the internal comparisons have no wrap, checked row by row.
These finite controls exercise the carry mechanism. The proof of
the sampling and lift bounds is uniform.

SHA-256 of checker and standard output, respectively

    fb8596877294126d9ad70df04a011c2861eca13a4255ab6d566c3166059b290a
    9d50a4167156b169ed62898b7d16700fb8ea0b1b230fa78bc55445f1a7943053
