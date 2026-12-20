# Two signed expansions before the short Fermat orbit

**PROVED conditional on the short orbit.** Write
\[
 k=2^n,\quad Q=2^k,\quad P=Q+1,\quad M=k/2,\quad
 L=Q/(4k),\quad J=1+2^M,\quad H=\langle 2\rangle\pmod P,
 \qquad n\ge 3.
\]
All weights \(w\) are minimum signed binary weights modulo \(P\).
For a unit \(a\) put
\[
                 b(a)=\min_{r\ne0}\big(w(r)+w(ar)\big).
\]
This quantity is invariant under rotation \(a\mapsto 2a\) and
inversion \(a\mapsto a^{-1}\). We allow *both* words to choose
their positions freely, even at opposite ends of the register.

Assume \(3^L\) has order \(4k\). By the
[order dichotomy](fermat-two-orbit-carries.md#raw-carries-on-a-single-orbit)
this is equivalent to primality of \(P\), and \(3^L\in JH\).
For every odd \(d\), put \(y=3^{dL/2}\). Then
\[
  b(y)\gg (n/\log(2n))^2,\qquad b(y)\ge27\quad(n\ge33).
                                                               \tag{1}
\]
More generally for fixed \(0<\epsilon<1\) and *every* nonzero
rational \(A/B\) with \(P\nmid AB\) and
\(\log_2\max(|A|,|B|)\le k^{1-\epsilon}\),
\[
                b((A/B)y)\gg_\epsilon(n/\log(2n))^2.           \tag{2}
\]
In particular this permits time shifts of size \(k^{1-\epsilon}\)
on the tripling orbit, by adjusting \(\epsilon\) slightly.
At the next squaring \(b(y^2)=3\), and \(b(y^4)=2\).
Indeed \(y^2\in JH\), \(J^2=2^{M+1}\), and a quotient of
weight-one residues is in \(H\).

The numerical floor in (1) is inherited from the
[two-word linear bound](fermat-sparse-torsion.md#two-inequalities).
The new assertion is the uniform near-quadratic estimate for
**two moving supports**. The
[one-word compression proof](fermat-support-compression.md) deals
with just one moving support, even when a rational multiplier is
allowed. An arbitrary second sparse word can have exponentially
large integer height. We give the additional argument needed to
prevent its cancellations from spoiling compression.

## The least pair and the obstruction to a comparison

By inversion if necessary we may assume \(y^2=2^{2e}J\), since
\(J^{-1}=2^{-M-1}J\). Rotate away \(2^e\). Thus write \(a^2=C\)
with \(C=(A/B)^2J\), interchanging \(A,B\) when taking reciprocals.
This reduction also proves applicability of the inherited numerical
bound when \(A=B=1\).

Choose a shortest pair \(X=aY,\ Y\ne0\) with total length \(s=b(a)\).
The same minimum works for \(-a\) by negation. Treat the two
signed digit sets as disjoint even when exponents coincide. For a
nonempty proper block \(U\) of these digits write \((X_U,Y_U)\)
for its pair of partial sums in the field. This pair is nonzero
by shortestness of each individual word. Moreover
\[
                       X_U^2-CY_U^2\ne0.                       \tag{3}
\]
Otherwise \(Y_U\ne0\) and one sign of \(X_U\) would supply a
shorter pair. This is why the proof minimizes over both words.

Expand \(B^2X^2-A^2JY^2=0\) into
\(T=B^2w(X)^2+2A^2w(Y)^2\) signed powers, keeping multiplicities.
Use the [carry recording procedure](fermat-sparse-torsion.md#recording-the-carries)
with positions \(v\) in \([0,k)\) and labels 0 or \(M\).
Compare representatives with matching exponents modulo \(k\),
cancel or double the representative of lower carry height.
It gives a system
\[
           Rv=K M+\delta,\quad |K_j|\le 5,
         \quad |\delta_j|\le H_0=1+\lfloor\log_2 T\rfloor       \tag{4}
\]
if \(M>H_0\). Indeed the exponent sums before labels are in
\([0,4M)\), and height \(h\) uses at least \(2^h\) initial leaves.
The representatives exhaust all terms, as in the cited procedure.

For disjoint active blocks \(U,V\) consider all representatives
whose two digits are one in each block, from either word.
Unless
\[
                    X_U X_V-CY_U Y_V=0,                        \tag{5}
\]
some recorded comparison has exactly one such representative.
Indeed otherwise their initial sum, twice \(B^2\) times the
left side, would cancel internally. Up to this point the same
argument also works over a ring. Here we need the field.
In terms of slopes \(X_U/Y_U\in\mathbb P^1\), the forbidden
partners of slope \(t\) have slope \(C/t\), exchanging 0 and
infinity. This involution has no fixed point among the active
slopes by (3). Keep the more numerous class in each pair, with
ties arbitrary. **At least half the active blocks remain and
every pair among them has a comparison.** This selection is
made afresh after each merging round. No comparison is required
between an arbitrary pair of mixed blocks.

## Compression with the surviving half

For clarity we specify the changes to the
[sampling and substitution proof](fermat-support-compression.md#3-fewer-variables-with-controlled-coefficients).
At a stage with \(m\ge128\) active blocks, each position has the
form one active variable plus an offset, or just an offset.
Offsets use permanent variables, \(M\) and 1 with initial norm
bound 1, using weight \(1/H_0\) on the constant coordinate.
For every pair of the selected \(l\ge m/2\) blocks there is a
record with active part \(X_i'+X_j'-\sum_{a'\in\nu}X_{a'}'\),
where primes denote variables, and the target multiset differs
from the source and has size at most two. **Targets may be outside
the selection.**

Call an active vertex covered if made permanent or incident to
a relation with active part a single variable or a difference
of two different variables up to sign, obtained from a record or a
difference of records. If fewer than half the selected vertices
are covered, let \(I\) be the remaining selected vertices.
For fixed \(i\in I\) and \(j\in I\setminus\{i\}\), the targets
avoid both source vertices and are distinct as \(j\) varies,
since otherwise a useful relation already exists. Label each
two-entry target by one of its entries with load at most
\(\lceil\sqrt l\rceil\). Hall's condition holds because a
subfamily on \(a'\) possible labels has size at most
\(\min(l,a'(a'+1)/2)\le a'\sqrt l\). For smaller targets use
label \(j\), raising the maximum load by at most one.

Sample **all** \(m\) vertices independently in each of two
independent sets at rate \(p=8/\sqrt l\). Promote the union.
For each \(i\in I\) a partner in the first set with label in
the second makes \(i\) covered. The count of successes has mean
\(\mu=(|I|-1)p^2\ge31\) and second moment at most
\(\mu^2+10\mu\), by the shared-label calculation in the cited
proof. Therefore expected coverage among selected vertices is
at least \(31l/41\). The expected promotions are at most
\(16\sqrt{2m}\). Discarding outcomes of more than \(96\sqrt m\)
promotions leaves expected coverage above \(l/2\), counting
discarded outcomes as zero. This proves that some such promotion
covers at least \(m/4\) active vertices.

Use the same star partition of a minimal edge cover on the
active vertices with neighbours, eliminating leaves, and
eliminate isolated vertices with single-variable relations.
This removes at least half the covered vertices from the
active list, counting promotions. Thus \(m\) falls by a factor
at most \(7/8\). Offset norm increases by a factor at most 32
as in the cited proof, since no new type of substitution was
used. Merge leaves with their centers. All nonempty resulting
blocks are proper when at least two vertices remain, so (3)
still applies. Promote the remaining vertices once \(m<128\).
There are at most
\[
       (96/(1-\sqrt{7/8})+\sqrt{128})\sqrt s <1600\sqrt s
\]
permanent variables. At most \(\log_{8/7}s\) rounds give final
row norms at most \(2s^{26}\) including final promotion.

## The lower bound

We claim
\[
                 M\le H_0(16s^{26})^{1600\sqrt s+1}.          \tag{6}
\]
Indeed substitute the resulting integer expressions
\(v=Sx+v_0 M+c_0\) into **all** of (4). The new rows, including
the fixed columns with the constant scaled as above, have norm
at most \(16s^{26}\). If (6) fails, the
[augmented determinant argument](fermat-support-compression.md#4-the-last-determinant-and-the-obstruction)
gives \(R U=D K\) in integers with \(1\le D<M\).
Explicitly, if \(r\) is the rank of \(RS\), each potentially
nonzero augmented minor has absolute value at most
\(H_0(16s^{26})^{r+1}/M<1\), on replacing the column
\(K-Rv_0\) by \(-(\delta-Rc_0)/M\).
A basis minor of absolute value \(D\) gives \(U=S u+D v_0\)
by Cramer's rule, using \(D=1\) at rank zero.

Apply the [two-word specialization proof](fermat-sparse-torsion.md#lifting-to-characteristic-zero)
with its \(b=2\). Its hypotheses hold since the 2-part of
\(D\) divides \(M\). All comparisons survive, and the lifted
\(Y\) is nonzero because it specializes back to \(Y\).
Thus \(B\widetilde X/(A\widetilde Y)\) squares to \(1+i\)
for a primitive fourth root \(i\). This is impossible in the
stated dyadic cyclotomic field extended by an odd radical, by
the same fourth-root-of-two argument. This proves (6).
For \(s\le n^2\), \(\log_2 H_0\le(1-\epsilon)n+O(\log(2n))\).
Taking logarithms gives (2), and the other case is immediate.

**OPEN.** These are obstructions to simultaneous sparsity.
A large minimum for the predecessor is compatible with a
minimum of three for its square.

## Finite controls

Run [the checker](../04-computation/experiments/fermat_joint_sparse.py).

    python3 -B 04-computation/experiments/fermat_joint_sparse.py
    python3 -OB 04-computation/experiments/fermat_joint_sparse.py

It computes the full minimum by breadth-first search for the three
successive multipliers at \(F_3,F_4\), and for several additional
rational multipliers. It checks (3) on every proper nonempty
subset of a chosen minimizer and the slope selection on every
partition of it. A deliberately nonminimal word violates (3).
The small cases test the mechanism, not the large-index estimate.
