# The quarter-integer orbit, an apex count of 23, and a stronger packing bound

**PROVED.** The signed cycle generates the infinite ordinary path-count
family \((150\cdot8^r+28r-101)/49\) for \(r\ge0\), with first
nontrivial term 23. A separate argument with shortest paths and
triangle deletions raises the small-defect exponent from \(7/16\) to
\[
 \boxed{\ \gamma=\frac{3}{4+6/\log_2 5}>5/11>7/16\ }.
\]
The path construction lives entirely at defect zero. The stronger
bound constrains how to go beyond that construction. The full
Chan–Pak assertion stays **OPEN**.

## The two fractions and the first count

Use the cycle of [THM-4139](../01-canon/theorems/THM-4139-rational-three-cycle-order-six-lift-and-horizontal-carrier.md)
and the [triangular parity calculation](../05-knowledge/results/triangular_29_16_prime_transport24_20261201/README.md).
The coordinates \(x=a/4,\ a=2u+1\) carry \(x^2-29/16\) to
\[
       a\mapsto(a^2-29)/4,\qquad
       U(u)=\binom{u+1}2-4.
\]
The signed cycle \(-7,5,-1\) becomes \(-4,2,-1\).
Read parities from the **input first**, in chronological order,
as the digits after the real binary point. Starting at \(-4\) gives
\(0.\overline{001}_2=1/7\), with other phases \(2/7,4/7\).
In contrast, the least-significant-first 2-adic series for that
same first word is \(-4/7\).

On the marked negative state \(a=-7\) we have
\[
       \frac1{7}=\frac1{|a|},\qquad
       \frac7{16}=\frac{|a|}{4^2}=\frac{|x|}{4}.
\]
The first fraction comes directly from the repeating word. The
second is a normalization using the parameter denominator.
In particular its terminating word \(0111\) is not a prefix of
any of the three periodic phases. For a finite word of length
\(s\) the coding by \(U\) gives exactly one input residue modulo
\(2^s\). Indeed for any nonzero even \(d\),
\[
       U(u+d)-U(u)=d(2u+1+d)/2
\]
loses exactly one factor of two. Thus \(0111\) specifies
\(u=6\bmod16\), and one extension \(011100\) specifies
\(u=-26\bmod64\). Neither congruence is a periodicity claim.

Turn a parity prefix into a tournament by adjoining one apex to
a transitive order. A one means an apex win. Appending a bit adds
one last vertex of the order, with precisely that comparison to
the apex. For the integer \(w\) with these bits most significant
first, the [apex count recurrence](chan-pak-intersecting-triangle-cores.md)
is
\[
 g(0)=1,\qquad g(2w+1)=g(w),\qquad g(2w)=g(w)+w+[w\text{ odd}].
\]
Initial zeros only add transitive padding. In particular \(011100\)
and \(11100\) both give 23.

There is a bounded input producing the latter word directly.
Starting from \(u=1\) gives
\[
          1,-3,-1,-4,2,-1,-4,2,\ldots
\]
so the entire word is \(11\overline{100}\). After three steps
we reach the phase \(1/7\). Put \(w_r=(11(100)^r)_2\), where
parentheses within the word denote repetition. Then
\[
 w_0=3,\quad w_{r+1}=8w_r+4,\quad
 g(w_{r+1})=g(w_r)+6w_r+4.
\]
Solving gives
\[
         w_r=(25\cdot8^r-4)/7,\qquad
         g(w_r)=(150\cdot8^r+28r-101)/49.
\]
Thus sizes \(3,6,9,\ldots\) give \(1,23,195,\ldots\).
This constructs one count at each size, and uses the same triangular
polynomial that codes the signed cycle. It does not derive either
of the earlier *density exponents* from that orbit.

## A stronger obstruction to low-defect constructions

Let \(I_T(t)\) count vertex-disjoint directed odd cycle packings
by their number of cycles, including the empty packing. Write
\(H=I_T(2)\) for the number of directed Hamiltonian paths and
\(D=I_T(3)-(3H-1)/2\). For \(X,L\ge2\) let \(P(X,L)\) count distinct
integers \(h\le X\) having a realization with \(H=h,\ 0<D\le L\).
Set
\[
 B=\frac{3}{\log_2 5},\qquad
 \beta=\frac{1+2B}{3},\qquad
 \gamma=\frac1{1+\beta}.
\]
We prove
\[
               P(X,L)\ll (1+L)^{1+\beta}(1+\log X)^C
\]
for an absolute \(C\). In combination with the
[zero-defect classification and density estimate](chan-pak-intersecting-triangle-cores.md),
for every fixed \(0<\epsilon<\gamma\) at least a lower proportion
\(1-\ln2\) of the odd integers up to \(X\) have no realization
with \(D\le X^{\gamma-\epsilon}\). Here \(B<13/10\) by \(5^{13}>2^{30}\),
so \(\gamma>5/11\). Also \(B>5/4\) by \(5^5<2^{12}\),
so \(\beta>7/6\).

We use the [disjoint triangle estimates](chan-pak-disjoint-triangle-cost.md)
with \(M=1+D,\ l=\log_2 M\). Remove singleton strong components,
which affect neither polynomial nor count. Let \(n\) be the remaining
order and \(q\ge2\) the maximum number of disjoint triangles. We use
the following earlier facts.
* \(n\le2\log_2 H\), and for **every** directed triangle \(A\),
  \(I_{T-A}(3)\le M\).
* If \(q\ge3\), the single-cycle encoding there gives
  \(H\ll n^4 2^{n-q} M\).
* For any fixed bound on \(q\), the free-row construction there
  gives at most \((1+n)^{O(1)}2^{E_*}\) descriptions with a specified
  free-position profile, with only polynomially many such profiles.
  Here \(E_*=\sum r_i\), where \(r_i\) counts the rows free at position
  \(i\), and \(\prod_i(1+r_i)\ll (1+n)^q M\).
  The proof there uses the first \(6q\) ones and last \(6q\) zeros
  per row. Its constants are uniform over any bounded range of \(q\).

If there are at least two remaining components, partition them into
two nonempty parts with path counts \(h_1,h_2\ge3\). Taking nonempty
packings on both parts shows \(D\ge3(h_1-1)(h_2-1)/4\) since the
coefficient in \(D\) at packing size \(k\ge2\) is at least
\(3\cdot2^k/4\). Thus \(H=h_1h_2\le3D\).
We may assume \(T\) strong.

### A return path with only a constant boundary loss

For any strong tournament \(C\) of order \(t\ge3\), with maximum
triangle packing size \(b\), we claim
\[
          t\le \log_2 I_C(3)+3b+18,\qquad
          t\le B\log_2 I_C(3)+1.                         \tag{1}
\]
The second is the [Busch bound in THM-4744](../01-canon/theorems/THM-4744-interval-chains-attain-busch-and-are-the-extremal-strong-tournaments-through-order-twelve.md)
and \(I_C(3)\ge H(C)\).

For the first choose \(b\) disjoint triangles. Their exterior \(E\)
is transitive. For \(|E|\le1\) the bound is immediate. Otherwise take a
shortest directed path \(v_0,\ldots,v_m\) from the last vertex of
\(E\) to the first, using \(p=m+1\) vertices. Three consecutive
path vertices form a directed triangle, since any forward shortcut
contradicts minimality. Hence the path carries \(\lfloor p/3\rfloor\)
disjoint triangles.

Discard the path and the \(b_0\) original triangles untouched by it.
Discard also the outside vertices of every original triangle touching
one of the first four or last four path vertices. This costs at most
16 further vertices. Every remaining \(x\) satisfies
\(v_m\to x\to v_0\). For \(x\in E\) this follows from its order.
Otherwise \(x\) belongs to an original triangle containing some
\(v_i\), \(4\le i\le m-4\). There are paths of length at most two
in both directions between \(x\) and \(v_i\). An arc \(v_0\to x\)
or \(x\to v_m\) would shorten the chosen path, since even a walk
of strictly shorter length would suffice.

Take a maximum family of \(c\) disjoint triangles in the remainder
and discard them. The final transitive set \(U\) satisfies
\[
 \lfloor p/3\rfloor+b_0+c\le b,\qquad
 |U|\ge t-p-3b_0-16-3c\ge t-3b-18.
\]
Every nonempty increasing subset of \(U\) closes the original path
into a cycle. If \(|U|\ge1\), exactly half the subsets have the
required parity before excluding the empty set. When the empty set
has the required parity we still get at least \(2^{|U|-1}-1\)
odd cycles. For \(|U|\ge2\) this gives
\(I_C(3)\ge1+3(2^{|U|-1}-1)\ge2^{|U|}\).
For \(|U|=1\) the original strong tournament already has a triangle.
This proves (1), including the boundary where the return path
does not close without added vertices.

### Deletions at large packing number

Fix a maximum packing of \(q\) triangles. Suppose deleting one of
them, \(A\), leaves at least three nonsingleton strong components.
Each such component contains a surviving designated triangle:
a new triangle avoiding them all contradicts maximality, and the
surviving triangles cannot cross components. Choose a designated
triangle \(A'\) in a component strictly between the first and last
components of \(T-A\). Then \(T-A'\) is strong. Indeed \(A\) sends
an arc to the first component and receives an arc from the last
by strong connectivity of \(T\). All intervening survivors are
reached from the first component and reach the last. Together with
the intact triangle \(A\), these arcs give the claim.

In that case apply (1) to \(T-A'\). Otherwise each designated
deletion has at most two nonsingleton components. Apply (1) to
those two and add, as their ternary counts multiply and their
triangle budgets sum to at most \(q-1\). Every original vertex
remains active, meaning in a directed triangle, for at least \(q-2\)
deletions. This follows by taking its own designated triangle if
available, or any triangle containing it otherwise. We obtain in
both cases, for \(q\ge100\),
\[
          n\le\frac{q}{q-2}
           \min\{l+3q+36,\ Bl+2\}+3.                     \tag{2}
\]
For \(q\le l/15\), the first entry yields
\(n-q\le(1+2/98+2/15)l+O(1)\le (7/6)l+O(1)\).
For \(q>l/15\) the prefactor costs only \(O(1)\) additively on
each entry. Taking weights \(1/3,2/3\) cancels \(q\) after subtraction
and gives \(n-q\le\beta l+O(1)\).
Thus \(H\ll n^4 M^{1+\beta}\) throughout this range.

### Simultaneously free rows at bounded packing number

Let \(2\le q<100\). Name the \(3q\) core vertices of the designated
packing and read their win words on the transitive exterior.
A position is free for a row if at least \(6q\) ones precede it
and at least \(6q\) zeros follow it. If every \(r_i\le6\), concavity
and the earlier product estimate yield
\[
 E_*\le(6/\log_2 7)l+O(\log n)\le(13/6)l+O(\log n)
\]
since \(7^{13}>2^{36}\). This gives the required description count
because \(13/6<1+\beta\).

Otherwise select seven rows free at the same exterior position \(j\).
Protect for each its first one and last zero. Choose for each row
a one before \(j\) and a zero after \(j\) so that these fourteen
chosen endpoints are all distinct and avoid every protected point.
Indeed simultaneously free rows come from distinct designated
triangles by the replacement argument of the earlier estimate, so
\(q\ge7\) and \(6q\ge42\) gives enough choices. Each selected row
makes a triangle with its two chosen endpoints. Delete these seven
triangles one at a time.

Every exterior vertex \(x\) other than the fourteen chosen endpoints
is active in at least six of these seven deletions. If it lies between
the protected endpoints of some row, inclusively, that row and the
opposite protected endpoint give a triangle through \(x\). Only
the deletion using that row destroys this witness. Otherwise the
seven protected intervals all contain \(j\), so \(x\) lies before
all of them or after all of them. Its comparisons against the seven
rows are uniform. No triangle through \(x\) uses two of these rows.
If a witness uses one such row and one additional exterior vertex,
it exhibits an inversion of the row with \(x\) as one endpoint.
That would put \(x\) inside the protected interval, excluded here.
A witness with one such row and another core vertex is hit only
once. A witness using none of the seven rows has at most one
additional exterior vertex by transitivity, so is again hit at most
once.

Every one of these deletions has at most \(q-1\) active components.
Adding (1) gives at most \(l+O(q)\) active vertices in each.
Consequently \(6(n-3q-14)\le7l+O(q)\), so \(n\le(7/6)l+O(1)\).
Here the earlier single-cycle encoding applies since \(q\ge7\).

In all cases the number of attainable integers is bounded either by
the output size or by the number of descriptions. Summing over
\(n\le2\log_2 X\) proves the assertion. The common free position
and the distinction between a middle and an endpoint component
are essential to the two new deletion arguments.

## Checks

The [checker](../04-computation/experiments/chan_pak_defect_and_signed_fractions.py)
compares all short parity words, the apex family with direct
Hamiltonian path counts, exact numerical inequalities, and small
strong tournaments with the two structural deletion arguments.
The asymptotic estimate uses the proofs above.

    python3 -B 04-computation/experiments/chan_pak_defect_and_signed_fractions.py
    python3 -OB 04-computation/experiments/chan_pak_defect_and_signed_fractions.py
