# A single apex contact beside an unrestricted four-letter word

**PROVED.** Take ordinary vertices \(C,w,D\) with all comparisons
forward between the three parts. Both \(C,D\) are arbitrary finite
tournaments, possibly empty. The middle is a transitive chain of
length \(n\). Give two apices \(a,b\) arbitrary fixed contacts on
the outside blocks and either orientation between them. The letters
\(w_i=2x_i+y_i\) give independent win bits of \(a,b\) on the chain.
Choose \(u\in C\) and let \(\Delta(w)\) be the change in ordinary
Hamiltonian path count on reversing \(u\to a\) to \(a\to u\).

For every prescribed integer \(d\),
\[
       \#\{w\in\{0,1,2,3\}^n:\Delta(w)=d\}
                  \ll (\sqrt8)^n.                              \tag{1}
\]
The implied constant is absolute, even when the outside blocks
depend on \(n\). Reversing all arcs and the chain order gives the
same statement with the flip in \(D\). A constant gain
on **all** words is impossible already for \(n\ge3\).

The [prefix construction](chan-pak-two-apex-prefix-transport.md)
achieves a universal gain six by several contacts, some becoming
wins and others becoming losses. The [terminal obstruction](chan-pak-two-apex-terminal-responses.md)
allows two nontransitive terminals with nonuniform contacts as an
unresolved case for general replacements. Here the single contact
restriction gives a sharper count for arbitrary outside blocks.

## A cubic obstruction

Expand the ordinary count as a multilinear polynomial in apex
contacts, with bits indicating wins. Each spanning order contributes
a product of at most four contact tests. A quartic term requires an
incoming and outgoing test at each apex, so every coefficient of
degree four is nonnegative. The corresponding gain on flipping one
contact has nonnegative cubic coefficients on the free word.

For \(n\ge3\), the coefficient of \(x_1y_2y_3\) is positive.
Use a path of \(C-\{u\}\), then \(1,a,u,2,b,3\), then sites 4
through \(n\) and a path of \(D\). The four contact tests give
the required monomial after taking the difference. Paths on the
outside tournaments exist by inserting each vertex into a legal cut.
Uniqueness of multilinear representation now excludes a constant.
This argument also excludes constant gains for a nonempty collection
of flips in \(C\) all changing losses to wins of the same apex.
Their cubic coefficients add.

## The three gaps and the gain coefficients

Fix the entire \(y\)-row. Since only two incidences of \(a\) can
occur in a path, the gain is affine in the remaining \(x_i\),
\[
                    \Delta(w)=\Delta(0,y)-\sum_i K_i x_i .
\]
Each \(K_i\) counts two kinds of orders, \(i\to a\to u\) and
\(u\to a\to i\), ignoring just those two tests and imposing
every other comparison. The negative sign comes from one incoming
and one outgoing edge at \(a\). Call the two counts \(L_i,N_i\),
so \(K_i=L_i+N_i\).

Suppose \(r\) is the first \(y\)-win and \(s\) the last \(y\)-loss.
For \(r+16\le i\le s-16\) we prove there is a common number \(G>0\)
independent of \(i\) with
\[
              K_i=(1+\epsilon_i)G3^{i-1}2^{n-i},
              \qquad |\epsilon_i|<1/25 .                       \tag{2}
\]
The factor of three before the selected site and two after it
is intrinsic to the gap assignments.

Use \(X,Y,Z\) for the gaps in chronological order. The middle gap
is always nonempty. In the following table the first and last
tests for \(b\) mean a win of \(b\) on the first vertex of its
following gap, and a loss on the last of its preceding gap.
An empty gap at a path boundary passes its test.

| term | apex order | end fixed | start fixed | first test | last test |
|---|---|---|---|---|---|
| \(L_i\) | \(a,b\) | \(X:i\) | \(Y:u\) | \(Z\) | \(Y\) |
| \(L_i\) | \(b,a\) | \(Y:i\) | \(Z:u\) | \(Y\) | \(X\) |
| \(N_i\) | \(a,b\) | \(X:u\) | \(Y:i\) | \(Z\) | \(Y\) |
| \(N_i\) | \(b,a\) | \(Y:u\) | \(Z:i\) | \(Y\) | \(X\) |

For either \(L_i\) row, fix the allocation of \(C,D\) to ordered
paths in the gaps, respecting the prescribed start at \(u\)
and leaving \(D\) absent in the gap ending at \(i\).
The \(i-1\) earlier sites may be assigned independently to three
gaps, the \(n-i\) later sites to two. Under uniform assignments
the first test is already decided if its gap has a \(C\)-path,
and the last if its gap has a \(D\)-path. Discard failed tests.
Set
\[
 p=\frac13\sum_{j=1}^n (2/3)^{j-1} y_j,\qquad
 q=\frac12\sum_{j=1}^n 2^{j-n}(1-y_j).
\]
Give the allocation weight \(p\) if the first test is undecided,
one otherwise, multiplied by \(q\) if the last test is undecided,
one otherwise. Sum weights over the two \(L_i\) rows to get \(G\).

Indeed for a pending first test the probability of success on
the earlier sites is given by the part of \(p\) on \(j<i\).
It remains unresolved there with probability \((2/3)^{i-1}\).
The last on the later sites has the analogous probabilities from
\(q\) on \(j>i\) and \(2^{i-n}\). Count unresolved tests as failures
for a lower bound, successes for an upper bound. The two truncated
tests are independent, so one may multiply the bounds. The relative
errors in the two factors are at most
\[
 3(2/3)^{i-r}\quad\text{and}\quad 2^{1+i-s},
\]
respectively, by using just the terms at \(r,s\). This gives
the claimed main term for \(L_i\) with relative error below \(1/100\).

## Why arbitrary outside tournaments cost no constant

Let \(A_0,A_1\) count ordered two-path covers of \(C-\{u\}\)
with the distinguished part empty or nonempty and starting at
a win of \(b\), respectively. Similarly \(B_0,B_1\) count
two-path covers of \(D\) with distinguished part empty or
nonempty and ending at a loss of \(b\). The other part is arbitrary.
In the first \(L_i\) row, keep \(u\) alone in the \(C\)-part of
\(Y\), distinguish \(Z\) on the left and \(Y\) on the right.
Then
\[
                 G\ge(A_1+pA_0)(B_1+qB_0)>0.                  \tag{3}
\]

In the first \(N_i\) row the \(C\)-parts lie in \(X,Z\), and in
the second they lie in \(X,Y\). Removing the final \(u\) from
its own part injects the possibilities into the covers counted
by \(A_0+A_1\), distinguishing \(Z\) and \(Y\) respectively.
In the latter case, if the original \(Y\) was just \(u\), this
upper bound allows either contact at \(u\). The \(i-1\) early
sites have just one destination, \(Z\) or \(X\), respectively.
The later sites and \(D\) have two slots, with the last test
on \(Y\) or \(X\), respectively. If the corresponding \(D\)-part
is empty, the probability of passing this test is at most
\(q+2^{i-n}\). Consequently
\[
 N_i\le 2(A_0+A_1)2^{n-i}\big(B_1+(q+2^{i-n})B_0\big).
\]
Dividing by \(G3^{i-1}2^{n-i}\) and using (3) gives at most
\[
       \frac{4}{p3^{i-1}}\le 12\cdot3^{r-i}2^{1-r}.
\]
This proves (2) without bounding any path count of \(C,D\)
in terms of their orders.

## From the coefficients to actual counts

Every second site in the indicated interior gives a sequence of
positive coefficients with successive ratios at least
\((9/4)(24/26)>2\). Thus its subset sums are distinct.
After fixing all other \(x\)-bits, at most one assignment to
these sites gives the requested gain.

If \(r<s\), write \(j=r-1,\ k=n-s\). For these parameters there
are at most \(2^{n-j-k}\) possible \(y\)-rows. For each, at
least \((n-j-k)/2-16\) sites have been reserved, with a
negative bound harmless. Summing the resulting bound
\(2^{16+3n/2-(j+k)/2}\) over all \(j,k\ge0\) proves (1).
The remaining \(n+1\) monotone \(y\)-rows \(0^*1^*\) cost
at most \((n+1)2^n\), also within (1).

**Consequences.** If a chosen family with fixed outside blocks has
a lower count bound \(c3^n\) on its eligible words, the number
of pairs through height \(X\) at any prescribed gain is
\(O_c(X^{\log_3\sqrt8})\). For example this applies with two
initial 3s and two final 0s among the chain sites, using
the initial sites to begin the second and third gaps and the
final sites to close the first and second. Put \(C\) in the first
gap, \(D\) in the third, and choose any gap for every other chain
site. The exponent is below \(0.947\), ruling out universal
coverage by any fixed finite list of such guarded contact flips.
A bound on the number of words at fixed length alone does not
imply this height estimate when the growth assumption fails.

The uniformity also permits a marked contact **between** two
independent free stretches of lengths \(l,m\) with \(N=l+m\).
Condition on the shorter word, absorbing it into an outside block.
The number of assignments with prescribed gain is then
\(O(4^N2^{-\max(l,m)/2})\), even if the other apex's contact
at the marked site can be freely chosen. This bound still exceeds
\(3^N\) for a central mark. For transitive flanks the [moving-contact bound](chan-pak-moving-contact-bounds.md) improves this.

## A square-root bound without an initial guard

**PROVED.** Assume \(C,D\) are fixed and that \(D\) contains distinct
vertices beating \(a,b\) respectively. This includes both
[sevenfold terminals](chan-pak-spliced-independent-apices.md). For
any fixed bound \(T\) the number of word pairs through height \(X\)
with \(|\Delta|\le T\) is
\[
                         O_{C,D,T}(\sqrt X).
\]
There is no requirement of two early wins. The result counts the
words themselves, even when many give the same height.

Write \(\Delta=P-N\) by counting paths using the new and old
arcs respectively. We always have \(N\le K2^n\) with \(K\)
depending only on the outside blocks. Indeed the gap immediately
before \(a\) ends at \(u\), leaving at most two slots for each
middle site. If \(b\) beats any member of \(C-\{u\}\), then
\(P\ge3^n\). Use the order \(a,b\), put \(u\) alone in the
\(C\)-part of \(Y\), start \(Z\) with that \(b\)-win and place
a path on the remaining vertices of \(C\) in \(X\). Use the two
distinct losses in \(D\) to terminate \(X,Y\) and a path of the
remaining vertices there in \(Z\). Every assignment of the word
to the three gaps works, bounding \(n\) at bounded gain.

Otherwise, if the first free win of \(b\) is at \(r\), start
\(Z\) there, put \(C-\{u\}\) in \(X\), and use the same ending.
This gives
\[
 P\ge 2^{r-1}3^{n-r},\qquad
 (3/2)^{n-r}\le 2(K+T).
\]
Consequently all but a bounded suffix have \(y_i=0\), also when
there is no free win. Absorb that suffix into \(D\), now one of
finitely many fixed blocks, and let \(m\) be the length of the
remaining word. On this entire word \(b\) has no wins, and in
\(C\) it beats at most \(u\).

For \(1<i<m\) the preceding gap table now gives **exactly**
\[
                        K_i=A2^{i-1}+B2^{m-i},
                 \qquad A>0,\quad B\ge0,
\]
where the constants do not depend on \(i\).

* In the first \(L_i\) row, \(Z\) cannot start before the
  terminal. Before \(i\) every site chooses \(X\) or \(Y\), and
  after \(i\) all sites must use \(Y\). Thus \(Y\) has a last
  free site with \(y_m=0\), so that it
  beats \(b\). This makes the admission of the terminal partition
  independent of all the earlier choices. At least one partition
  works. Choose a path on \(D\) and split it just before its
  first \(b\)-win into \(Y,Z\), with \(Z\) empty if there is no
  such win. Put \(u\) alone in the \(C\)-part of \(Y\) and the
  rest in \(X\).
* In the second \(L_i\) row \(Y\) cannot begin, since \(u\) is
  in \(Z\). In the first \(N_i\) row earlier free sites would
  have to use \(Z\), which cannot start.
* In the second \(N_i\) row, \(Y\) must consist of \(u\) alone,
  and requires a \(b\)-win there. Earlier sites go to \(X\)
  and later ones independently choose \(X,Z\). Since \(X\)
  already has an earlier free site, its last site before \(D\)
  necessarily beats \(b\). This gives the second term, possibly zero.

Take \(m\ge3\), as smaller lengths contribute boundedly many words. Fix the two end bits. Prescribing \(\Delta\) prescribes
\(Az+Bz^R\), where \(z=\sum_{i=2}^{m-1}2^{i-2}x_i\) and
\(z^R\) reverses its \(m-2\) positions. For \(A\ge B\) fix the
lowest \(\lceil(m-2)/2\rceil\) bits. Any nonzero difference
in \(z\) has larger magnitude than the possible difference in
\(z^R\), hence at most one completion works. For \(B>A\) reverse
the roles. Thus only \(O_T(2^{m/2})\) words survive for each
choice of bounded suffix.

Finally on the board with \(a\to u\), retain \(a,u\), all \(m\)
sites and a vertex of \(D\) beating \(a\). Assign the sites
arbitrarily to the two slots in the path
\[
         (\text{first slot}),\ \text{loss in }D,\ a,\ u,\
                     (\text{second slot}).
\]
Each of these \(2^m\) paths extends injectively to the whole
board. Thus \(2^m\le X+T\) even when only the smaller height is
bounded by \(X\). Summing over lengths gives the claim.

**FINITE-EXACT.** The [checker](../04-computation/experiments/chan_pak_one_contact_four_letter_bound.py)
uses direct subset path counts on small tournaments and a
three-gap transfer on longer words. It tests the cubic obstruction,
the affine dependence, both coefficient bounds and examples
with nontransitive outside blocks.

    python3 -B 04-computation/experiments/chan_pak_one_contact_four_letter_bound.py
