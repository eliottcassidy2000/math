# One triangle at an insertion and the first three slacks

**PROVED.** Write \(h=H(T)\) for the ordinary Hamiltonian path count
of a tournament and \(g=H(T+v)\) after inserting one vertex. The
[forced-shuffle bound](../05-knowledge/results/session214_chan_pak_combined_proof_20261107/forced-shuffle/PROOF.md)
gives \(2g-3h\ge1\) whenever the count changes. Call this odd integer
\(S\). We classify small \(S\) when **the inserted vertex belongs
to exactly one directed triangle**. Longer cycles through it are
allowed. This covers the first crossing of a cut between two arbitrary
tournaments.

For \(h\ge23\) the complete list at \(S\le5\) is
\[
\begin{array}{c|cc}
 S& h& g\\\hline
 1 &\text{none}&\\
 3 &2pq-1&3pq\\
 5 &6\cdot2^m-1&9\cdot2^m+1\\
 5 &10\cdot2^m-1&15\cdot2^m+1
\end{array}
\]
Here \(p,q\) independently belong to
\(\{1\}\cup\{2^i+1:i\ge1\}\), and \(m\ge1\). Retain only
rows meeting the threshold on \(h\). Each listed case is realized.
For **every fixed \(S\)** the attainable parent counts form a finite
union of families
\[
          A+B2^i+C2^j+D2^{i+j},\qquad i,j\ge0 ,
\]
with integer coefficients and either variable possibly
absent. In particular they occupy \(O_S((1+\log X)^2)\) values up
to \(X\). The exponent two is attained at \(S=3\).

The first \(S=5\) parent above 21 is the transitive spine with
one apex of word \(11000\). This is the reverse complement of
\(11100\) from the [signed triangular orbit](chan-pak-defect-and-signed-fractions.md).
There are two distinct ways to leave that same board. The insertion
gives \(23\to37\). The [four-vertex construction](chan-pak-figurate-operations-and-moore-transition.md)
on a transitive seed of size two gives \(23\to25\) by one flip
after converse and relabeling. These two outgoing moves persist
at every \(6\cdot2^m-1\), where the flip gives \(6\cdot2^m+1\).

## Counting both sides of the cut

Let \(L\to v\to R\). The unique triangle condition means all
arcs between \(L,R\) go forward except a single arc \(b\to a\),
with \(a\in L,b\in R\). On a marked tournament \((L,a)\) use
the three integers
\[
 p=H(L),\quad u=\#\{\text{Hamilton paths of }L\text{ ending at }a\},
 \quad X=\#\{(P,Q):P,Q\text{ cover } L,\ Q\text{ starts at }a\}.
\]
Path covers here are vertex-disjoint, ordered and exhaustive.
The first word may be empty. Read the same three integers
\(q,w,Y\) on \((R^{\rm op},b)\). The differences \(s=X-p\) and
\(t=Y-q\) count covers where concatenation fails, by cutting a full
path just before the mark. In particular \(s,t\ge0\). These
statistics also occur in the [one-exit law, THM-4862](../01-canon/theorems/THM-4862-one-exit-extension-law-the-readiness-digit-is-the-cycle-count-of-the-entry-attachment-fibonacci-bijection-ready-floors-through-order-10-and-the-full-digit-c2-sweep-realises-every-odd-number-in-307-26551.md).

A parent path omitting \(b\to a\) is a left path followed by a
right path, excluding precisely \(uw\) bad joins. A path using
\(b\to a\) has the unique form
\[
             L_1\, R_1\, L_2\, R_2,
\]
with \(R_1\) ending in \(b\) and \(L_2\) beginning at \(a\).
The other adjacencies across the cut are automatic. This gives
\(XY\) choices. In a path omitting the return arc there is one
insertion slot for \(v\), in a path using it there are two.
Deleting \(v\) can also break an adjacency, precisely when the
segment \(a,v,b\) occurs. Then the old return arc cannot occur,
and there are \(uw\) such words. Thus
\[
 h=pq+XY-uw,\qquad g=pq+2XY,\qquad
 \boxed{S=sq+tp+st+3uw}.
\]
In particular
\[
                S\ge(s+u)(t+w),
\]
since \(p\ge u,q\ge w\). More than one return arc can invalidate
the product formulas even if they share one end. For example take
a transitive triple with its first vertex in \(R\) and the other
two in \(L\). Both return arcs share the first vertex. Inserting
\(v\) gives 5 paths, whereas retaining only the arc to the first
of the two left vertices gives a different parent count.

## The information in a bounded slack

Let \(U=L-a\) and \(O=\{x:a\to x\}\). Then
\[
 s+u=H(U)+
 \#\{(P,Q):P,Q\text{ cover }U,\ P,Q\ne\varnothing,\
                  \operatorname{last}(P),\operatorname{first}(Q)\in O\}.       \tag{1}
\]
In a broken cover of \(L\), the left word ends in \(O\), and the
right starts at \(a\). If the right word is just \(a\), the
possibilities together with the good terminal paths counted by
\(u\) give \(H(U)\). Otherwise erase \(a\) to obtain the second
term of (1). Use \(H(\varnothing)=1\).
Both factors in the slack bound are at least one, so \(H(U)\)
and the second term are each bounded by \(S\), on either flank.

List strong components of \(U\) in forward order. The total
order of the nonsingleton components is bounded in terms of
\(S\), by multiplicativity and the [Busch bound in THM-4744](../01-canon/theorems/THM-4744-interval-chains-attain-busch-and-are-the-extremal-strong-tournaments-through-order-twelve.md).
Indeed each component of size \(k\ge3\) costs at least
\(5^{(k-1)/3}\). Also a nontrivial strong tournament admits a
Hamilton cycle, so a Hamilton word can start or end at any
specified vertex. For completeness choose a longest cycle. An
outside vertex comparing both ways with it could be inserted
at a change of orientation. Otherwise each outside vertex beats
or loses to the entire cycle. Strongness would require an arc
from a loser to a winner and these two could be inserted together.
Thus the cycle spans.

If \(u=0\), every vertex of the final component of \(U\) is in
\(O\), since every such vertex can occur last. Take the longest trailing string of components all losing to \(a\).
It forms a nonempty tail \(Z\) after the rest \(L_0\), which
contains \(a\). Every Hamilton path in \(L_0\) splits before
\(a\), and an entire Hamilton path of \(Z\) can be appended to
the first word. The join to the second is broken since \(a\)
beats \(Z\). This gives \(s\ge H(L_0)H(Z)=p\) even when \(a\)
lies in a nonsingleton component of \(L_0\). Hence \(pq\le S\) and
\(h\le 3S\). The same conclusion holds for \(w=0\).

For arbitrary fixed \(S\) we can thus restrict to \(u,w>0\).
If \(O\) is empty, \(p=u=H(U)\) and \(s=0\), a finite list.
Otherwise mark the first and last components meeting \(O\).
If distinct, each intervening component can independently go to
either word of the second term of (1). Put the last marked
component at the end of the first word and the first marked
component at the start of the second, with marked endpoints.
Assign all earlier components to the first word and all later
ones to the second. Hence at most \(\log_2 S\) components
intervene. The entire inclusive middle \(M\) therefore has
bounded size, also when the two marked components agree.

Write \(U=E\to M\to Z\) as an ordinal sum. All of \(E,Z\)
beat \(a\). The earlier part \(E\) simply multiplies the
statistics by \(H(E)\), since every cover whose second word
begins at \(a\) must place \(E\) in the first word. If \(Z\)
is empty there are only finitely many resulting triples.
Otherwise \(u=H(U)\), and the second term of (1) is the
corresponding count on \(M\) times \(H(E)H(Z)\). All of \(Z\)
must be in the second word there. Thus \(u,s\) remain fixed
when varying the number of singleton components of nonempty \(Z\).

For the total count put
\(Q(Z)=\sum_{V\subseteq Z}H(V)H(Z-V)\) and let \(X_M\) be the
third statistic on \(M+a\). Splitting a path before \(a\)
gives exactly
\[
        p=H(E)\big(H(M+a)H(Z)+X_M(Q(Z)-H(Z))\big).
\]
If no tail vertex precedes \(a\), the full tail comes last.
Otherwise the nonempty first portion of the tail just before
\(a\) repairs every broken join as well as every good one.
This accounts for the two terms. Ordered two-path cover counts
multiply across ordinal sums, by restriction and concatenation
in each word. A singleton multiplies \(Q\) by two. Thus each
flank gives finitely many triples of the form
\((p_0+p_1 2^i,u,s)\) with \(i\ge0\). Here \(p_0\) can initially
be negative. Absorb a compulsory singleton if \(Z\) would
otherwise be empty. Equivalently, use the nonnegative expression
\(p(0)+p_1(2^i-1)\).

For fixed choices of the bounded parts, imposing \(S=sq+tp+st+3uw\)
either bounds an exponent or leaves it entirely free, as both
flank sizes are nondecreasing functions of their separate
exponents, strictly increasing for an unbounded tail. Hence
substitution into \(h\) proves the stated finite union. Constant
triples may instead omit their exponent. All retained families
extend by arbitrary singleton tail insertions. Since \(h\ge pq\),
each genuinely varying exponent is \(O_S(1+\log h)\), proving
the upper bound on distinct counts.

## The low layers

At \(h\ge23,S\le5\) neither terminal statistic vanishes. The
formula forces \(u=w=1\). Thus \(S\ge3\).

At \(S=3\) necessarily \(s=t=0\). By (1), \(H(U)=1\), so
\(U\) is transitive. In fact a directed triangle would already
give at least three paths by the odd-cycle formula. At most
one vertex lies in \(O\), since two distinct components meeting
\(O\) give a positive second term. A single apex win followed
by \(i\ge1\) losses gives exactly \(p=2^i+1\), by the
[apex recurrence](chan-pak-intersecting-triangle-cores.md).
An apex win at the last site would violate \(u=1\).
The empty win set gives \(p=1\). All these possibilities
do have \(u=1,s=0\), independently on either flank. This
proves the first family. To see that the logarithmic square is
attained, vary \(2\le i<j\le\lfloor(\log_2 X)/3\rfloor\).
The four distinct powers in
\((2^i+1)(2^j+1)=2^{i+j}+2^j+2^i+1\)
recover \(i,j\). All resulting parents are at most \(X\) for
large \(X\).

At \(S=5\) we have \(sq+tp+st=2\). Both positive is impossible,
and by swapping flanks with converse we can take \(s=2,q=1,t=0\)
since \(q\) is odd. Now \(H(U)\le3\). If it were three,
there would be exactly one odd cycle by the packing formula,
hence only a triangle with transitive padding. Indeed in a
strong component any vertex lies on a triangle by taking an
out-neighbor beating an in-neighbor. Since \(u=1\) the three
paths cannot end at a common terminal singleton. The terminal
triangle has two vertices in \(O\). Splitting a directed cyclic
ordering between these two vertices in the direction of their
arc gives a positive second term of (1), impossible when
\(s+u=H(U)=3\).

It remains that \(U\) is transitive, with its last site outside
\(O\). Each pair of marked sites at distance \(d\) contributes
\(2^{d-1}+[d=1]\) to (1)'s second term. If the later one ends
the first path, all intermediate sites are free. In the opposite
order the sites must be adjacent. Thus there are exactly two
marked sites at distance one or two. After removing leading
zeros the words are \(11\,0^m\) and \(101\,0^m\) with \(m\ge1\).
The recurrence gives \(p=3\cdot2^m-1\) or \(5\cdot2^m-1\).
The other flank can be a single vertex. Consequently
\(h=2p+1,\ g=3p+4\), as in the table.

This classifies the specified insertions. The assumption is
about triangles through the inserted vertex, not the number of
triangles elsewhere. A construction using more return arcs,
different deletions or a replacement need not pass this test.
The unrestricted Chan–Pak assertion remains **OPEN**.

## Reproduction

The [checker](../04-computation/experiments/chan_pak_star_cuts_at_fixed_extension_slack.py)
checks all 2,553 pairs of labeled flanks with the roots named
zero and at most six old vertices in total. It compares direct
path recursion with the two independent cover registers, tests
larger low-slack instances and includes a two-return control.

    python3 -B 04-computation/experiments/chan_pak_star_cuts_at_fixed_extension_slack.py
    python3 -OB 04-computation/experiments/chan_pak_star_cuts_at_fixed_extension_slack.py
