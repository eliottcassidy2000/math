# Exact successors by keeping the last binary digit

**FINITE-EXACT.** For every odd \(23\le L<250\,000\,000\), there are
two strong tournaments on the same at most 35 vertices with Hamiltonian
path counts \(L,L+2\). Their orientations differ on at most **six**
edges, all within a common block of at most ten vertices. All other
vertices form a common transitive prefix. The number of lower targets
tested is 124,999,989.

**PROVED using finite profiles.** The same finite list supplies
unbounded families of exact successor pairs. Even after restricting to
profiles with coprime coefficients, in every odd residue and every
sufficiently wide window as specified below, the mean number of
presentations per eligible integer is greater than **13**. This exceeds
the necessary first-moment condition of the
[sevenfold window, (6)](chan-pak-seven-unrestricted-cube-root.md).
We do not require a sevenfold companion.

## A smaller condition for a common prefix

Use the [marked vertex formula](chan-pak-remarking-23-and-seven.md).
A marked core consists of an ordinary tournament \(C\) and a vertex
\(b\) beating the subset \(W\subseteq C\). Let \(h=H(C)\),
\(k=H(C+b)\), \(\alpha\) count full paths of \(C\) starting in \(W\),
and \(t\) count ordered two-path covers of \(C\) whose first path
is nonempty and ends outside \(W\). The second may be empty.
Add a transitive prefix beating all of \(C\), with wins of \(b\)
given by the unpadded binary expansion of \(n>0\), high bit first.
If \(e=n\bmod2\), then
\[
 L=c+(h+t)n-hP(n),\qquad c=k-e\alpha,\qquad
 P(2u+j)=P(u)+j(u+(u\bmod2)),\quad P(0)=0 .
\]
Here \(j\) is a bit. Require that some full path of \(C\) ends
outside \(W\). This gives a spanning cycle through \(b\), the prefix,
and that path.

For an exact successor on **all** addresses of parity \(e\), it
suffices to match \(h,t\) and change \(c\) by two. On even addresses
there is no restriction on the two start counts. On odd addresses
their difference can cancel an arbitrary part of the raw height
difference. The correction holds at the ordinary integer level.
Conversely a constant difference on that parity forces equal \(h,t\).
For \(e=0\) compare \(n=2,4\) then 6. For \(e=1\) compare \(n=1,3,5\)
where \(P\) has values \(0,2,2\). In each case \(1,n,P(n)\) are
linearly independent on the three probes.

For example, take a nine-vertex ordinary core with reversal mask
34360263684, tagging it first by 499, then by 487. Bit positions of
the reversal mask index pairs \((i,j)\), \(0\le i<j<9\), in
lexicographic order from zero. An unset bit directs \(i\to j\).
Tag bits specify \(W\). The lower profile is
\((h,t,e,c)=(157,441,1,377)\). Every positive odd \(n\) gives
\[
       377+598n-157P(n),\qquad379+598n-157P(n).
\]
At \(n=1053\) these are 511379 and 511381. Two contacts change.
Even permuting the nine ordinary sites while fixing \(b\), the
two cores cannot be aligned by one reversal. This last assertion
is specific to those two representatives.

## Enumerating the menu and checking the integers

Use orders three through eight, omitting ordinary cores with a
universal source from the prefix search. Such a source can instead
be read as one more prefix digit. For each tag and each parity, store
the key \((h,t,e,c)\). For equal keys keep the least triple of order,
tag and reversal mask from the input. Match each retained key to
\((h,t,e,c+2)\). Test for equal order and at most six changes by
permuting the ordinary vertices, including the comparisons with \(b\)
when counting changes.

For clarity the profile computation uses subset recursions for paths
starting or ending at a specified site, removing that site and summing
over legal neighbors. Let \(s_i,d_i\) count full paths starting and ending
there, respectively. Let \(f_{ij}\) count two-path covers with first
path ending at \(i\), second starting at \(j\). Sum the products of
these two endpoint counts over complementary nonempty subsets. Thus
\[
 t=\sum_{i\notin W}(d_i+\sum_j f_{ij}),\qquad
 k=\sum_{i\notin W}d_i+\sum_{j\in W}s_j+
                      \sum_{i\notin W,j\in W} f_{ij}.
\]
These identities also allow updating all tags one bit at a time.

The indicated input yields 25,128 pairs before the order and edit
test, including 19,999 with \(\gcd(h,t)=1\). The test retains 22,726
pairs in total. Five more pairs of ordinary order nine are supplied
directly. For each profile, enumerate positive addresses of its parity
with \(c+tn\le250\,000\,000\). This is exhaustive because
\(0\le P(n)\le n\) by induction. The checker verifies \(t\ge9,c\ge0\).
Consequently the prefix has at most 25 digits. Set a bit for each
actual odd height produced. A separate direct search and eleven
explicit small pairs handle 69 missing targets below 1000, allowing
the prefix to be empty. For an empty prefix, a full path starting
in \(W\) and one ending outside \(W\) suffice for strong connectivity.

**Hostile control.** The resulting list still misses exactly three
lower heights above 1000 in the stated range. Enlarging it by the
following three profiles closes those holes. The checker verifies
both the missing list and the repair, including the paired core
masks and an independent adjacency recount at a small address of
each extra profile.

| Missing lower height | \(h\) | \(t\) | \(e\) | \(c\) | Exact address |
|---:|---:|---:|---:|---:|---:|
| 161265007 | 219 | 5062 | 0 | 2749 | 30882 |
| 164188615 | 159 | 188 | 0 | 285 | 535682 |
| 183288701 | 297 | 297 | 0 | 497 | 379386 |

The check uses explicit representatives. The claim of successful
coverage needs no completeness theorem about the input generator.
The intermediate counts and holes refer to the specified input and
tie-breaking rule.

## Surplus of presentations and its limit

Take \(X^{1/2+\epsilon}\le W_0\le X\), \(0<\epsilon<1/2\),
and an odd residue modulo \(2M\), \(1\le M\le X^{\delta_\epsilon}\)
for sufficiently small \(\delta_\epsilon>0\). For a retained coprime
profile, the number of presentations in that class in
\((X,X+W_0]\) is
\[
 (1+o(1))\,\frac{W_0}{2M}\,\frac{2}{h}\log\left(1+\frac h{2t+(1-e)h}\right) .
\]
Indeed apply [the address count (6)](chan-pak-seven-unrestricted-cube-root.md)
to \(k+(h+t)n-hP(n)-\alpha(n\bmod2)\) of the lower core. In its
split \(n=Ju+b'\) keep just \(b'\equiv e\bmod2\).
The free high digits and the character estimate are unchanged.
The reversed fractions of these suffixes occupy **one half**
of the unit interval, so the integral in that argument must instead
be taken on the selected half.
More precisely, the factor relative to the number of eligible integers
is
\[
  2\int_{e/2}^{(e+1)/2}\frac{dr}{t+h-hr}
  \ \ge\ \frac4{4t+(3-2e)h}
\]
by convexity. Summing this lower bound, rounding each summand down to
a multiple of \(10^{-8}\), gives **13.00048641** already on the coprime
subset of the 22,726 pairs. Before the edit test the corresponding
sum of integrals is about 15.2964.

**OPEN.** Surplus counts include collisions. The three actual omissions
of the shorter list show why a first moment alone cannot prove that
the error vanishes at every target. A remaining question is whether
the required ordinary core order can be bounded uniformly or must
grow with the target.

## Reproduction

Use the [C++ checker](../04-computation/experiments/chan_pak_parity_menu.cpp)
and nauty's standard upper-triangle tournament output. An optional
argument prints a witness for a specified odd lower height in the range.

    c++ -std=c++17 -O3 04-computation/experiments/chan_pak_parity_menu.cpp -o /tmp/cp-menu
    for r in 3 4 5 6 7 8; do gentourng -q "$r"; done | /tmp/cp-menu 161265007

For individual targets outside this range, the [exact inverse and
incidence tests](chan-pak-address-incidences.md) use the same executable
with the option `--profiles`. This writes the positive-prefix rows
before the bounded enumeration. For intervals at infinitely many
scales, the [fixed-slope construction](chan-pak-fixed-slope-runs.md)
uses only power-of-two prefixes and changes the matching condition.
