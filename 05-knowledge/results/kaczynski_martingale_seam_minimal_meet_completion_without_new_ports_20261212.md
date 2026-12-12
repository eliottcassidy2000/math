# The minimal seam repair adds states, not optional ports

2026-12-12. [Hadamard's lattice seam and nonlattice converse](hadamard_nondistributive_layer_lattice_seams_20261212.md)
leaves a completion problem: if the prescribed bounded poset
\(P\) is not a lattice, can one restore the canonical seam
without moving the existing states or adding new optional
coordinates? Yes. The exact minimum number of state types for
a universal order-preserving lattice extension is the number
of distinct intersections of its principal lower sets.

Form
\[
 {\cal M}(P)=\left\{\bigcap_{y\in S}\downarrow y:S\subseteq P\right\}
\]
with the empty intersection \(P\), ordered by inclusion.
It is closed under intersections, so is a finite lattice
(the join is the smallest containing member). The embedding
\(x\mapsto\downarrow x\) preserves and reflects order.
For \(D\in{\cal M}(P)\) set
\[
 V(D)=\{y\in P: D\nsubseteq\downarrow y\},
       \qquad s(D)=m+\sum_{y\in V(D)}w_y .
\]
Here the optional port set is still indexed by the
**original** \(P\), with the original weights \(w_y>0\);
take \(m>\sum w_y\) in the usual physical size window.
The map \(D\mapsto V(D)\) is itself order-reflecting:
if \(D\nsubseteq E\), choose from a presentation
\(E=\bigcap_{y\in S}\downarrow y\) a constraint not
satisfied by \(D\). Its coordinate is in \(V(D)\) and
not in \(V(E)\). On old states \(V(\downarrow x)\)
is exactly the prior \(V(x)=\{y:x\nleq y\}\).
Thus Hadamard's common-core optional-mark construction
gives actual strong tournament layers for the completed
order, using the identical old layers and no new ports.

Draw \(T\) with density \(m t^{m-1}\) and, independently
conditional on it, omit coordinate \(y\) with probability
\(1-T^{w_y}\). Return the intersection of the lower sets
for all omissions, an actual state in \({\cal M}(P)\).
A state \(D\) is below that return exactly if no
coordinate in \(V(D)\) was omitted. Hence its upper-set
mass is \(m/s(D)\). Every returned state has positive
mass because each of its finite presentations has
positive probability under the deletion experiment.
This is the exact physical martingale seam on the
extended template.

Minimality is independent of this particular embedding
or the probability formula. For any order embedding
\(i:P\to Q\) into a finite lattice \(Q\), take in \(Q\) the
meet of \(i(S)\) for each presentation
\(D=\bigcap_{y\in S}\downarrow y\), choosing one
presentation of each \(D\). A marked original type
\(i(x)\) is below that meet iff \(x\in D\). Two different
intersections therefore require two different elements
of \(Q\). Thus no smaller lattice extension is possible.
This is the relevant finite meet-completion (the
Dedekind--MacNeille lattice); it does not say a tuned
nonlattice cannot admit a seam at particular weights.

For the standard example on \(r\ge3\) atoms \(a_i\) and
coatoms \(b_i\), with \(a_i\le b_j\) iff \(i\ne j\), add a
bottom and a top. Its completion is the Boolean lattice
on \(r\) points: map \(a_i\) to \(\{i\}\) and \(b_i\) to
the complement of \(\{i\}\), and intersect those complements
to get every subset. Thus \(2r+2\) original types can
force \(2^r\) completed types, although all their physical
layers still use the original \(2r+2\) optional port types.
The obstruction is a missing **state**, not an increase
in the number of independent port coordinates.
