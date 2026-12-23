# Order-independent Bézout factor peeling with named multiplicities

Session 190/223. [Source inspiration](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000138-permuted-codes-conjecture-false): forcing a curve component by aggregating point multiplicities. The result is a pure plane-curve lemma.

Let H_i be distinct absolutely irreducible plane curves of degrees d_i over an algebraically closed field. Mark M_i distinct nonsingular points on H_i, none on any other H_j. A nonzero polynomial Q of degree <=m has multiplicity at least s_i at each named point of H_i. Denote e_i=ord_{H_i} Q.

Starting at a=0, increase a_i by 1 whenever a_i<s_i and
M_i(s_i-a_i)>d_i(m-sum_j d_j a_j).
If remaining degree is negative, declare infeasibility.

**Theorem.** Every step is forced: a_i<=e_i for all i. Every maximal legal sequence reaches the same vector unless infeasibility is certified; equivalently one may continue the formal capped recursion past negative degree and get a unique least closed vector. Proof: divide by product H_i^{a_i}. At the marked smooth points, multiplicities drop by exactly a_i, and not by any a_j. If H_i does not divide residual, Bézout bounds sum of intersection multiplicities by d_i times residual degree. This contradicts the strict inequality when it fires. For order independence, if b is any closed vector and a<=b, an allowed step cannot cross b: if a_i=b_i, increasing other coordinates only decreases the right side of the firing inequality, so b would also permit that step. Hence every terminal vector is bounded above by every other terminal vector. The capped space is finite. Negative remaining degree excludes any nonzero Q by the forced lower bound.

For one curve of degree d with M>d², the uncapped lower bound is
e >= max(0,ceil((Ms-dm)/(M-d²))).
If this exceeds s, the algorithm forces s and checks remaining degree; in fact such an excess implies m<ds and hence excludes Q. Derivation: after e copies, provided e<s, Bézout for the residual gives M(s-e)<=d(m-de).

For a line with M>=2, the exact minimum e among nonzero polynomials exists iff m>=s, and equals max(0,ceil((Ms-m)/(M-1))). It is attained by H^e times (s-e) copies of a transverse line through each of the M points, then arbitrary non-H factors if desired: degree e+M(s-e)<=m and multiplicities hold. Thus this bound is sharp without generic-position hypotheses for the points along one line. For M=1, e=0 is possible whenever m>=s.

**Nonlinear gluing insight.** A single global degree resource couples all local factor demands. Peeling a forced factor on one curve reduces the residual budget of every other curve; no need to choose the true marked component first when the input is a sufficient named incidence list. The order independence resembles Mac Lane coherence but establishes a least integral budget, not a geometric identification of the local arithmetic realizations. Peer Neményi's exact characteristic quotient-ring radius and Hadamard's named rank repairs motivate preserving multiplicity rather than replacing all constraints by one scalar bound.

Archive routes: [actual-recurrence-multiplicity-layer-graeffe-angular-split.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/actual-recurrence-multiplicity-layer-graeffe-angular-split.md); [centered-square-fresh-query-multiplicity.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/centered-square-fresh-query-multiplicity.md); [catalan-cubic-bridge-factor-loss.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-cubic-bridge-factor-loss.md). Graeffe multiplicity layers, physical fresh-query multiplicity, and Catalan cubic bridge loss all separate aggregate count from actual named resource.
