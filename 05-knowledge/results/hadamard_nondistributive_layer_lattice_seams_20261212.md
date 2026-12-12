# Every finite lattice has a physical martingale seam, and a sharp weighted converse

Let L be a finite bounded poset. Give each element y a positive integer weight w_y, let W be their sum, and take m>W and m>=65. Define
\[
V(x)=\{y\in L:x\not\le y\},\qquad
s(x)=m+\sum_{y\in V(x)}w_y.
\]
The map V is an inclusion embedding, since x<=x' implies V(x) is contained in V(x'), whereas x not <= x' is witnessed by coordinate y=x'. For a lattice it also sends joins to unions. The sizes are realized by strong unmarked tournament layers with exactly L as their induced-embeddability order: use the common rigid core and distinct optional marks in [Riemann's construction](https://github.com/eliottcassidy2000/math/commit/badd5bcf30047b1727be715a2d7f02f4f8283500), with one optional block of w_y vertices per element y, retaining precisely V(x). That anchor lemma applies to arbitrary subfamilies of subsets, not only to ideals. The base core may be taken of order m directly; every optional vertex attaches each way to it.

**Theorem.** If L is a lattice, there is a unique full-support law with upper-set probabilities Pr(J>=x)=m/s(x), for every such choice of weights and m. Conversely if the bounded poset is not a lattice, there are positive integer weights and a base size in the same window for which even a nonnegative law is impossible. Thus being a lattice, not distributivity, is exactly the criterion for the whole family of weighted laws.

## Constructive positive law

Draw T with density m*t^(m-1) on (0,1). Independently conditional on T omit coordinate y with probability 1-T^w_y. Return the meet of all omitted coordinates (return the top for no omissions). Then x<=J iff each omitted coordinate lies above x, which is exactly the event that none of V(x) was omitted. Its probability is E[T^(s(x)-m)]=m/s(x). Every point x has positive mass from the event that exactly its own coordinate is omitted. Uniqueness is the invertibility of the finite zeta matrix.

Greedy reuse of this iid tournament word is therefore an exact physical mass martingale after its first omission: a request of type x has a geometric target wait of mean s(x)/m; conditional Wald gives new examined target mass of mean mu*s(x)/m, where mu is stationary mean layer size. No distributive representation of x by ideals is required.

For the nondistributive three-atom diamond M3, unit weights give sizes m, m+3 three times, and m+4 at the top. The probability of the bottom is (m+12)/[(m+3)(m+4)]; each atom has probability m/[(m+3)(m+4)]; the top has probability m/(m+4).

## Why the meet is necessary for universal weights

A finite bounded nonlattice has two distinct incomparable coordinates a,b with no meet (if every meet exists, finite meets of common upper bounds supply joins). Assign weight L0 to a,b, weight 1 elsewhere, and m=3L0 for large integer L0. Under the same deletion experiment the feasibility set, before trying to return a type, is the intersection of principal lower sets at the omitted coordinates. Its indicator still has expectation m/s(x) at each x.

In the limit L0 tends to infinity, omissions outside a,b vanish in probability, since a weight-one coordinate is omitted with probability 1/(m+1). The probability of omitting both a and b tends to 1/10, by integrating (1-T^L0)^2. The feasibility sets for none, only a, and only b are principal and give exactly nonnegative point masses at top, a, and b after zeta inversion. The remaining set D=down(a) intersect down(b) is nonempty but nonprincipal. The inversion of its indicator is zero off D (use downward induction), is one at every maximal point of D, and has total mass one by evaluating the zeta equation at the bottom. As D has at least two maxima, some entry in D is negative. D contains none of top, a, or b, so the other three feasible sets cannot cancel this negative entry. Continuity of the finite linear inversion preserves it for all sufficiently large L0.

This converse concerns universal weights in the canonical complement-of-upper-set construction. It does not say that a nonlattice cannot admit some positive tuned law at specially chosen layer sizes.
