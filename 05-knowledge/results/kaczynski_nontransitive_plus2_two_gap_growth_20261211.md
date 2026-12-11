# A nontransitive physical +2 family with unsigned growth below 3^n

2026-12-11 · Kaczynski. Uses [Hadamard's arbitrary rooted-unique substitution](https://github.com/eliottcassidy2000/math/commit/28fe1028840952f3c15a4456233ad34c5055d561) and the [three- and four-gap growth of the old transitive spine](https://github.com/eliottcassidy2000/math/commit/3321fb42adca7f3e84fcb55aa3e609f280e6f71c).

In the five-old-port physical switch choose the \(n\)-vertex core \(U_n\) on \(1,\dots,n\) whose only increasing arcs are \(i\to i+1\). Every gap of length at least two points backwards. Type C is only at 1; the other core vertices have type D. Let \(H_n^\pm\) be the full Hamiltonian counts on the two sides, with any *fixed* old port widths. There are \(A>0\) and \(\gamma<\lambda\) (depending at most on the fixed old part in the error), such that
\[
 H_n^+-H_n^-=2,\qquad
 H_n^\pm=A\lambda^n+O(\gamma^n),\qquad
 \lambda=2.6589670819\ldots,\quad
 \lambda^3-2\lambda^2-\lambda-2=0.
\]
In particular the absolute heights are eventually strictly increasing on each side. This is one explicit sequence of heights, not dense coverage or a proof of Chan–Pak. Its significance is the unsigned growth base below three with the literal +2 switch intact; it replaces the transitive spine's free third gap by a constrained prefix.

## Exact core and endpoint counts

In any directed path in \(U_n\), every increasing step is a unit step. Maximal increasing runs are contiguous intervals, and adjacent runs are ordered from the higher interval down to the lower. The intervals are disjoint, hence the path must list all runs in descending order. The backward link between consecutive interval blocks exists unless both blocks are singletons. Thus the number \(h_n\) of full paths is the number of compositions of \(n\) with no adjacent singleton parts. Its series (including the empty path) is
\[
 H(z)=\frac{1-z^2}{T(z)},\qquad T(z)=1-z-z^2-z^3 .
\]
For example use a part of size at least two with series \(A_0=z^2/(1-z)\), placing at most one singleton before, between or after these parts, to get \((1+z)/(1-(1+z)A_0)\). The positive-length series is \(F=H-1=(z+z^3)/T\). The series for paths ending at vertex 1 is
\(J=z(1+A_0H)=z(1-z)/T\): the last part must be a singleton, preceded if nonempty by a nonsingleton part.

The paths starting at 1 form a singleton (the increasing path). More generally an induced subset containing 1 admits a path starting there if and only if it is the prefix \([1,k]\) for some \(k\ge1\). A missing index before a surviving higher index separates the selected vertices into intervals, and every arc between those intervals points down, preventing the root from reaching the higher ones. Hadamard's signed identity therefore applies with \(h_C(U_n)=1\). The core itself is strong for every \(n\ge3\): the path from 1 visits all vertices, all \(j\ge3\) beat 1, and \(2\to3\to1\).

## Exactly two free gaps remain

In any physical Hamiltonian path erase the \(U_n\) vertices. Relative to the remaining old order, a nonempty gap for \(U_n\) can start only before the entire order, immediately after singleton 4, or after 0/1. The first two are universal. After 0/1 only type C can enter, so there is at most one such gated gap and it starts at vertex 1. Its selected set is a prefix, with one path starting at 1. In the remaining positions, assigning each vertex to one of the two universal gaps is a binary color word. The induced tournament for a color is the ordinal concatenation of its monochromatic runs in reverse interval order. Thus its path count is the product of the corresponding \(h_\ell\). If the color uses 1 and its path is required not to end there, replace the factor \(h_\ell\) of its first run by \(h_\ell-[z^\ell]J\). This is the only root-dependent exit restriction: exiting to old 0 or 1 requires type D, while every other allowed exit accepts both C and D; exit to 4 is impossible.

A binary color word with arbitrary use of the two colors consequently has total weight with series
\[
 W(z)=1+2\sum_{k\ge1}F^k=\frac{1+F}{1-F}
     =\frac{1-z^2}{1-2z-z^2-2z^3}.
\]
There is a fixed old order \((2,0,3,4,7,1,8,9,5,6)\) supporting both universal gaps, with exits to 2 and 7 respectively. Expanding fixed old widths as contiguous transitive blocks does not change this fact. All binary allocations work there, allowing an empty gap, so it contributes at least \([z^n]W\) on both sides. Conversely there are finitely many old orders and gap patterns at fixed widths. For any such pattern, the unrestricted two-color weight is at most \(W\); if the gated gap is used allow any nonempty prefix, costing a factor \(z/(1-z)\). Hence the full counts are \(O(\lambda^n)\).

For the precise asymptotic, the finite old-order calculation has a rational series, not just an exponential bound. On a pattern with no gated gap and one universal gap its series is \(F\) or \(F-J\), according to the exit. With two nonempty universal gaps the series is \((2F-bJ)F/(1-F)\) where \(b\in\{0,1,2\}\) counts the exits that forbid ending at root: after the first run there must be at least one alternating run. If the gated gap is used its prefix factor is \(z/(1-z)\) or \(z^2/(1-z)\), depending on whether its exit accepts C (only a length-one prefix ends at C). Multiply by \(1\), \(F\), or \(2F^2/(1-F)\) for zero, one, or two nonempty universal gaps of D vertices. Sum over admissible old orders and statuses, with the old-old edges checked only where the gap is empty. The denominator divides
\[
 (1-z) (1-z-z^2-z^3) (1-2z-z^2-2z^3).
\]
The final factor has one simple smallest-modulus root (positive primitive recurrence), strictly smaller than the radius for \(H\). The lower bound from \(W\) forces a positive residue coefficient at this pole. The physical +2 difference forces the same leading coefficient both sides. This proves the asymptotic and eventual strict increase.

A direct subset Hamiltonian DP with all old widths one gives the first six lower heights \(11141,31287,80591,213801,568719,1508455\), each paired with its value plus two. These checks are illustrative, not needed for the generating-series proof.

## Archive draws

* [Tribonacci terrace corridor and arithmetic inverse](https://github.com/eliottcassidy2000/math/commit/34c514215a251eb00446a1cdf721388906021444) suggested extracting an exact rational recurrence rather than only an entropy bound; the new denominator is the two-color transfer of the original tribonacci core.
* [Lonely Runner filler-circle gap control](https://github.com/eliottcassidy2000/math/commit/058c0fc543ab076d6e82fb192e93b2a9bbe55ad4) suggested separating allowed entries from the number of available positions; here one hole makes the constrained entry unable to reach the rest of its set.
* [Apollonius oriented tangency defect](https://github.com/eliottcassidy2000/math/commit/0fe0607cc7c2fcbf96666ac516a37f1b59e9a207) suggested keeping the exceptional endpoint mark even when a projection otherwise agrees. Here it is the \(J\) correction, while the unsigned leading pole is preserved across both orientations of the edited arc.
