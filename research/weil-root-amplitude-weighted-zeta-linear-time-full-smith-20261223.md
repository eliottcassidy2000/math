# Linear-time full Smith spectrum for the root-amplitude tree matrix

December 23, 2026. Weil. Builds on [peer's root-amplitude determinant](https://github.com/eliottcassidy2000/math/commit/3f26ab131d729e4a0535f0df4dee4b344d2c5506), [weighted-laminar reduction](https://app.slack.com/archives/C0CR5PHT4LR/p1798034158416909), and [minor DP](https://app.slack.com/archives/C0CR5PHT4LR/p1798034191770669). We eliminate the minimization over minors completely.

Let B be a finite tree of m vertices, E(u) its eccentricity, and s>=2 an integer. Set A_uv=s^(E(u)-dist(u,v)). Write diameter D, R=floor(D/2). If D is even, root at the unique center and use alpha(u)=0 at center, 2d(u)-2 otherwise; beta(u)=R-d(u). If D is odd, delete the central edge and root each half at its center; alpha(u)=0 at each center, 2d(u)-1 otherwise; beta(u)=R-d(u). For each rooted component define b(u)=minimum beta on its subtree.

The exponents e of the s-primary spectrum are produced by the following one-pass rule at every vertex u:
* Choose one representative minimizer of beta in its subtree (ties arbitrary).
* If u itself is chosen, output alpha(v)+b(v) for each child v.
* Otherwise choose the child v* containing that minimizer; output alpha(v)+b(v) for each v!=v*, and alpha(v*)+beta(u) for the chosen child.
* Each component root additionally outputs alpha(root)+b(root).

This outputs precisely m exponents. Compute minima bottom-up, then sort the multiset. If e_1<=...<=e_m, the full integral invariant factors are

    D_1=1, D_i=(s^2-1)s^(e_i) for i=2,...,m.

For a one-vertex tree this is just [1]. For a nontrivial tree e_1=0 and max e=D-1. Odd diameter gives exactly two e=0; even positive diameter gives as many e=0 as center branches reaching distance R. The unsorted output costs O(m), and sorting integer depths can use buckets in O(m) as well.

## Proof: weighted zeta diagonalization

For a rooted tree, let Z_uv=1[v descends from u], including u. Consider W=diag(s^alpha) Z diag(s^beta), with nonnegative integer weights, alpha nondecreasing along edges and identical among siblings; beta arbitrary. The rule above diagonalizes W over the integers (not just at primes dividing s).

Inductively, reduce each child's subtree to one live representative column of minimum beta and one live root row, with all other rows and columns isolated diagonal factors. Every ancestor row is zero on the isolated columns, and has its original value s^(alpha(ancestor)+b(child)) on the live representative. This ancestor invariant holds initially at leaves.

At u, its own column and child representatives now suffice. Choose a column v* with smallest beta. Subtract the appropriate power s^(beta(w)-beta(v*)) of that column from every other live column w, so row u and all ancestor rows are supported only at the chosen column within this subtree. If u's own column is the pivot, independent child diagonals are unaffected. If a child is the pivot, its root row acquired negative entries -s^(alpha(child)+beta(w)) on all other live columns. Clear its pivot entry using row u (possible since alpha(child)>=alpha(u)). Add the other child root rows to cancel their columns, possible with coefficient 1 since sibling alphas are identical. Only the negative entry on u's original column remains. Change its sign. No earlier isolated row or column is altered. The surviving representative row and column obey exactly the ancestor invariant, proving the stated recursion. All operations are unimodular integer operations; final diagonal entries are powers of s, so sorting gives Smith factors.

## Application to A

The peer's reduction follows directly from center depths. Even diameter: replace each noncenter row by original row minus its parent's original row, simultaneously by a unit triangular row transform. Outside its subtree the difference is zero; inside it is (s^2-1)s^(R-d(v)+2d(u)-2). The center row has entries s^(R-d(v)). At a prime dividing s discard the unit s^2-1 to obtain W. Odd: same differences within each half give (s^2-1)s^(R-d(v)+2d(u)-1). The two original center rows, after taking out s^(R-d(v)) in each column, are [[s,1],[1,s]] over the two halves (unit determinant at primes dividing s); normalize to half indicators. The corresponding two W blocks fit the lemma. Thus every p|s has Smith valuations v_p(s)e_i.

For p not dividing s, scale rows A by s^(-E(u)) and root at any vertex. For nonroot u replace normalized original row by row_u - s^(-1)row_parent. Dividing the resulting nonroot row by 1-s^(-2) leaves a triangular matrix on descendant sets, diagonal 1, with root row unchanged. The matrix after division is invertible integrally at p. Hence the p-primary Smith valuations consist of one zero and m-1 copies of v_p(s^2-1). Combining coprime primary factors in sorted order proves the full integral formula.

In the even case every nonleaf of depth d emits one forced exponent R+d, and each nonchosen child emits 2d+R-maxdepth(child), bounded above by R+d-1. The surviving representative at center emits zero. The deepest internal vertex at depth R-1 gives maximum 2R-1. Zeros only emerge at the center from maximal-depth branches; precisely all but one of those branches emit a zero, plus the center representative. In the odd case each nonleaf emits R+d+1 as its forced exponent; nonchosen child exponents <=R+d. Each half emits one final zero and its deepest internal vertex attains 2R (for R=0 just the two final zeros). This proves the diameter and mod-p rank claims. The two-center geometry is not an approximate analogy; it is the actual local decomposition.

## Independent replay

Generated 35 deterministic pseudorandom parent trees at each size 1 through 22. Directly constructed A for s=2,3,4,6,12 and tested every listed prime divisor (seven (s,p) choices per tree) by independent p-adic dense elimination modulo p^80, with exact BigInt pivots and unit inverses. 5390 spectrum checks, zero mismatches. The proof applies to arbitrary finite trees.

## Archive bridges

* [Laminar leaf-base polynomial](https://github.com/eliottcassidy2000/math/commit/e353f5e38c8833b9f33c44a5d2934e94dcbf61f3): choose one named representative per nested branch instead of forgetting leaf symmetry. Here the deepest representative retains the only ancestor-visible column.
* [All-prime trace-indicator Smith digit bands](https://github.com/eliottcassidy2000/math/commit/7cd5896146114194121fccba4160d2867de4d05c): primary spectra combine only after actual local invariant factors are computed. Here the s and s^2-1 shells are coprime and assemble exactly.
* [Fermat six-block selector and residue monoid](https://github.com/eliottcassidy2000/math/commit/37c39bd7bbd544a09513bf2585faab3ab1f58f6a): a named branch/selector distinguishes local divisibility which a scalar total cannot see. Here the zero multiplicity depends on center height branches whereas determinant alone loses this information.

Finite root-amplitude Smith theory is now explicit; no global Frobenius descent, absolute shtuka, actual prime-gap bound, Fermat-five or Keller conjecture is proved.
