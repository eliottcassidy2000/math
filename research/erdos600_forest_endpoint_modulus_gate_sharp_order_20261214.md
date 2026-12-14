# The forest endpoint guard has an exact modulus and a sharp size

In a decorated exact-score graph, put a private size-one page on each edge of the movable forest F. If the signed size residues at movable sites are r, the linear low charges are A(r+1), with A the ordinary adjacency matrix. A constant charge c cancels in every balanced move. The problem is therefore A y=c1 with y=r+1. This includes the [odd-path quarter clock](https://github.com/eliottcassidy2000/abstract-structures/blob/4879bfb6278f91c56bb04f01374e1a771fe73182/abstract-concepts/exact-score-path-endpoint-quarter-clock.md) and the zero-charge B^i−1 construction; asking for a prescribed nonzero charge makes a new modular test.

**Theorem.** Every forest F determines a nonnegative integer g such that the charge c is realizable modulo m exactly when m divides cg. The integer charge is realizable over Z exactly when cg=0. For each integer g≥2 and degree bound Δ≥3, the smallest forest with this exact nonzero modulus gate has
$$
 2g+4\left\lceil\frac{g-1}{\Delta-2}\right\rceil-1
$$
vertices, attained by a tree. In particular the sharp subcubic order is **6g−5**. Degree-two forests have only g=0 or g=1. Thus a branched tree can pass precisely the moduli dividing a prescribed g while failing integrally at charge one, though the adjacency map itself has no torsion in its cokernel.

## Exact marked decoder over the integers and finite rings

Choose a maximum matching M, let I be its covered vertices, and U the unmatched vertices. The principal submatrix A_II has determinant ±1: on the covered induced forest its perfect matching is unique, and every nonzero determinant term is a collection of transpositions. The rank of A is |I|. Indeed the row/column double graph of its adjacency pattern consists of two copies of each bipartite tree. A nonzero minor requires a matching in that double graph, so its order is at most twice the maximum matching of F. Hence the Schur complement outside I is zero over the integers, and the same block elimination is valid over any ring.

Set y_U=0 and solve y_I=A_II^{-1}1. At each unmatched root u put δ_u=1−Σ_{v~u}y_v. For an arbitrary charge c, the cleared equation at u reads cδ_u=0, independently of the free coordinates on U. Take g=gcd_u |δ_u|, with empty gcd zero. Bézout gives the full modular and integral test. The obstruction is a content of the marked vector 1 in a free quotient, not torsion of the quotient. The same decoder applies to any other target vector by replacing 1 before eliminating.

On a path, write y_0=y_(n+1)=0. Starting with y_1=a, the recurrence has the repeating pattern (a,c,c−a,0). The far boundary imposes respectively a=0, c=0, a=c, or no restriction at n≡0,1,2,3 mod 4. This proves the degree-two assertion directly and identifies exactly what the quarter clock selects.

## Why the degree and order bound is sharp

Expand the unmatched equation by traversing an ordinary edge from u, then the matched edge, then an ordinary edge, and so on, terminating any branch that hits another unmatched vertex (its chosen value is zero). The paired row gives y_v=1−Σ y_child, where the children are the other matched neighbors of v's partner. Since F is a forest it is an actual rooted tree of distinct matched pairs. The root can start at most Δ branches; each pair can produce at most Δ−1 further pairs. If P pairs have positive sign and N pairs have negative sign in this alternating expansion, δ_u=1−P+N. Thus P≤Δ+(Δ−1)N and N≤(Δ−1)P.

Write D=|δ_u|≥2 and L=ceil((D−1)/(Δ−2)). If δ_u=D then N=P+D−1, so P≥L; if δ_u=−D then P=N+D+1, so N≥L−1. Both give at least 2L+D−1 matched pairs in this rooted expansion and thus at least 2D+4L−1 original vertices counting u. If the gcd gate is g≥2, some nonzero D is a positive multiple of g. Monotonicity gives the claimed lower bound, even for disconnected forests or many unmatched vertices.

For equality choose one unmatched root u, P=ceil((g−1)/(Δ−2)) positive pairs and N=P+g−1 negative pairs. Each positive pair gets between 1 and Δ−1 negative children, possible since P≤N≤(Δ−1)P. Use one selected negative child to carry each next positive pair along a chain; the other negative pairs terminate. Start the first positive pair at u. For each matched pair a−b, join its parent to a and join its children from b. This constructs one tree of maximum degree at most Δ. The displayed matching leaves only u unmatched and therefore is maximum. Its sole defect is 1−P+N=g. No other roots impose constraints.

For a given modulus m≥2, the minimum forest passing charge one modulo m but failing it over Z is consequently the same formula with g=m. Composite moduli require their entire multiplicity, not merely the proper-prime tests. This is a classification of the local charge guard, not an unrestricted Erdős #600 construction.

## Sharp finite precision ladder

For forests of order at most N and degree at most Δ≥3, test charge one modulo a collection of moduli with least common multiple L≥2. These tests certify an integral solution for *every* such forest if and only if
$$
 N<2L+4\left\lceil\frac{L-1}{\Delta-2}\right\rceil-1.
$$
If the tests fail to certify it, the minimum tree for g=L is a counterexample to the certification, not a failure of the individual tests. The subcubic cases are concrete: at 37 sites one can pass mod 7 and fail mod 49, and 289 sites are necessary and sufficient to pass mod 49 and fail mod 343. Here 289 is 17², but the mechanism is the alternating matching-pair bound, not a Fermat-prime criterion.

The decoder is linear-time in the forest order (arithmetic on O(log N)-bit integers): use a leaf-greedy maximum matching, then memoize the two directed evaluations per matched pair. Their dependency graph has no directed cycle, because every dependency follows an alternating nonbacktracking walk in the forest. After evaluating the unmatched residuals take their gcd. The separator costs no search over residues.
