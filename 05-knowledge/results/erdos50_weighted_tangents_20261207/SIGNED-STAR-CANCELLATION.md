# Where the sign lives: prime stars, tournament forks, and polyhedral links

This follows [Largest-prime stars](LARGEST-PRIME-STARS.md). The inherited idea is to retain the two ports before folding them: in the signed path responses a net zero can hide nonzero contributions; in the marked Moore charts a local closure law does not tell you that the global gluing exists. Three different versions of “closes” are made explicit below. No conjecture or bounty is claimed solved.

## 1. The reflected defect +5 is absent from *every* star at 3/4

For a finite prime set S, put P=∏p, R=∏(p−1), X=R/P, D=4R−3P. In any neighborhood of 3/4 contained in (2/3,1), neither 2 nor 3 can occur in S. Thus every factor p−1 is either 0 or 1 modulo 3. In particular D≡0 or 1, **never 2**. The two mirror packets D=±d cannot both exist anywhere in the head when 3∤d, not merely within the same deletion star. The two lanes are: no selected prime 1 mod 3 (D≡1), or at least one (D≡0).

At the last D=1 Fermat-prefix core, P=1431655765, R=1073741824. Appending q gives D=q−2³². Trial division through sqrt(q) verifies that 4294967291 and 4294967311 are prime and give −5 and +15, while 4294967301, the reflected +5, is divisible by 3. The missing +5 is global. This obstruction is in integer defects, not in real positions: X−3/4=D/(4P), and the atom weight in a finite head is M_y/R. Comparing opposite sides at scale h must retain both the denominator and the lane.

**Support lower bound.** Suppose a finite product with at most k primes lies within h of 3/4. Write v_i=R_i/P_i for its sorted prefix; every proper prefix that lies above 3/4 satisfies v_i−3/4≥1/(4P_i). A prefix at or below 3/4 cannot be an anchor and cannot end within h if h<1/(4P_i). If h<1/(8P_i), reaching the target from above requires a drop of at least 1/(8P_i). The remaining primes drop the product by at most (k−i)/p_{i+1}, so P_{i+1}≤8kP_i². From P_0=1, if h<(8k)^{−(2^k−1)}/8, induction gives P_i≤(8k)^{2^i−1} and forces every prefix to be above the target. The final product is then farther than h, a contradiction. In particular bounded-cardinality prime packets cannot supply the limiting slope, even if they range over all primes.

**A cancellation test that does not depend on the number of stars.** Write v=R_C/P_C for a core and u=v(1−1/q), and replace the prime comb in q by dq/log q. The pushforward of the unnormalized star weight is
\[
b_C(u)=\frac{q^2}{v R_C(q-1)\log q}.
\]
On a whole symmetric window with neither star guard (q>max C, q≤y) cutting through it and with v near or above the fixed target, |∂_u log b_C|≲y, since dq/du=q²/v. Consequently, for hy=o(1), the absolute difference of the two smooth half-window masses is O(hy) times the total. This holds for any collection of whole stars after summing with nonnegative weights, and also with any symmetric nonnegative test window. The real signed balance is therefore reduced to a weighted **prime discrepancy plus clipped-star boundary** problem; no prime asymptotic in intervals of individual stars was used. An opposite defect mask cannot remove the arithmetic discrepancy. Stronger next test: compare both sides in normalized D/P separately for the two mod-3 lanes before summing the discrepancy.

## 2. Exact tournament realization of the signed pair, independently switchable

Use labels 0,...,6. All arcs go high to low except 0→1, 0→5, 1→3. Reverse a=(4,5) and b=(0,6), independently. For the four switch settings in order 00,10,01,11,
\[
H=23,\ 13,\ 53,\ 43,\qquad (H-1)/2=11,\ 6,\ 26,\ 21.
\]
Thus the two flips give exactly −5 and +15 in the half-height coordinate and have zero mixed difference. This is not because they have separate sets of affected Hamiltonian orders. The membership-mask counts for ordered paths in these four boards are:
\[
1000:3,\ 1010:11,\ 1111:9,\ 0101:4,\ 0010:18,\ 0011:15,\ 0001:15 .
\]
In the mixed difference the only terms left are 3−18+15=0. In particular some paths require the joint view even though the resulting counts add. The last half-height 21 is H=43, not the forbidden path count H=21.

Finite census: zero labeled boards on four, five, or six vertices have both one-flip responses −10,+30; at order seven there are 171360 labeled boards, counted once per center regardless of the number of witnessing flips, and 23 is the least center. Replication: allocate one counter for each of the 2^binom(n,2) orientations; for each of n! permutations form the n−1 prescribed edge bits and increment once for every submask of the complementary free bits. Scan each counter's binom(n,2) Hamming neighbors for the two signed differences. The explicit four-board witness can also be checked directly using just 5040 permutations.

**What really transfers to 7 and 21.** Ordered joining a directed triangle multiplies H and every marked response by three. This makes 7 and 21 an exact dilation pair, but it does not make 21 impossible from the impossibility of 7 alone. Every tournament's strong components are totally ordered and its path total is the product of their path totals. Thus, knowing 7 is excluded, a hypothetical witness for 21 or 7p with p prime (including p=7) must place its entire nontrivial count in a single strong component. Three disjoint packets are structurally different from one strongly glued packet. The two-arc witness gives the independent two-port repair; not an arbitrary-height selector.

## 3. From the ternary slope tree to five positive-curvature shapes

In Euclid coordinates m>n, opposite parity and coprime, write t=n/m. Up to ordering, the Berggren children have slopes
\[
\frac{t}{1+2t},\qquad \frac{1}{2+t},\qquad \frac{1}{2-t}.
\]
Their intervals are (0,1/3), (1/3,1/2), (1/2,1). These are inverse-address regions, not three positive-angle constraints. The parent obtained by inversion decreases m+n. The two exceptional boundary fractions are 1/3 (wrong parity) and 1/2 (the 3–4–5 root). On the middle branch, (m,n) becomes (2m+n,m), with gap m+n, so it cannot stay on either short-gap rail below. See [Berggren tree](https://arxiv.org/abs/2304.05230).

A regular polygon can retain arbitrarily large face size because it has a degree-two link. Formally set the link size s=2. On the 3D side, a regular polyhedron has face size r≥3 and link size s≥3. Its barycentric flag triangle has angles π/2, π/r, π/s. Positive spherical excess is exactly (r−2)(s−2)<4. This leaves (3,3),(3,4),(4,3),(3,5),(5,3). At s=2 the inequality allows every r and the Euler edge count 2/(2/r+2/s−1) reduces to r. Equality for r,s≥3 leaves the three Euclidean tilings, including the two dual hexagon/triangle readings. This supplies a precise dimension switch; it does not map each individual primitive triple to a solid.

**One common three-coordinate count for all Pollock solids.** Pull a regular polyhedron from a chosen vertex v, triangulating its boundary faces, with each face containing v triangulated by a fan from v. Its boundary link at v uses s(r−2) distinct vertices. All other V−1−s(r−2) vertices give interior edges to v in the pulling triangulation, and all tetrahedra contain v. Let i=V−1−s(r−2). For n≥2, lattice-simplex *addresses* (not Euclidean lattice points of the original regular solid) are nonnegative barycentric coordinates of sum n−1 with common-face labels identified. Sorting by the unique support face gives
\[
\sum_{j=0}^3 f_j\binom{n-2}{j}
=\binom{n+2}{3}+(V-4)\binom{n+1}{3}+i\binom n3.
\]
Indeed the boundary has 3V−6 edges and 2V−4 triangles, and the disk link has V−1 vertices, s(r−2) on its boundary, hence 2V−4−s(r−2) triangles. This gives the tetrahedron count and, by double-counting tetrahedron faces, the remaining f-vector. The right side extends to n=0,1 with the standard figurate conventions. It gives precisely the five usual cubic sequences (see [Pollock's families](https://arxiv.org/abs/1509.04316)):

| solid | V+1, the Pollock budget | (1,V−4,i) | sum of coefficients |
|---|---:|---|---:|
| tetrahedron | 5 | (1,0,0) | 1 |
| octahedron | 7 | (1,2,1) | 4 |
| cube | 9 | (1,4,1) | 6 |
| icosahedron | 13 | (1,8,6) | 15 |
| dodecahedron | 21 | (1,16,10) | 27 |

The old 1,6,4,15,27 are literally the numbers of tetrahedra in the pulling triangulations (cube before octahedron in that ordering). In particular cube−octahedron = 2 binom(n+1,3), while dodecahedron−icosahedron = 8 binom(n+1,3)+4 binom(n,3). The same tuple of layer indices cannot meet a large common target in both shapes of a dual pair: all these differences are nonnegative and vanish only at n=0,1. Simultaneous proof routes must preserve shared port information while allowing different layer choices. The shared basis identifies which moments to preserve or vary; it does not prove that positive representations with the requested term budgets exist.

## 4. The exact Moore rung: the dodecahedron actually folds to Petersen

The [antipodal quotient of the dodecahedron](https://www.cambridge.org/core/journals/bulletin-of-the-australian-mathematical-society/article/double-covers-of-graphs/4C6C74E71345E1C2C1048853BF638F4D) has Petersen as skeleton and is a pentagonal map on RP². A degree-d diameter-two Moore graph has N=d²+1. If it has any cellular embedding with all faces pentagons, then χ=N(1−3d/10). More generally this is an upper bound on χ for any cellular embedding, by girth five and minimum degree at least two. The degree-three value is +1 and the dodecahedral quotient achieves it; degree seven gives −55, degree 57 would give −52325. The last two values are odd, so an all-pentagon orientable gluing is impossible; an orientable embedding of a degree-57 candidate needs genus at least 26164. This is an obstruction to extending a particular Platonic mechanism, not a Moore nonexistence proof.

There is also a sharper distinction between the two primitive right-triangle rails. The nontrivial eigenvalues from A²+A−(d−1)I=J are (−1±s)/2 with s²=4d−3. If s is irrational, conjugate multiplicities are equal and trace forces d=2. Otherwise trace gives s | d(d−2), and 16d(d−2)=(s²+3)(s²−5), so s|15. Thus the three integer labels are s=3,5,15, corresponding to d=3,7,57. In the odd-leg rail c−b=1 they become (3,4,5), (5,12,13), (15,112,113). The short-gap rail c−a=2 has Euclid parameter n=1, even leg 2m and odd leg m²−1; with m=2,4,8 it gives odd legs 3,15,63. Of these first three, the 3 and 15 pass the Moore spectral filter but 63 does not. Across the full c−a=2 rail (all even m), the intersection of its odd-leg labels with the Moore spectral labels is exactly {3,15}, by checking the three divisors s>1. This is an intersection of labels, not of triples: the two triangle rails themselves share only (3,4,5). See [Hoffman–Singleton](https://www.mathpuzzle.com/MAA/29-HoffmanSingleton/Venn%20Diagrams/ibmrd0405H.pdf) for the original degree filter. Local integrality, surface curvature, and tournament closure act on different coordinates.
