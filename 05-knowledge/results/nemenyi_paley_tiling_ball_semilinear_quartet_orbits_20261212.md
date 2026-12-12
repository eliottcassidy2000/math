# The Paley tiling ball: local label recovery and elliptic square orbits

The [March fixed-spine tiling cube](https://github.com/eliottcassidy2000/math/blob/11c1e532aa08a2af2b402c5028c65aff14a66364/07-reflections/the-tiling-hypercube.md) counts labeled squares. Forgetting labels is not generally a group quotient of that cube: a relabeling need not preserve the chosen Hamilton path. Nevertheless, near a Paley tournament the collision relation can be described exactly, and every local orbit has a representative in every fixed-spine cube through the center. Combining this with the [quartet trace and 4-torsion deck](https://github.com/eliottcassidy2000/math/blob/427f50701f988f47d1c1cb60c6fcd32a8ec83c9c/05-knowledge/results/euler_paley_quartet_trace_mod8_joint_deck_20261212.md) gives arithmetic strata of the resulting square endpoints. This is distinct from the fixed-spine walk's [two-step covariance defect](https://github.com/eliottcassidy2000/math/blob/1ed8e79084d7f7cad7bb65bae0838924e7d0fb04/05-knowledge/results/ramanujan_tiling_quotient_two_step_memory_rank_20261212.md).

## 1. A real matrix certificate for local label recovery

On a common vertex set of size n, two distinct doubly regular tournaments differ on at least (n+3)/2 unordered pairs. Use their real skew sign matrices A and B, both with diagonal zero and Gram matrix nI−J. Let k be their number of differing edges and S the set of s affected vertices. Every affected vertex changes equally many incoming and outgoing edges since both tournaments are regular.

For i in S, put d=(A_i−B_i)/2, a column vector. Its r_i nonzero entries are signs, it has sum zero, and for j outside S one has A_j d=0: the unchanged row A_j=B_j has the same inner product with both old and new row i. Thus Ad is supported in S. Its squared norm is n r_i, using A^t A=nI−J. Each of the r_i positions in supp(d) has |(Ad)_j|≤r_i−1 because the diagonal is zero; elsewhere the bound is r_i. Consequently
\[
n r_i\le (s-r_i)r_i^2+r_i(r_i-1)^2,\qquad n\le s r_i-2r_i+1.
\]
Choose i with minimum affected degree. Then s r_i≤2k by the degree sum and r_i≥2 by balance, giving 2k≥n+3. This does not assert the bound is sharp. It measures changed **arcs**, not the number of changed triangle records.

Let T be a doubly regular tournament, and let T^F reverse the edges in a set F. If a permutation sends T^F to T^G, then d(T,πT)≤|F|+|G| by the Hamming triangle inequality. When that sum is less than (n+3)/2, the separation certificate gives πT=T, and hence πF=G. The converse holds without restriction. In particular throughout the ball of radius floor((n+1)/4), the unlabeled collision relation is precisely the edge-subset action of Aut(T); different weights never collide. This is a statement about the classes represented, not an identification of all shorter paths in the global quotient.

## 2. Fixed-spine completeness and square count

Let q=p^f≡3 mod 4, q≥7, and M=q(q−1)/2. The full automorphism group of the Paley tournament is the group x↦a x^(p^j)+b with a a nonzero square and 0≤j<f, by [McConnel's finite-field theorem](https://doi.org/10.4064/aa-8-2-127-151) (also stated in [Lenstra's paper](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1990a/art.pdf)). Its affine subgroup acts regularly on edges: uniquely send a directed edge to a chosen directed edge by the appropriate square slope and translation. For a fixed Hamilton path and any k-edge flip set, at most k(q−1) affine elements send some flipped edge onto the path, by the union bound. Therefore for k<q/2, every orbit meets the allowed coordinates of **every** fixed spine through T. In the certified ball, the full unlabeled class count at each distance is exactly the edge-subset orbit count.

In particular, an incident rooted square means a two-coordinate face through T, and its type is the unlabeled class of its opposite corner. The two single-flip corners have the same class, the opposite class lies in another shell, and the count below is not the number of simple 4-cycles of the quotient graph.

For f=1 the number of rooted square types is (M−1)/2. More generally, for j=1,…,f−1 write g_j=gcd(f,j), q_j=p^(g_j), and N_j=q(q−1)/(q_j(q_j−1)). The exact count is
\[
\frac{1}{fM}\left[\binom M2+\sum_{j=1}^{f-1}N_j\binom{\binom{q_j}{2}}2\right].
\]
Indeed the group has odd order, so a fixed pair of edges consists of two individually fixed edges, and each such edge has two fixed endpoints. The nonidentity affine elements have at most one fixed vertex. For a nontrivial Frobenius part sigma, the kernel of x↦x−a sigma(x) has size q_j if Norm(a)=1 and otherwise size one. This follows from the cyclic multiplicative group: the equation x/sigma(x)=a for x≠0 has image exactly the norm-one group and fibers of size q_j−1. All (q−1)/(q_j−1) slopes in that group are squares because this is an odd number. There are q/q_j translations making the fixed-point equation solvable, giving exactly N_j maps with q_j fixed vertices. Burnside now gives the formula. For q=27 it gives **59** types; direct enumeration of 61,425 edge pairs yields one orbit of size 351 and 58 of size 1053.

For primes p, the same orbit argument gives the exact generating polynomial, truncated to the certified radius, with nontrivial cycle types grouped by affine order:
\[
\frac{(1+z)^M+(p-1)(1+z^p)^{M/p}
+p\sum_{d\mid (p-1)/2,\ d>1}\varphi(d)(1+z^d)^{M/d}}{M}.
\]
A nonidentity translation has order p; for each slope of order d>1 all p affine maps have order d after translating their fixed vertex to zero. Regularity of the edge action makes every edge cycle of a given element the same length.

## 3. The elliptic strata of the opposite corners

For disjoint two-edge flips, let C_q(A,c) be the number of unordered quartets of trace A for y²=∏(x−u) and with c cyclic triangles in the original Paley tournament. These data are intrinsic for the opposite corner *relative to the fixed Paley center*: any isomorphism between two such versions is already a Paley automorphism by Section 1. For f=1 the exact number of rooted square types with (A,c) is
\[
3 C_q(A,c)/M.
\]
The factor three is the number of matchings of the quartet. In particular Euler's deck may be used directly to give these metagraph class counts from Legendre traces, without locating individual poles. Summing the trace out, for prime p the c=1 count is (p−3)(p+1)/16 and the c=2 count is 3/2 times that. Indeed the c=1 proportion is (p+1)/(4(p−2)) by the quartet law, while the expected number of cyclic triangles in a quartet is four times this proportion by the doubly regular triangle count. The total disjoint count is (p−2)(p−3)/4. At p=11 there are 27 square types overall, 18 disjoint. The disjoint types in bins (A,c)=(−4,0),(0,1),(−4,2),(4,2) have counts 3, 6, 6, 3.

There is a subfield correction for f>1. Write P_h(B) for the extension trace from field size q_j (P_0=2, P_1=B, P_{i+1}=BP_i−q_jP_{i−1}), with h=f/g_j. The exact number of disjoint types in (A,c) is
\[
\frac{3}{fM}\left[C_q(A,c)+
\sum_{j=1}^{f-1}N_j
\sum_{B:\ P_{f/g_j}(B)=A} C_{q_j}(B,c)\right].
\]
A fixed set with q_j points is an affine subfield line x_0+u F_{q_j}. Restriction of the quadratic character is the subfield character since h is odd. The scale u can reverse the whole subtournament but preserves c, and quartic scaling multiplies the polynomial by u^4, a square, preserving the trace over F_q. This proves the stated transfer of marked quartets under Burnside. The [odd-extension trace injectivity](https://app.slack.com/archives/C0CR5PHT4LR/p1797085928951539) from the same discussion means at most one subfield trace contributes for each j and A. The formula is a finite arithmetic dictionary; it supplies neither global gluing nor an absolute shtuka.

## Literal checks

Over prime fields 7, 11, 19, 23, 31, 43, 47, 59, a direct enumeration of all 801,462 quartets computed A=−1−∑_x χ(∏(x−u)) and c by the four directed triple tests. In each bin 3C_q(A,c) was a multiple of M, the mod-8 one-triangle test held, and the summed class counts matched the formulas. At 27, using F_3[t]/(t³−t−1), loop through all square slopes, translations and three Frobenius powers and act on the 61,425 two-element edge sets. The identity fixes all 351 individual edges, 234 group elements fix 3 edges each, and the other 818 fix none. These direct checks are secondary to the norm and Burnside proofs.
