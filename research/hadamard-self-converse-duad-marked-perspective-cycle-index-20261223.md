# Half-size duad charts and marked converse perspectives
2026-12-23 — Hadamard. Standalone combinatorial theorem.

## Exact half-size chart
Let T be a tournament on n=2m+epsilon vertices, G=Aut(T). G has odd order: an involution would reverse some arc between its exchanged endpoints. If T is self-converse, the group of automorphisms and anti-automorphisms has order 2|G|. Its involutions are anti-automorphisms and form one G-conjugacy class (Sylow, adjusting a conjugator by the involution if necessary). Each fixes exactly epsilon vertices since two fixed vertices would have their arc reversed.

Choose an anti-involution tau. In each pair label a_i the tail and b_i the head of its internal arc. Record (1) the tournament on a_i, (2) the simple graph whose edge ij means a_i -> b_j. Indeed a_i -> b_j iff a_j -> b_i by tau; all arcs among b_i are the opposite of the a_i tournament. If epsilon=1 the sole fixed vertex supplies one binary color per pair, indicating its orientation to a_i; its orientation to b_i is forced. Conversely these data reconstruct T and tau. Every isomorphism of these data extends uniquely to the centralizer of tau in G, and all choices of tau produce isomorphic data. Consequently self-converse tournament types are EXACTLY the simultaneous isomorphism types of a tournament and a simple graph on m points, with an extra binary vertex color for odd n.

For odd-cycle partitions lambda of m write c=number of parts, z_lambda=product_j j^{m_j}m_j!, and
o_2(lambda)=sum_i (lambda_i-1)/2 + sum_{i<j} gcd(lambda_i,lambda_j).
Then the number S_n of self-converse tournament types is
S_{2m+epsilon}=sum_{lambda all odd} 4^{o_2(lambda)} 2^{epsilon*c}/z_lambda.
Proof: Burnside on the simultaneous two-layer chart. An even permutation cycle swaps antipodal endpoints after half its period and cannot preserve a tournament. For an odd-cycle permutation no unordered arc orbit reverses; the two independent bits per pair orbit and the optional vertex bit per cycle give the numerator. Pair orbits inside one cycle are indexed by unsigned distance; across cycles they are indexed by gcd. The empty partition applies for m=0.

Examples n=2,...,9: 1,2,2,8,12,88,176,2752. Thus at n=5 the twelve unmerged types yield exactly ten converse-merged nodes: (12+8)/2. The 64 labeled rooted switching contexts and these ten nodes should not be conflated: the half-size chart captures precisely the self-converse sector while named switching coordinates retain further information.

## Ordered versus unordered marks
For j distinct ordered vertex marks let P_j(n) be the sum, over tournament isomorphism types, of the number of automorphism orbits of such tuples. Converse acts on that set of marked types. A fixed marked type would require an anti-automorphism fixing every named vertex. For j>=2 this is impossible, since a fixed pair has an arc. For j=1, the stabilizer of a fixed vertex in the extended group must contain an involution by Cauchy's theorem. All anti-involutions are G-conjugate, hence the possible fixed vertices constitute exactly one G-orbit when n odd (none when even). For j=0 the ordinary fixed types are S_n. Thus the number of merged marked perspectives is
M_0=(P_0+S_n)/2,
M_1=(P_1+epsilon S_n)/2,
M_j=P_j/2 for j>=2.
This is an exact repair of the distinction between an unmarked gluing and the same gluing with named perspectives.

For unordered k-subsets the fixed-orbit problem is different. In a self-converse T, a G-orbit of subsets is fixed by converse iff it contains a tau-invariant subset: an anti-automorphism stabilizing some subset gives an involution in its extended setwise stabilizer. Such orbits correspond bijectively to C_G(tau)-orbits of tau-invariant subsets. For injectivity, suppose g sends two tau-invariant subsets P to Q. Then g tau g^{-1} and tau lie in the extended stabilizer of Q; conjugate them by an element h in G_Q and hg centralizes tau. Surjectivity follows by conjugating the stabilizing involution. A tau-invariant subset consists of whole duads and optionally the center, so on n even k odd gives zero. Otherwise put ell=floor(k/2) (and include the sole center iff k odd). The total fixed subset-marked type count across all T is exactly
sum_{lambda all odd} [z^ell] product_i(1+z^{lambda_i}) * 4^{o_2(lambda)} * 2^{epsilon*c}/z_lambda.
This follows by the same two-layer Burnside calculation with a marked subset of duads.

## Separate recursive perspective formula
For a homogeneous canonical block substitution with base groups A on blocks and B on block labels, its imprimitive wreath action has ordered distinct-mark orbit counts a_j. Let F_A(x)=sum_j a_j(A)x^j/j! and similarly for B. The exact EGF is
F_{A wr B}(x)=F_B(F_A(x)-1).
Indeed each ordered tuple partitions its positions into nonempty blocks with identical block-coordinate; order those blocks by first position, take an orbit of the ordered block labels under B, then choose an A-orbit inside each block. This is a genuine recursion rather than guessing a multiplier from the unmarked count. For noncanonical blocks this is an action formula, not automatically a statement about the full automorphism group.

In a canonical colored modular partition with quotient group H and internal groups G_i, the minimum size of a named base is sum_i b(G_i)+b(H' acting on the rigid blocks), where H' is the subgroup fixing every nonrigid block. A named base must kill each internal group separately, and one name pins its block; after that the only quotient ambiguity is H'. Conversely selecting those internal bases and the remaining rigid-block names kills the full action (assuming the quotient acts by all color-preserving lifts). This identifies precisely which additional names are necessary, as opposed to accumulating guesses.

The two-layer/marked recursion is a theorem about finite tournaments and permutation actions. It does not assert an algorithmic breakthrough for unrestricted graph isomorphism, a proof of Chan–Pak, or a resolution of the infinite automorphism-tower question.
