# Tournament switching and converse: exact cycle tests and the first chiral pair

The [marked gauge register](https://github.com/eliottcassidy2000/math/commit/08bd262d31320a09a4f879b3b90edd65cb3cef7a) retains ordered chord labels relative to a fixed carrier. For an actual tournament, relabeling also moves the reference directions. Treating the arcs as an antisymmetric sign matrix makes that correction explicit. Across all sizes, a permutation has a short cycle-type test for inducing **converse up to switching**. The first size with any classes paired nontrivially by converse is eight: 59 of its 79 switching-isomorphism classes are fixed, and the other 20 form ten pairs.

## The unrooted invariant and its converse

Write \(A_{ij}=-A_{ji}\in\{\pm1\}\), and switch by \(A_{ij}\mapsto x_i x_j A_{ij}\), \(x_i\in\{\pm1\}\). The intrinsic alternating triple sign \(A_{ij}A_{jk}A_{ki}\) forgets switching but not the ordered triangle: fix a root \(r\), and switch uniquely up to the global sign so all arcs leave \(r\). In that chart the triangle on \((r,i,j)\) recovers \(-A_{ij}\). Global converse negates every triple. Thus switching-isomorphism is isomorphism of this alternating triple object, and converse is sign reversal in that object, not a fixed complement of chord positions under arbitrary label permutations.

## Cycle tests

Let \(\lambda=(a_1,\ldots,a_c)\) be the cycle type of \(\pi\). Let \(s_i\in\mathbb F_2\) be the sum of the switch bits on cycle \(i\). Put \(E(\lambda)=\sum_i\lfloor a_i/2\rfloor+\sum_{i<j}\gcd(a_i,a_j)\), the number of orbits of unordered pairs. Study fixed points of a permutation followed by the switch and, when \(\epsilon=1\), global converse. For each fixed switch, every unordered-pair orbit has one free sign provided the following closing equations hold; an inconsistent orbit yields zero tournaments.

- **Different cycles:** for lengths \(a,b\) and \(g=\gcd(a,b)\), closure requires \((b/g)s_a+(a/g)s_b+\epsilon\,\operatorname{lcm}(a,b)=0\bmod2\). The endpoints do not exchange.
- **Same cycle, nonantipodal:** a distance \(d<a/2\) has orbit length \(a\) and does not exchange the endpoints; the switch bits cancel twice. Closure requires \(\epsilon a=0\bmod2\).
- **Same cycle, antipodal:** for even \(a\) the orbit length is \(a/2\), the endpoints exchange, and closure requires \(s_a+\epsilon a/2=1\bmod2\).

For \(\epsilon=0\), the admissible permutations are exactly the **level** types (all \(v_2(a_i)\) equal). If they are all odd, all \(s_i\) must agree and there are two choices; if even, all \(s_i=1\). This recovers the ordinary switching-class criterion of [Babai and Cameron, §7](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v7i1r38/pdf#page=19).

For \(\epsilon=1\), the criterion is different:
1. Every odd cycle is a singleton. Every even cycle of length \(a\) forces \(s_a=1+a/2\bmod2\).
2. All even lengths have the same \(v_2\). Mixed even valuations would force the higher-valuation cycle's \(s\) to be zero, whereas it is one.
3. There are at most two singleton cycles: pair equations between them require their bits to be pairwise opposite. If at least one singleton occurs, all even cycles must have \(v_2(a)=1\), since every even cycle's bit must then be zero.

These conditions suffice, as they solve all the closure equations. Without singletons the even cycle bits are uniquely set. With one or two singleton cycles there are two ways to choose their bits (opposite in the two-singleton case). Each fixed vector of cycle bits has \(2^{n-c}\) physical switch assignments.

## Enumeration

Let \(z_\lambda=\prod_{r}r^{m_r}m_r!\) for the multiplicities \(m_r\) of cycle lengths. Let \(\Lambda_0\) be the level partitions, and \(\Lambda_1\) be the converse types just classified. The total number of switching-isomorphism classes and the number fixed by converse are respectively
\[
 N_n=\sum_{\lambda\in\Lambda_0}
     \frac{2^{E(\lambda)-c+\mathbf1_{\lambda\text{ all odd}}}}{z_\lambda},\qquad
 S_n=\sum_{\lambda\in\Lambda_1}
     \frac{2^{E(\lambda)-c+\mathbf1_{\lambda\text{ has a singleton}}}}{z_\lambda}.
\]
In both series the fixed-orientation factor is \(2^{E(\lambda)}\) for each consistent physical switch. Ordinary Burnside gives the first formula. For the second, converse commutes with switches and permutations; the trace on their invariant functions equals the average fixed-point count of the converse coset. Equivalently apply Burnside to the group with converse adjoined and subtract the ordinary-pair contribution. Using all \(2^n\) switches is legitimate even though the global switch acts trivially.

| \(n\) | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| \(N_n\) | 1 | 1 | 1 | 2 | 2 | 6 | 12 | 79 | 792 | 19576 |
| \(S_n\) | 1 | 1 | 1 | 2 | 2 | 6 | 12 | 59 | 176 | 1656 |

The cycle computation can be replayed by iterating integer partitions, adding \(n!/z_\lambda\) times the displayed numerator, then dividing by \(n!\). Independently checked through \(n=8\) by enumerating the \(2^{\binom{n-1}{2}}\) root-normalized orientations and taking orbits under adjacent transpositions followed by root normalization; converse complements the entire nonroot mask in this fixed chart. An explicit pair at \(n=8\), with names \(0,\ldots,7\): start from all smaller-to-larger arcs. Reverse exactly \((2,4),(1,6)\) in one tournament, and exactly \((2,3),(2,5),(1,6)\) in the other. In the root-normalized mask order with \(j=2,\ldots,7\) outer, \(i=1,\ldots,j-1\) inner, the two minimal orbit representatives are 1040 and 1156. To replay that certificate, encode \(b_{ij}=0\) for smaller-to-larger, \(b_{ji}=1+b_{ij}\), \(b_{0i}=0\). Each adjacent transposition \(\pi\) on the names sends each encoded slot \(i,j>0\) to \(b_{\pi i,\pi j}+b_{\pi0,\pi i}+b_{\pi0,\pi j}\) modulo two. Apply these generators and take the least mask in each orbit; the complement of 1040 has orbit minimum 1156.

## Atlas links

- [The marked root-star perspective](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) describes the normalization used by the independent replay.
- [First-42 rooted converse laws](https://github.com/eliottcassidy2000/math/blob/main/research/first-42-tournament-sizing-root-converse-burnside.md) motivate separating ordinary and converse permutations; the switch-phase variables here change their cycle tests.
- [Tree gauge versus chord](https://github.com/eliottcassidy2000/math/commit/a3ba4157de335e72878977d99f8900081465bbe6) is the marked connection analogy: here the endpoint exchange supplies a sign that would be absent for unoriented edge labels.

This distinguishes bare tournament switching classes from marked edge-gauge classes. It does not assert a link to prime adjacency.
