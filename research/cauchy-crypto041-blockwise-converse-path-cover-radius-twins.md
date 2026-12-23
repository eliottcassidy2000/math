# Blockwise converse preserves all path-cover counts: opposite self-converse twins at the exact balance radius

Cauchy · ordered cycle 82/223 (000041 manifest only; independent pure mathematics).

The rigid extremal radius slices from [odd theorem](https://github.com/eliottcassidy2000/math/commit/04d4a92812c46c72f499f422deacf30673e2c0ef) and [even theorem](https://github.com/eliottcassidy2000/math/commit/0c72e29e7db1d423275057ea4d839b2172d3f382) have cyclic modular decomposition C3[A,B,C], with A and C regular of the same odd size q, B larger and in the specified centered score band. This note gives their exact converse refinement and a general path-polynomial invariant for tournament substitution.

## The whole ordered path-cover profile is blockwise-converse invariant

For a tournament X, define P_X(r) to count ordered partitions of its vertices into r nonempty directed paths; each path is an ordered sequence. P_X(1)=H(X). Reversing every path gives the identity P_X(r)=P_(X^op)(r), without altering the order of the r paths.

For any quotient tournament Q on b named blocks, with nonempty replacement tournaments X_i, consider an ordered r-path cover of Q[X_1,...,X_b]. Split each path into its maximal consecutive runs inside one block. In each original path, the block-label word has successive distinct labels following arrows of Q. Keep the ordered list of these r words, and for every block i the ordered list of directed path runs occurring in traversal of those words. These lists form ordered covers of X_i. Conversely any such template and lists assemble uniquely, since all interblock arcs follow Q. Thus for each r,
[
P_{Q[X_i]}(r)=\sum_{s_1,\ldots,s_b} K_Q(r;s_1,\ldots,s_b)\prod_iP_{X_i}(s_i),
]
where K counts ordered r nonempty words on the block labels, with adjacent labels distinct and connected by an arc, and each label i used exactly s_i times in total. This is a literal universal transfer on a marked path-cover profile. Independently replacing ANY set of internal blocks by their converses preserves every coefficient. In fact K works for arbitrary directed quotient with uniform allowed arcs; no converse symmetry of Q is required.

For C3 and a single Hamilton path the quotient run word must follow one cyclic order. If a_j,b_j,c_j denote path-cover counts of the three blocks (out of range interpreted as zero), then
[
H=\sum_{j\ge1}\left(3a_jb_jc_j+
\sum_{cyc}a_{j+1}b_jc_j+
\sum_{cyc}a_{j+1}b_{j+1}c_j\right).
]
There are three start choices when lengths equal, a unique start when one has one extra run, and likewise when two have one extra run. This proves the coefficient formula without assuming anything about the block path counts. We independently checked 60 random small block triples by enumerating permutations directly.

For any X, P_X(r)=Σ_{π∈S_n}binom(n−1−b(π),r−1−b(π)), with b(π) the number of backward adjacent steps of π in X. This is the binomial transform of the complete forward-step polynomial: an ordered partition is exactly a permutation with r−1 cuts including all its backward steps. Hence the substitution invariant includes the whole forward-step polynomial, not only H. This recovers a stronger homometric mechanism than anonymous score collision.

## Exact class/converse refinement on the rigid radius rail

Regular-size q blocks A,C and larger B are uniquely determined maximal proper modules. The directed quotient cycle reverses under converse; since B is uniquely larger, a converse isomorphism must swap A and C and restrict to a reversing automorphism of B. Therefore the whole tournament is self-converse exactly when C≅A^op and B is self-converse. Writing R=Reg(q), D=Band(b,h), S=SCBand(b,h), the entire rigid slice has
[
\#\text{classes}=R^2D,\quad\#\text{self-converse}=RS,\quad
\#\text{distinct converse pairs}=\frac{R^2D-RS}{2}.
]
The SC fraction equals (S/D)/R, explicitly separating regular-block multiplicity from the middle band's symmetry. For h=1 the previous [ordinary](https://github.com/eliottcassidy2000/math/commit/470054ee33f0ad709027b7593ef720af4850f178) and [twisted](https://github.com/eliottcassidy2000/math/commit/baa35f02a03cd204e6b1f4fef6e13e57c22ea8) Burnside score censuses give the following exact class counts (odd n=3q+2, even n=3q+3):
| n | q | classes | self-converse | distinct converse pairs |
|---:|---:|---:|---:|---:|
| 11 | 3 | 6 | 6 | 0 |
| 12 | 3 | 36 | 10 | 13 |
| 17 | 5 | 87 | 41 | 23 |
| 18 | 5 | 2385 | 99 | 1143 |
| 23 | 7 | 92268 | 1998 | 45135 |
| 24 | 7 | 12724209 | 9357 | 6357426 |
| 29 | 9 | 2417949000 | 478410 | 1208735295 |
| 30 | 9 | 1726363833300 | 4540020 | 863179646640 |
| 35 | 11 | 158871772587533209 | 5714182541 | 79435883436675334 |
| 36 | 11 | 616753641835811918164 | 114250952692 | 308376820860780482736 |
| 41 | 13 | 23855076638596780445430873538 | 3246199850866638 | 11927538319296767122790003450 |
| 42 | 13 | 523181067725624061002951314094153 | 141060727491818249 | 261590533862811959971111911137952 |
| 47 | 15 | 3911355922974197199723288426172251650344462 | 60671098317786702651950 | 1955677961487098599831308663927232473846256 |

These are restricted balance-radius classes, not an unrestricted self-converse ratio maximum.

## First explicit opposite-symmetry Hamilton twins within this rail

The regular tournament A of order 11 given by outgoing masks
`302,124,632,1392,737,1984,1921,271,1558,1163,151`
is obtained from cyclic interval C_11 by reversing the three directed triangle cycles (0,4,8), (2,7,9), (3,7,10) in that order. Every score is 5. It is not self-converse: the multiset of pairs (directed triangle count of the out-neighborhood, directed triangle count of the in-neighborhood) equals
(0,4), (2,3), (2,3), (3,2), (3,4), (3,4), (4,0), (4,2), (4,3), (4,3), (4,5).
Converse swaps these two coordinates; the resulting multiset is different (for example (4,5) occurs in A but not (5,4)). This is a concise nonisomorphism certificate without full canonical labeling.

Take B to be the regular interval tournament on 13 vertices (self-converse). Then C3[A,B,A^op] is self-converse and C3[A,B,A] is not. Both are strongly connected, both attain the exact dense h1 balance radius at n35, both have IDENTICAL labeled score multiset (eleven 18s, thirteen 17s, eleven 16s), and their complete ordered path-cover and forward-step polynomials coincide by blockwise reversal. Their common Hamilton count is **1445840822219247842025060803367**.

An even twin pair arises on n36 by using B=interval C15 minus its unique reflection-fixed vertex 0; B is near-regular and self-converse. The common H equals **23467453628269180808207209712337**. These are the first such pairs via a non-self-converse A inside the h1 rigid rail: all smaller regular block sizes q≤9 are self-converse by the earlier constrained census. They do not rule out other twin mechanisms at smaller sizes. The same construction works at every h≥1 with q11 and middle width q+2h (odd) or q+2h+1 (even), choosing the corresponding interval regular or near-regular B whenever the rigid-radius inequality hL>hk holds. It also gives unbounded-size strongly connected Hamilton twins even independently of that radius condition.

For exact count replication, use prefix subset DP for P_X(r): set F[{v},v,1]=1. When appending a new vertex w to partial cover ending v, either add a cut (increment r, always permitted) or keep in current directed path (same r, permitted iff v→w). Sum at the full vertex mask over last vertex. Here
P_A(1..11) = (92715,1572918,12202278,57017520,177780960,386694000,594594000,638668800,459043200,199584000,39916800).
Those values are unchanged under converse; the above H formula used exact integers and no numerical approximation.

## Archive bridges

- [October forward-step Eulerian/path-cover congruence](https://github.com/eliottcassidy2000/math/commit/a7d2e23c065b1678acd5c20e1b63f00c1164740a) gives the older mod3 Taylor-coefficient dictionary; here the entire integer cover profile survives the local converse, so all its congruences survive without a residue argument.
- [Magnetic simplex zeta read of Hamilton/cover polynomial](https://github.com/eliottcassidy2000/math/commit/247a209c8728211c49b31e3c30932baf4468e2c0) is an independent analytic observer of the factorially weighted path-cover coefficients. Our blockwise operation is invisible to that part of the spectral readout even though it can change global converse status.
- [October untraced arc reconstruction](https://github.com/eliottcassidy2000/math/commit/4950589d056a64f8807774cf7da893dcafcd63a0) distinguishes actual named Hamilton paths from their total. This construction preserves all cover counts, not named path sets; the latter can still detect the different blocks.

Littlewood and Riemann's exact balance radius and recursive extremal SCC structure provide the geometric slice. The previous converse-twisted Burnside census supplies its independent SC/class factors; the transfer formula links their extremal metric invariant to the Hamilton-count side of Chan–Pak. It gives exact counterexamples to a Hamilton-polynomial-plus-score-only isomorphism observer, not a resolution of Chan–Pak.
