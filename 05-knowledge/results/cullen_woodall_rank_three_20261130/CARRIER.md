# A single edge flip on three square-sum anchors

**PROVED.** For every positive squarefree congruent number \(d\), a translate of the three abscissae \(-d,0,d\) is one shore of an **induced** \(K_{3,\aleph_0}\) in the positive rational square-sum graph. Every finite portion has an induced realization on positive integers after common square dilation. These abscissae occur on a single rational orbit of targets of the three-dimensional Keller counterexample. On the resulting square-sum labels, explicit tournament completions differing in one arc have ordinary Hamilton-path counts \(6\,2^j-1\) and \(6\,2^j+1\) for every integer \(j\ge1\).

### From a Keller orbit to an induced square-sum graph

Use the coordinates of [THM-1300, explicit Keller map](../../../01-canon/theorems/THM-1300-jacobian-counterexample-dixmier-A3-explicit.md). For every rational \(d>0\) the target \((-1/(4d^2),0,0)\) has the three preimages
\[
(0,0,-1/(4d^2)),\qquad (s d,-3s/(2d),13/(2d^2)),\quad s=\pm1 .
\]
To check exhaustiveness, the third component at \(x\ne0\) forces \(z=(2-3xy)/x^2\). Substitution gives the second component \((6+4xy)/x\), so \(xy=-3/2\). The first component then equals \(-1/(4x^2)\). At \(x=0\) the other components force \(y=0\) and the displayed value of \(z\). The equivariance with source weights \((1,-1,-2)\) transports the entire fiber for \(d=1\) to this fiber. The differential has rank three everywhere. Escape to infinity can be seen on the elementary curve \(F(s,-1/s,5/s^2)=(0,2/s,0)\) as \(s\to+\infty\). The three abscissae above are exactly the roots of the cubic for \(E_d:y^2=x^3-d^2x\). This gives a specific orbit in addition to the [general tangency-fiber identification](../cullen_woodall_keller_torsion_rank_20261130/README.md). The graph remembers distances between the abscissae up to a rational square factor. An arbitrary rational rescaling of the three-sheet scheme can change these squareclasses.

Suppose \(E_d(\mathbb Q)\) has positive rank. Choose a rational point \(P\) of infinite order and an odd prime \(\ell\) of good reduction for which \(2P\) reduces to a finite point. Only finitely many primes are excluded. Let \(m\) be the order of the reduction of \(P\), and take \(Q_k=(2+2mk)P\), \(k\ge0\). All \(Q_k\) reduce to the same finite point, so their abscissae \(x_k\) are \(\ell\)-integral. They are doubles, hence each of \(x_k-d,x_k,x_k+d\) is a rational square by elliptic 2-descent. Their real images are dense in the identity component: a positive multiple of a nontorsion point in this circle is an irrational rotation. In particular infinitely many distinct \(x_k\) exceed any specified lower bound.

Choose a positive rational \(t>d\) with \(v_\ell(t)=-1\). Use the anchor labels \(t-d,t,t+d\) and all leaf labels \(x_k-t>0\). Every cross sum is one of the three squares above. Every sum within a shore has \(\ell\)-adic valuation \(-1\), since its unique leading term is \(2t\) or \(-2t\). No cross equality is possible either, since that would give \(x_k=2t+i d\) with \(i=-1,0,1\). Distinct positive indices have distinct abscissae because \(P\) is nontorsion. This proves inducedness. Multiplying any finite list of these labels by the square of a common denominator preserves edges and nonedges and gives positive integers.

Conversely, even one rational common neighbor of a translated triple gives three rational squares in arithmetic progression with gap \(d\). If their outer roots are \(a,c\) and their middle root is \(b\), the legs \(c+a,c-a\) and hypotenuse \(2b\) give a rational right triangle of area \(d\). Thus existence of such an induced infinite rational graph is equivalent to positive rational rank of \(E_d\). For \(d=1\) there is no common neighbor. A fourth equally spaced anchor would require four distinct rational squares in arithmetic progression, which Fermat's theorem excludes for every nonzero gap. A fixed integer pair permits only finitely many common neighbors, because the fixed difference of its labels factors as a difference of two integer squares. The order of quantifiers for the finite integer realization matters. [Earlier AP triangle and subgraph extension](../ap_triangle_common_neighbors_20261019.md) · [van der Poorten, Fermat's four squares theorem](https://arxiv.org/abs/0712.3850)

For \(d=6\) one can take \(P=(12,36)\), \(\ell=5\), \(t=31/5\). Doubling gives \(x(2P)=25/4\), and this nonintegral coordinate certifies nontorsion by Nagell–Lutz. The first leaf is \(1/20\). A compact **integer** example with three leaves uses another orbit parameter, \(d=3360\), with the following two shores and cross-sum square roots. Here \(3360=210\cdot4^2\).

| Leaf | Anchor 3 | Anchor 3363 | Anchor 6723 |
|---:|---:|---:|---:|
| 1 | 2 | 58 | 82 |
| 2113 | 46 | 74 | 94 |
| 9406 | 97 | 113 | 127 |

Every within-shore sum is a nonsquare. Thus the six vertices of the next 23-to-25 flip can be read directly in one ordinary integer square-sum graph.

### Why one flip changes exactly the sign

Name the pins \(A,B,C\) in increasing order. Choose one leaf \(z\) as terminal and use a nonempty finite set of other leaves as a tournament \(X\). Orient every pin toward \(X\), every vertex of \(X\) toward \(z\), and the remaining cross contacts as \(z\to A,z\to B,C\to z\). Fill the missing pin comparisons as \(A\to B\to C\) and choose either \(A\to C\) (minus) or \(C\to A\) (plus). The square-sum graph specifies contacts and the two shores. The orientation and missing comparisons are explicit extra choices. For a transitive \(X\) choose increasing leaf order. Additional larger leaves then give literal one-vertex extensions with all old arcs intact on either sign.

Write \(h(X)\) for the ordinary Hamilton-path count and \(B(X)\) for the number of ordered covers by two directed paths, allowing an empty slot. Then
\[
 h(T_-)=6B(X)-h(X),\qquad h(T_+)=6B(X)+h(X).
\]
Indeed, a Hamilton path can leave \(X\) only into \(z\) or at the end of the path. There are therefore one or two runs in \(X\). Collapse each run to a placeholder. With one placeholder the numbers of valid orders of \(A,B,C,z,*\) are 11 and 13. With two nonadjacent placeholders, in their fixed order of appearance, both counts are 6. These finite constants are independently enumerable on at most six symbols. Each single run admits \(h(X)\) fillings. Two ordered nonempty runs admit \(B(X)-2h(X)\) fillings. The formulas follow. The single flip changes the count by precisely \(2h(X)\) for **every** nonempty \(X\).

For a transitive block on \(j\ge1\) vertices, \(h(X)=1\) and \(B(X)=2^j\), since each vertex chooses its slot and its order in the slot is forced. At \(j=0\) both orientations have count 5. At \(j=2\) the six-site path counts are 23 and 25. At \(j=6\) they are 383 and 385. In general, take \(n=3\cdot2^r\), \(j=n+r-1\), \(r\ge0\). Reversing the same pin comparison takes the Woodall number \(n2^n-1\) to the Cullen number \(n2^n+1\) at every such index. The other incidences and the induced undirected carrier survive. The earlier signed wrappers provide both sevenfold ordinary partners on this ray; their coefficients and the small base case are given in [PRIMES.md](PRIMES.md). This constructs the pair whether either value is prime or composite.

The arbitrary-block statement also strengthens the move information in the inherited [two-sided count construction](../chanpak_moonshine_prime_blocks_20261118/README.md). Adjoin four ordinal singleton vertices to \(X\): this preserves \(h(X)\) and multiplies \(B(X)\) by 16 by assigning each singleton to either slot. Our single flip now joins the two lower counts \(96B(X)\pm h(X)\); the inherited two upper readers supply seven times each on separate tournaments. Nothing in the graph-neighbor theorem selects \(X\) with a preassigned ordinary Hamilton count.

**FINITE-EXACT extension test.** Keep all comparisons in the lower construction, including the specific edge to flip, and add \(k\le3\) fixed vertices. Each new vertex compares uniformly to the variable block and can compare freely to the old fixed sites and the other new vertices. For a putative upper switch \(21\cdot2^{s+j}\pm7\), \(s\ge0\), test both signs at widths \(j=1,2\) with the same \(s\). This includes the target \(42\cdot2^j\pm7\). There are respectively 1, 32, 2,048 and 262,144 labeled extensions at \(k=0,1,2,3\). Respectively 0, 0, 4 and 30 pass the first width for some \(s\); none pass the second as well. This rules out this small induced extension with a uniform variable block. The separate order-eight \(161\to175\) flip still exists. Verify the two widths with `c++ -O3 -std=c++17 extension_scan.cpp -o /tmp/cw-extensions && /tmp/cw-extensions`.

Run `python3 carrier.py` here. It checks Keller images by rational substitution, every edge and nonedge of the integer example, the small template counts by permutation, and the resulting path counts by subset recursion for seven widths and all three-site spacer orientations.

**FINITE-EXACT, unrestricted single-site substitution.** Suppose a fixed tournament has a marked vertex replaced by any nonempty block \(X\), with inherited uniform contacts, and one fixed arc outside that block is to switch \(gB(X)-7h(X)\) to \(gB(X)+7h(X)\), where \(g=42\cdot2^s\) for some integer \(s\ge0\). For one transitive vertex the required pair is \(2g\pm7\). For two transitive vertices it is \(4g\pm7\). These specializations keep \(h=1\) while changing \(B\) from two to four, so each sign must gain exactly \(2g\). No tournament on at most nine vertices after the first specialization passes both tests. Among all isomorphism classes at orders 7, 8, 9 respectively, 10, 73, 465 boards have a qualifying low height. On one labeled representative per such board, 4, 12, 48 unordered arcs respectively give the qualifying high height upon reversal, counting arcs separately even if an automorphism interchanges them. Every marked site outside every such arc fails at least one test after doubling. The lower orders have no qualifying low board. This permits every contact pattern at the marked site and gives the necessary lower bound of ten vertices for the stated universal construction. It puts no restriction on separate realizations at individual widths.

From this directory, compile and replay the complete unlabeled census with nauty installed:

```sh
c++ -std=c++17 -O3 upper_substitution.cpp -o /tmp/cw-upper-substitution
for n in 2 3 4 5 6 7 8 9; do
  gentourng -q "$n" | /tmp/cw-upper-substitution "$n" || exit 1
done
```
