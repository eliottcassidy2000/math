# The component grammar behind the size-five quotient

**Proved, all orders.** Strong components give a product grammar on one end of a metagraph line and a three-statistic Hamiltonian-cycle transfer on the other. The size-five coincidences split into two kinds: the six mixed-to-paired black lines really are the six component-boundary lines, but that coincidence stops at size six. There is also a counterexample at order nine to the original linear prediction for classes with only symmetric tilings.

Start with the [size-five reflection quotient and its signed two-sheet extension](../chanpak_reflected_square_metagraph_20261129/README.md). A marked Hamiltonian path is the increasing order. The involution \(\phi\) reverses every arc *except* those of that path; \(\tau\) reverses site order and takes converse. Class rows below count parallel lines. No passage from a line to a one-arc reversal is made here.

## 1. Read a tournament from its covered seams

A backward chord \(j\to i\) covers the seams \(i|i+1,\ldots,j-1|j\). An uncovered seam is exactly an ordered join cut: every arc goes from its initial interval to the final one. The intervals between all uncovered seams are the strong components. In fact, the component digraph of a tournament is a transitive order; every Hamiltonian path must visit each component contiguously in that order.

Complementing the chord word changes a forward cut into a cut with a **single** forward arc, its original path seam. Every spanning cycle on the complementary side must traverse that seam. More generally, \(\phi\) changes every seam coverage condition into the corresponding opposite-bit test. Both ends cannot have ordered join cuts: for two different cut positions \(i<j\), an arc from the prefix at \(i\) to the suffix at \(j\) cannot be both forward and backward; for the same cut position use any crossing arc other than the seam (\(n\ge3\)). Thus the reducible classes form an independent set in the metagraph. The older [closed/open distinction](../chanpak_birth_atlas_metagraph_20261117/root/PROOF.md) is finer on individual lines; here we resolve entire component-boundary packets and the corresponding constraints on their strong endpoints.

### Intrinsic description on the strong side

A strong tournament \(S\) has a line to a reducible class **if and only if** it has a weak cut: a proper nonempty \(U\) with just one arc \(a\to b\) from \(U\) to its complement. The forward implication is the seam test. For the converse, take a directed spanning cycle of \(S\) (Camion's theorem; see the opening of [Chakraborti–Kim–Lee–Seo](https://arxiv.org/abs/2307.00912)). It must exit \(U\) at \(a\to b\) and can return just once. Unlink that return edge. The resulting Hamiltonian path has \(U\) as prefix, and the complementary tiling is reducible. Equivalently, only strong tournaments that cease to be strong after deleting a single arc have boundary lines.

This is also a count of ports, not just a test of existence. Fix a chain of weak cuts \(U_1\subsetneq\cdots\subsetneq U_k\). The Hamiltonian paths with every \(U_i\) as prefix are exactly the ascending concatenations of paths on the successive differences, using the forced seams. Multiply the counts of local paths with their starts and ends prescribed by these seams (only a last site prescribed in the first block, only a first site in the last). If a seam does not run between the two required consecutive blocks, or if the two prescribed endpoints within a nonsingleton middle block coincide, the chain contributes zero. Inclusion–exclusion over the weak cuts then counts paths leading to any reducible neighbor; a nonnested subfamily contributes zero. Divide by the automorphism order to count ordinary tilings. Weak cuts themselves have restricted crossings: if \(U,V\) are incomparable, \(|U\setminus V|\,|V\setminus U|\le2\), because each arc between those two sets consumes one of their two outgoing-arc budgets.

### Recurrence for every line color and ordered shape

Let \(A_n\) count all marked path tilings, \(R_n\) those fixed by reflection, \(B_n\) strong tilings, and \(F_n\) strong reflected tilings. Start \(A_0=R_0=1\), \(B_0=F_0=0\), and use ordinary generating series with these coefficients. Free tiles give \(A_n=2^{(n-1)(n-2)/2}\) for \(n\ge1\), and mirror orbits give \(R_n=2^{\lfloor(n-1)^2/4\rfloor}\). Then
\[
 A(z)=\frac1{1-B(z)},\qquad R(z)=A(z^2)(1+F(z)).
\]
The first equation uses the ordered strong components. In the second a reflected tiling specifies an arbitrary sequence of strong component tiles on the left, a reflected strong tile or empty middle, and the dictated reflected sequence on the right.

For any ordered shape \(\lambda=(\lambda_1,\ldots,\lambda_k)\), the exact number of tilings is \(\prod_i B_{\lambda_i}\). The reflected count is zero unless \(\lambda\) is a palindrome; if it is, multiply the \(B_{\lambda_i}\) from the left half and \(F_{\lambda_{\mathrm{mid}}}\) if a middle occurs. For \(k\ge2\), each such tiling is the unique reducible side of its complement line. Consequently, with \(D_n=A_n-B_n\) and \(P_n=R_n-F_n\), the compressed quotient has \(P_n\) blue and \((D_n-P_n)/2\) black boundary lines. The others have two strong ends. These formulas can also be run on any union of shapes closed under reversal.

| Order | Boundary blue | Boundary black | Core–core blue | Core–core black |
| ---: | ---: | ---: | ---: | ---: |
| 5 | 2 | 6 | 6 | 6 |
| 6 | 5 | 58 | 27 | 182 |
| 7 | 17 | 989 | 239 | 7075 |
| 8 | 70 | 32289 | 1978 | 490975 |

At size five the four reducible merged nodes are precisely the transitive node, the paired 2 and 10 nodes, and the self-converse node for \(1|3|1\). The two blue boundary edges come from the transitive node and \(1|3|1\). All six black boundary edges come from the paired nodes 2 and 10; all six other black lines are strong-to-strong.

There is a second, different compression at five: in the **unmerged** colored metagraph the two converse classes represented by masks 1 and 32 have identical neighbor rows. The other reducible converse pair, masks 2 and 16, also has identical rows. (Masks follow the earlier census.) A whole row includes every neighbor class and color with multiplicity. This equality works because each individual line from either class lands on a self-converse neighbor. It can thus be folded without losing which neighbor class receives the line. But it is not a general rule: at size six 43 of the 58 black boundary lines have **two paired ends**. At sizes six, seven and eight no two reducible unmerged classes have identical colored rows with the same Hamiltonian count and converse type. The exact repeatable pattern is the component transfer, not blanket equality of incidence rows. The census checks the weak-cut criterion independently: the number of unmerged strong classes with boundary ports is 5 out of 6, 30 out of 35, 266 out of 353, and 3623 out of 6008 at sizes 5 to 8.

## 2. Compress the other end: three local cycle-transfer statistics

Fix a reducible marked tiling \(T\) with component blocks \(1,\ldots,k\). Inside each block on the \(\phi(T)\) side keep its internal flipped tournament \(Q\), with first and last marked sites \(s,t\). Write \(E(Q)\) for spanning paths ending at \(t\); \(S(Q)\) for spanning paths beginning at \(s\); and
\[
 M(Q)=\sum_{\{s,t\}\subseteq W\subseteq V(Q)}
        \#\{\text{paths on }W\text{ from }s\text{ to }t\}\,
        H(Q-W).
\]
Set \(H(\varnothing)=1\); from a site to itself use just the singleton path. Then, counting directed cycles up to rotation,
\[
 \#\{\text{Hamiltonian cycles of }\phi(T)\}
   =E(Q_1)\left(\prod_{i=2}^{k-1}M(Q_i)\right)S(Q_k).
\]

**Proof.** Between blocks \(\phi(T)\) has only downward arcs except for the \(k-1\) forward seams \(t_i\to s_{i+1}\). A spanning cycle uses these seams, in ascending order, once each. To see the order, start after the first seam. Before reaching seam \(i\) after seam \(i-1\), a return below block \(i\) would require recrossing an already used seam to reach the higher blocks. After the last seam all subsequent block changes descend. Thus the first and last blocks each occur in one run, and interior blocks can occur in an ascending \(s_i\)-to-\(t_i\) run and an optional descending run on the omitted sites. Conversely these choices concatenate into one cycle. Every needed downward connector is present: adjacent paired seam vertices could forbid it, but a descending interior run never contains its first or last site. If the descent goes directly from last to first block, those are nonadjacent unless \(k=2\); for \(k=2\) the sole forbidden case would make both blocks singleton, excluded by \(n\ge3\). The initial seam chooses the cut of the cyclic order uniquely.

At size five the eight boundary lines have partner-cycle counts \(1,1,1,1,1,2,2,3\); the lines represented by shapes \(1|1|3\) and \(1|3|1\) differ (1 versus 2) although both reducible sides have three Hamiltonian paths. Moving a triangle from an end to the interior changes which statistic it supplies.

**Infinite packets.** A triangle block has one tiling, path count 3, and its internal \(\phi\) is transitive, with \(E=S=1,\ M=2\). For a singleton all three statistics are 1. Fix singleton extremes and permute \(r\) triangles and \(s\) singletons in the interior. The \(\binom{r+s}{r}\) different ordered strong-component words give that many distinct unmerged leaf classes, each with exactly one tiling. They all have the same pair of observables: \(3^r\) paths on the reducible side and \(2^r\) spanning cycles on the strong side. Modulo converse, palindromes stay blue, and each other word pairs with its reverse to give one black line. This condenses a large packet for these statistics, not for arbitrary adjacency or the full path count of the strong end.

## 3. Where the linear pure-symmetry count breaks

Let \(s(C)\) be the number of tilings of a class and \(f(C)\) the number fixed by reflection. A self-converse ordered join is a left half of classes, an optional self-converse strong middle \(J\), and a reversed converse right half. With \(m\) the product of the left-half tiling counts,
\[
                     s(C)=m^2s(J),\qquad f(C)=m f(J)
\]
(use \(s(J)=f(J)=1\) for the empty middle). The left half is free for a reflected tiling, the right half dictated. This propagates symmetry without counting paths again. In particular a class is pure symmetric (every tiling is reflected) exactly when each left-half block has one tiling and the middle, if present, is itself pure symmetric. Thus if \(U(z)\) inventories the strong one-tiling classes and \(V(z)\) inventories the strong pure symmetric classes by size, the exact pure-class series is \((1+V(z))/(1-U(z^2))\), including the empty object.

Singletons and directed triangles may occur on the left. Use any of those blocks or the cyclic tournament on five sites as middle. For that last claim take vertices mod 5 with outgoing steps 1 and 2. Up to translation its paths are \(01234,02341,02413\), and in each path the mirrored pairs sum to the final vertex mod 5, giving a reversal anti-automorphism. Hence the family alone contributes the series
\[
                        \frac{1+z+z^3+z^5}{1-z^2-z^6}.
\]
Its counts from size 3 through 8 are exactly \(2,1,3,2,4,3\), the earlier small pure-symmetry counts. At size **9** this one family already has **six** classes, more than the proposed linear count \(\lfloor(n-1)/2\rfloor+(n\bmod2)=5\). The six distinct component words are all ones, \(1|3|1|3|1\), \(3|1|1|1|3\), \(1|1|1|3|1|1|1\), \(3|3|3\), and \(1|1|5|1|1\). No order-nine classification is needed. The repeated 3-blocks produce exponential growth, unlike the extrapolation from orders 3–8.

## 4. The same compression gives a class series at a fixed path count

For a prescribed \(h\), let \(J_h(z)\) be the series of unmerged tournament classes with exactly \(h\) paths. Keep just the ordered **nontrivial strong** blocks \(D_1,\ldots,D_r\). Their path counts multiply, and putting singleton blocks into any of the \(r+1\) gaps does not change the count. Thus the exact expression is
\[
 J_h(z)=\sum_{(D_1,\ldots,D_r):\,\prod_iH(D_i)=h}
        \frac{z^{\sum_i|D_i|}}{(1-z)^{r+1}} .
\]
There are finitely many summands: \(H(D_i)\ge |D_i|\) by cutting a Hamiltonian cycle at each site, and every nontrivial block contributes at least 3. The empty core is allowed for \(h=1\). For attainable \(h\), the coefficients are eventually a polynomial of degree the maximum possible \(r\); each core contributes its binomial coefficient for distributing singleton blocks. For example \(r\le\Omega(h)\), where \(\Omega\) counts prime factors with multiplicity. This factorization explains the growth of *existing* fibers, not the existence of a component giving a missing prime count.

## Replay

    python3 -B scc_replay.py 8
    python3 -B ports_census.py 8
    python3 -B pure_family.py

The first enumerates all reducible marked tilings through eight, compares the recurrence and verifies the cycle transfer independently by spanning-cycle enumeration through seven. The second re-encodes Hamiltonian paths to recover actual classes and checks their boundary ports against independent directed cut counts. The third checks the five-site middle and the order-nine witness family.
