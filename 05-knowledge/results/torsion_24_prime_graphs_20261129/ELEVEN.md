# The unique prime that closes the Monster valuation path by two shifted square sums

**PROVED.** Let \(R=|M|/|B|\) be the numerical ratio of the Monster and Baby Monster orders. Its six enlarged common primes have valuations \(5,7,3,4,1,2\), respectively, in prime order. The map \(p\mapsto v_p(R)\) gives the path

\[
13\longrightarrow2\longrightarrow5\longrightarrow3\longrightarrow7\longrightarrow4
\]

and the separate arrow \(11\to1\). Ask for a prime \(q\) outside the path and a *single nonnegative integer* \(s\) such that both \(4+q+s\) and \(13+q+s\) are squares. There is exactly one answer, **\((q,s)=(11,1)\)**. The shift therefore recovers \(v_{11}(R)\) from the closing condition itself. [ATLAS Monster](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/M/) · [ATLAS Baby Monster](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/B/) · [Prior valuation path and endpoint quotient](../session32_square_monster_20261023/VALUATION_CYCLE_AND_QUOTIENT.md)

**Proof.** Put \(4+q+s=a^2\) and \(13+q+s=b^2\). Then \((b-a)(b+a)=9\), with \(b>a>0\). Only the factor pair \((1,9)\) works, so \((a,b)=(4,5)\) and \(q+s=12\). The primes at most 12 are \(2,3,5,7,11\), and the first four already lie on the path. Conversely \(4+11+1=16\) and \(13+11+1=25\). The upper unshifted sum is exactly **24**. The lower and upper squares differ by \(9=3^2\), so their roots and the square root of their difference give the primitive \((3,4,5)\) triangle. This proof also classifies positive integer intermediates when primality is dropped. More generally, if two positive endpoints \(x,y\) have difference \(p^2\) for an odd prime \(p\), then the unique possible value of \(q+s\) for a common square neighbor is \(((p^2-1)/2)^2-x\). This follows from the only unequal positive factor pair of \(p^2\). A negative result for this expression precludes a positive intermediate at any nonnegative shift.

## Two distinct pentagons obtained from the same seven-cycle

Give the seven labels two edge predicates. The first is an undirected valuation edge from the displayed path. The second holds for distinct labels \(u,v\) when \(1+u+v\) is square. The square predicate has exactly four edges. At square 9 it gives \(5\! -\!3\), at 16 it gives \(13\! -\!2\) and \(4\! -\!11\), and at 25 it gives \(11\! -\!13\). Their union with the valuation edges is exactly the simple cycle

\[
13,2,5,3,7,4,11,13.
\]

* Contracting the two **square-only** edges gives the five successive blocks \(\{4,11,13\},\{2\},\{5\},\{3\},\{7\}\). This recovers the historical endpoint identification, together with a certificate for why the endpoints can be joined through 11.
* Contracting the two **doubly supported** edges instead gives the five successive blocks \(\{13,2\},\{5,3\},\{7\},\{4\},\{11\}\). This quotient retains eleven as its own vertex. Deleting eleven opens this second pentagon into a four-vertex path.

The two contraction rules record different information. The first forgets the intermediate prime. The second forgets which endpoint in either doubly supported pair carries a given valuation. Both rules use an arithmetic edge predicate chosen in addition to the group orders. Replacing \(R\) by the actual \(2A\)-class index \(R/2\) changes \(2\to5\) to \(2\to4\). Its union has a quadrilateral \(4,11,13,2\) with a three-edge tail \(4,7,3,5\). An independent earlier realization used the fourth-power action on \(C_{11}\), where \(13^2\equiv4\pmod{11}\) has order five. That realization supplies a group action; the two contractions above supply arithmetic graphs. [Prior prime-field action](../pfaffian_pentagon_boundary_20261129/MONSTER.md)

## Distinguishing the two nines at the same endpoints

The two size-five classes of tiling mass nine have blue multiplicities \(1,3\), matching the numbers of prime-order subgroups in \(C_3,C_2\times C_2\), respectively. Substitute this common statistic for the shift \(s\) in the endpoint problem. The calculation \(m=12-s\) gives the following exact test. [Torsion and marked tiling census](../torsion_thresholds_square_sum_20261129/README.md)

| Torsion group | Minimum tiling mask | Blue tilings | Forced middle label | Prime? |
|---|---:|---:|---:|---|
| \(C_3\) | 4 | 1 | 11 | yes |
| \(C_2\times C_2\) | 5 | 3 | 9 | no |

The original six path labels also have an independent rank-24 interpretation. For a pure \(A\)-type Niemeier root system \(A_{h-1}^{r}\), \(r(h-1)=24\). The six labels are precisely the \(h\) with even \(r\), because \(h-1\mid12\). The label **9** instead has three components, while **11** cannot occur at all since \(10\nmid24\). Thus the tied nine with prime bridge lands outside the complete pure-\(A\) list, and the other lands on an omitted *odd*-component level. This comparison uses only the blue multiplicity. [Rank-24 component pairing and the lattice glue](../monster_24_pairing_20261125/MONSTER-NIEMEIER-PAIRED-GLUE.md)

## A rank-24 involution singles out an induced pentagon

On the six levels with even \(r\), exchange component rank \(h-1\) with the number \(r/2\) of component pairs. Their product is 12, so the map \(D(h)=1+12/(h-1)\) is an involution on exactly these levels. It adds the three undirected pairs \(2\! -\!13,3\! -\!7,4\! -\!5\). The first two are already seven-cycle edges. The third is the only new chord. The graph of all three predicates has exactly three internally disjoint routes between 4 and 5:

\[
 (4,5),\qquad(4,7,3,5),\qquad(4,11,13,2,5).
\]

Thus it has a unique induced pentagon, on the first and third routes, and a unique induced square, on the first and second. Its remaining cycle has length seven and chord \(4\! -\!5\). Deleting eleven breaks the pentagon and leaves the square intact. This version exhibits a pentagon directly on the integer labels. The involution acts on level labels; lifting a component permutation to an isometry requires the additional lattice glue data described in the preceding source.

## A single tournament arc crosses 28 and gives an infinite exact family

**PROVED.** For every integer \(m\ge1\) there are tournaments on \(m+6\) vertices differing on one arc whose Hamilton path counts are

\[
                     15\cdot 2^m-3,\qquad 15\cdot2^m-1.
\]

Both the induced pentagon and the marked seven-cycle give directed cycles before the flip. At \(m=1\) this yields an explicit flip across the perfect number \(28\). The midpoint \(15\cdot2^m-2\) is \(1\bmod 3\) for every \(m\).

**Construction.** Orient the direct route and the three-edge route from 4 to 5. Orient the four-edge route from 5 back to 4. Complete the remaining pairs by the following outneighborhoods. Mark the arc \(4\to5\).

| Vertex | Outneighbors |
|---:|---|
| 2 | 3, 4, 7, 13 |
| 3 | 5 |
| 4 | 3, 5, 7 |
| 5 | 2, 7 |
| 7 | 3 |
| 11 | 2, 3, 4, 5, 7 |
| 13 | 3, 4, 5, 7, 11 |

Replace vertex 13 by a transitive block of size \(m\), retaining its relations to the six other vertices. The unique outside predecessor of each block vertex is 2. A Hamilton path can visit the block in at most two nonempty runs, because each run except the first must enter from that one predecessor. Collapsing each run to one occurrence of a formal symbol gives a word with one or two nonconsecutive occurrences. A one-run word lifts uniquely. A two-run word lifts in \(2^m-2\) ways, by choosing a nonempty proper subset for its first run and sorting each run internally. Let \(A,B\) be the respective counts of collapsed words. Then \(H(m)=A+(2^m-2)B\).

The finite base counts, computed by the displayed orientation and the usual endpoint recurrence \(f(S,j)=\sum_{i\in S\setminus\{j\},\ i\to j} f(S\setminus\{j\},i)\), are \((H(1),H(2))=(27,57)\) before the flip and \((29,59)\) after. Hence both have \(B=15\). Substitution proves the formulas. The same arc flip removes the marked directed pentagon, preserves the marked directed seven-cycle, and creates a directed square; the total Hamilton count increases by two. For a larger substituted block, choose one representative of 13 to retain the marked cycles.

**Exact-target boundary.** For a prescribed even midpoint \(N\), this family works exactly when \((N+2)/15\) is a positive power \(2^m\) with \(m\ge1\). The perfect number \(N_{61}=2^{60}(2^{61}-1)\) has \(v_2(N_{61}+2)=1\). Matching that valuation would force \(m=1\) and hence \(N=28\). The family supplies unbounded midpoints with the requested residue and fixed gain. Reaching \(N_{61}\) needs an additional adjustable parameter.

## Exact search over two independently sized blocks

**FINITE-EXACT** over the orientations and **PROVED** over all positive block sizes. Keep the eight directed edges in the three routes with the same orientations as in the construction. Leave all other pairs free. Choose two vertices \(i,j\) outside the marked edge. For **each** of \(i,j\) require either a unique in-neighbor or a unique out-neighbor outside the pair, with no other neighbor on that same side. This condition guarantees at most two visits to either substituted transitive block even after the other block is enlarged. It is a sufficient condition defining this search universe.

There are \(2^{13}=8192\) labeled completions. Exactly 880 admit at least one such pair, with 992 choices of completion and unordered pair. For none of these choices is the absolute gain identically two in both independent positive block sizes. Across all positive sizes the only two-sided perfect-number flip among exponents \(3,5,7,13,17,19,31,61\) is the one at exponent three, with eight labeled completion, receiver-pair and length choices. In particular the exponent-61 target fails throughout this larger family.

**Method.** With \(x=2^m-2\), \(y=2^n-2\), the two-run argument gives

\[
                   H(m,n)=A+Bx+Cy+Dxy.
\]

Here each coefficient counts collapsed Hamilton words with one or two visits to the two blocks. The choices of nonempty proper subsets in the two blocks are independent. Four endpoint counts, at sizes 1 and 2 in each block, recover the integer coefficients. The arc flip changes none of the bounded-visit conditions. The exhaustive recurrence in the companion computes both profiles, and gives positive \(B,C\) in every row. Consequently a fixed target \(N\pm1\) forces \(2^m\le N+3\). For each remaining \(m\), exact division by \(C+Dx\) determines \(y\). The tests that \(y+2\) is a power of two and the flipped count equals \(N\mp1\) decide the target at all sizes. The unrestricted computation below handles completions in which a block can admit three runs or its unique entry or exit lies inside the other expanding block.

Run `python3 -B 05-knowledge/results/torsion_24_prime_graphs_20261129/eleven_bridge.py` from the repository root for the edge lists, quotient blocks and single-block counts. Run `python3 -B 05-knowledge/results/torsion_24_prime_graphs_20261129/eleven_two_blocks.py` for the two-block census and target inversion.

## Removing the visit restriction yields a flip across 496

**PROVED for all block sizes, with FINITE-EXACT coefficients and witnesses.** Keep the eight marked orientations above. Complete the other thirteen arcs arbitrarily, choose any two of the five unmarked vertices, and replace each by an arbitrarily large nonempty transitive block. Reverse the arc \(4\to5\). Among these \(8192\binom52=81{,}920\) choices of completion and receiver pair, the following counts include every pair of positive sizes giving \(N_p-1,N_p+1\) in either order. They count **labeled choices**, so an unused enlargement of size one can represent the same physical tournament several times.

| Perfect-number exponent \(p\) | Size and orientation choices surviving mod 91 | Exact choices crossing \(N_p\) |
|---:|---:|---:|
| 3 | 332 | 20 |
| 5 | 2,050 | 28 |
| 7 | 3,300 | 0 |
| 13 | 13,852 | 0 |
| 17 | 33,702 | 0 |
| 19 | 29,700 | 0 |
| 31 | 82,500 | 0 |
| 61 | 346,300 | 0 |

**An explicit nine-vertex example.** In label order \((2,3,4,5,7,11,13)\), take the outneighborhoods

\[
 (\{3,4,7,11,13\},\{5\},\{3,5,7\},\{2,7,11,13\},\{3,11,13\},\{3,4\},\{3,4,11\}).
\]

Double both 3 and 11, with one forward arc in each block. Before the flip \(H=497\); afterwards \(H=495\). More generally let \(m,n\) be their respective sizes, \(x=2^m-2\), \(y=2^n-2\), and \(z=3^n-3\cdot2^n+3\). Collapsing consecutive runs gives the following exact counts:

\[
\begin{aligned}
 H_{\rm before}&=77+54x+60y+48xy+12(1+x)z,\\
 H_{\rm after}&=69+59x+54y+50xy+12(1+x)z.
\end{aligned}
\]

Consequently the gain is \(7+(2^m-5)(2^{n+1}+1)\). For positive sizes it has magnitude two precisely at \((m,n)=(2,1),(2,2)\), with respective midpoints 186 and 496. The three-run term cancels exactly between the two orientations. This receiver can raise the midpoint from 186 to 496 while reversing the sign of the gain.

**Why the unrestricted search terminates.** Remove both blocks from a Hamilton path. The five remaining labels give an ordered word with six gaps. In one gap the uniform arc direction between the blocks permits at most one run of either block. For fixed receiver labels \(i,j\), let \(c_{rs}\) count directed words on the collapsed symbols with \(r,s\) runs, respectively. A word lifts by assigning the distinct block vertices onto its ordered runs, and sorting each run in its transitive order. Writing \(L(m,r)=r!\,{m\brace r}\), the ordered surjection count, gives the exact identity

\[
 H(m,n)=\sum_{r,s=1}^6 c_{rs} L(m,r)L(n,s).
\]

The unflipped and flipped orientations both retain the directed seven-cycle. Cutting that cycle at a receiver and repeating it as the last symbol gives \(c_{21},c_{12}\ge 1\) by using each of the two cuts in turn. In particular \(H(m,n)\ge \max(2^m-2,2^n-2)\). Since \(N_p+3<2^{2p-1}\) for \(p\ge3\), the only possible sizes are \(m,n\le2p-2\). At 61 this covers precisely \(81{,}920\cdot120^2=1{,}179{,}648{,}000\) candidate tuples before congruence selection.

The companion enumerates the collapsed words directly, branching over allowed successors and requiring each ordinary label exactly once. For \(1\le r\le6\), the residues of \(L(m,r)\) modulo \(91=7\cdot13\) have period dividing 12 in \(m\ge1\) by the surjection inclusion-exclusion formula and Fermat's theorem. The mod-91 test filters pairs of residue classes, and arithmetic modulo \(2^{64}\) filters the remaining individual choices. All survivors have actual order 7 or 9, so their counts are below \(2^{64}\) and the residues determine the integers. This proof covers all placements and sizes of **two transitive blocks away from the flipped arc** in the specified marked orientation. It leaves other marked orientations, replacement tournaments and more than two expanding blocks available.

From this directory compile `c++ -std=c++17 -O3 eleven_all_pairs.cpp -o /tmp/eleven_all_pairs` and run `/tmp/eleven_all_pairs`.
