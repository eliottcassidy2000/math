# PPVW's 2+3+10 partition and a square-sum torsion test

The PPVW table and the merged tournament metagraph have an exact small numerical match, but they count different objects. An actual arithmetic map instead comes from restricting the square-sum graph to square vertices: every edge of that subgraph certifies exact \(\mathbb Z/2\times\mathbb Z/4\) torsion on either of two signed-square elliptic curves. The same edge gives an infinite-order point on a different elliptic curve. This separates growth thresholds, records, and genuine torsion.

## The numbers, with their quantifiers

The 15 rows of [Park–Poonen–Voight–Wood, §8.3](https://math.mit.edu/~poonen/papers/bounded-ranks.pdf#page=22) admit this partition. Write \(C_k=\mathbb Z/k\mathbb Z\). A PPVW threshold \(b\) means their model predicts **finitely many** curves of rank strictly greater than \(b\) in the specified torsion family. It is not an absolute cap. The last column instead gives witnessed lower bounds for the maximum possible rank, read on 2026-11-29 from [Dujella's record table with linked constructions](https://dujella.github.io/tors/tors.html).

| Groups | PPVW threshold | Rank record lower bounds in group order |
| --- | ---: | --- |
| trivial, \(C_4\) | 21, 7 | 32, 13 |
| \(C_2,C_3,C_2\times C_2\) | 13, 9, 9 | 22, 15, 15 |
| \(C_5,C_6,C_2\times C_4\) | 5 | 10, 10, 10 |
| \(C_7,C_8,C_2\times C_6\) | 3 | 6, 6, 6 |
| \(C_9,C_{10},C_{12},C_2\times C_8\) | **2** | 4, 4, 4, **3** |

The last four rows of the original table have **1** in the column for known lower bounds on the rank attained infinitely often, not in the heuristic threshold column. A second reason not to collapse these four rows is that their height exponents are \(1/18,1/18,1/24,1/24\); rounding \(1+\lfloor24/d\rfloor\) erases this split. The original table is a historical snapshot: for instance, [Jaswal's later \(C_2\times C_4\) construction](https://manvirjaswal.github.io/papers/z2z4-rank-6/) gives infinitely many specializations of rank at least six. This contradicts the original prediction of only finitely many exceptions above five in that row, unlike a single record curve above five.

Thus \(\{21,7\}\) really does coincide numerically with the two Chan–Pak gaps, but the statements point in different directions: the tournament numbers are absent, whereas rank records in these two torsion families already exceed the corresponding thresholds. The equality of numbers supplies no exclusion or construction of Hamiltonian counts.

## Three differentiated types and ten small flags

The differentiated triple is an especially tight comparison. The arithmetic threshold multiset is exactly \(\{13,9,9\}\), and the two tied rows also have equal height exponent \(1/3\) and equal record lower bound 15. The [size-five directed census](../metagraph_directed_triads_20261129/README.md) has the following distinct mixed nodes. At this size these classes happen to have no nontrivial automorphisms, so tiling mass equals path count.

| Minimum mask | Tiling mass | Blue tilings | Hamiltonian cycles |
| ---: | ---: | ---: | ---: |
| 4 (\(9_a\)) | 9 | 1 | 1 |
| 5 (\(9_b\)) | 9 | 3 | 1 |
| 13 | 13 | 3 | 2 |

The three off-diagonal arrows are \(9_a\to9_b\) black, \(9_b\to13\) blue, and \(9_a\to13\) black. They form a **transitive** triple, not the directed cycle that uses 11 instead of 13; there is also a black loop at 13. A useful analogy within the tied pair is \(C_3\leftrightarrow9_a\) and \(C_2\times C_2\leftrightarrow9_b\): one versus three subgroups of prime order matches one versus three blue tilings. Each 9-node has just one **incoming** blue line, even though their total blue degrees differ. There is no intrinsic map from an elliptic curve to a tournament behind this matching.

There is a precise ten-object model on the small-tournament side. Count the orbits of **marked tiling flags** under path reflection, across positive orders one through four. There are \(1,1,2,6\), totaling ten. These are not ten tournament classes. By path count they split as \(4,2,4\) at \(1,3,5\), so the ranks should not be matched to path heights directly. Keeping the reflection and closure markings yields an exact \(4+3+3\) split, matching the three remaining basket sizes:

* Four transitive flags, one at each order.
* Three individually reflection-fixed flags at the four-vertex 5-path class, two closed and one open.
* Three other nontransitive orbits: the closed three-cycle flag, the open orbit of the paired 3-path classes at order four, and the last two closed flags of the 5-path class folded into one orbit.

This gives bins of the right sizes, not a canonical pairing within the bins. It is important to count the flags before forgetting which path is marked; switching to plain classes or paths changes the numbers.

## The exact arithmetic bridge: a square-sum edge halves a 2-torsion point

In the [square-sum graph \(Q_N\)](../erdos_11_23_51_square_sum_25_32_20261129/README.md), keep only square vertices. An edge with endpoints \(a^2\) and \(b^2\) has label \(c^2=a^2+b^2\). This is a Pythagorean triple, primitive precisely when the leg roots are coprime. In \(Q_{25}\), \(Q_{32}\), and \(Q_{36}\), the only such edge is \(9\!-\!16\) carrying label 25. Its role as a right-angle boundary in the earlier square-sum work is now also a torsion test.

For positive rational \(a,b\), set
\[
                    E_{a,b}: y^2=x(x+a^2)(x-b^2).
\]
Its three nonzero 2-torsion points come from \(-a^2,0,b^2\). By the [rational halving criterion](https://people.math.ethz.ch/~halorenz/publications/pdf/div2.pdf), a rational point is divisible by two exactly when all three differences between its \(x\) coordinate and the roots are rational squares (allow zero). Among the 2-torsion points only the rightmost root can pass the sign test; at \(x=b^2\) the criterion is precisely that \(a^2+b^2=c^2\). Its half is explicitly
\[
                         P=(b(b+c),bc(b+c)),\qquad 2P=(b^2,0).
\]
The other possible \(x\) of a half is \(b(b-c)\), by the same halving formula. This is negative, so none of those points can itself be halved. To halve the displayed \(P\), the criterion would require \(bc\) square. Then \(c/b=t^2\) for rational \(t>1\), so \(t^4-1=(a/b)^2\). This gives a nonzero-\(y\) rational point \((t^2,t a/b)\) on \(y^2=x^3-x\), contrary to [Fermat's no-square-area theorem and the congruent-number correspondence](https://kconrad.math.uconn.edu/articles/congruentnumber.pdf). This also excludes halving \(-P\), since the test uses just \(x\). Therefore no order eight occurs in this signed-square family. By [Mazur's list](https://www.numdam.org/item/PMIHES_1977__47__33_0/), **on an edge the torsion is exactly \(C_2\times C_4\)**. Off an edge there is no order four; that alone does not classify all odd torsion off the edges.

The two orientations of an undirected edge give \(E_{a,b}\) and \(E_{b,a}\), quadratic twists by \(-1\) (reverse \(x\) and negate the right-hand side). Scaling the legs by the same positive rational multiplies \(x,y\) by its square and cube, so scaling an edge does not produce a new isomorphism class for a fixed orientation. In the first example \((a,b,c)=(3,4,5)\), the explicit 4-torsion points on the two twists are \((36,180)\) and \((24,120)\).

The *same edge* has a different interpretation on the **area** model \(F_d:y^2=x^3-d^2x\), where \(d=ab/2\). The triangle supplies \((d(a+c)/b,\,2d^2(a+c)/b^2)\), by the congruent-number correspondence. This point is of infinite order: \(F_d\) has full rational 2-torsion but no 4-torsion (halving \(d\) requires both \(d,2d\) square). It has no rational 3-torsion because the third division polynomial \(3x^4-6d^2x^2-d^4\) has no rational root, as \((x/d)^2=1\pm 2/\sqrt3\). Mazur's list then leaves just \(C_2\times C_2\). For the \(9\!-\!16\) edge the area is 6 and the point is \((12,36)\). So the edge can increase torsion in one model or certify positive rank with unchanged torsion in another. That is an actual mechanism, unlike identifying a PPVW threshold with a tournament hole.

Replay with **python3 -B replay.py** for the four small flag levels, the directed size-five triple, the square-only slices, and exact rational doubling on generated Pythagorean edges.
